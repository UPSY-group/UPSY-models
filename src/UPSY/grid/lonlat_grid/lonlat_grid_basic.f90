module lonlat_grid_basic

  ! Functions for working with simple lon/lat-grids
  use precisions, only: dp
  use mpi_basic, only: par, sync
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use basic_grid_mod, only: atype_grid
  use parameters
  use reallocate_mod, only: reallocate
  use interpolation, only: linint_points
  use projections_main, only: atype_projection
  use mpi_distributed_memory, only: partition_list, distribute_from_primary, gather_to_primary
  use parallel_array_info_type, only: type_par_arr_info
  use mpi_f08, only: MPI_ALLREDUCE, MPI_INTEGER, MPI_MIN, MPI_MAX

  implicit none

  private

  public :: type_lonlat_grid, setup_lonlat_grid, deallocate_lonlat_grid, &
    calc_lonlat_field_to_vector_form_translation_tables, &
    distribute_lonlat_gridded_data_from_primary_dp_2D, &
    distribute_lonlat_gridded_data_from_primary_dp_3D, &
    gather_lonlat_gridded_data_to_primary_dp_2D, &
    gather_lonlat_gridded_data_to_primary_dp_3D, &
    setup_lonlat_grid_parallelisation

  type, extends(atype_grid) :: type_lonlat_grid
    ! A regular lon/lat-grid

    ! Basic properties
    integer                                 :: nlon         !                 Number of grid cells in the longitude direction
    integer                                 :: nlat         !                 Number of grid cells in the latitude direction
    integer                                 :: n            !                 Total number of grid cells (= nx * ny)
    real(dp)                                :: dlon         ! [degrees]       Resolution in the longitude direction
    real(dp)                                :: dlat         ! [degrees]       Resolution in the latitude direction
    real(dp), dimension(:    ), allocatable :: lon          ! [degrees east ] Longitude of each grid point
    real(dp), dimension(:    ), allocatable :: lat          ! [degrees north] Latitude  of each grid point
    real(dp)                                :: lonmin       ! [degrees east ] Lon/lat range covered by the grid
    real(dp)                                :: lonmax       ! [degrees east ]
    real(dp)                                :: latmin       ! [degrees north]
    real(dp)                                :: latmax       ! [degrees north]

    ! Remapping data
    real(dp)                                :: tol_dist     ! [m]       Horizontal distance tolerance; points closer together than this are assumed to be identical (typically set to a billionth of linear domain size)
    integer,  dimension(:,:  ), allocatable :: ij2n, n2ij   !           Conversion tables for grid-form vs. vector-form data

    ! Parallelisation
    integer                                 :: n1,n2,n_loc  ! Matrix rows owned by each process
    type(type_par_arr_info)                 :: pai

  contains

    procedure, public :: calc_projected_cell_polygon
    procedure, public :: calc_projected_cell_centroid

  end type type_lonlat_grid

contains

! == Basic square grid functionality

  subroutine setup_lonlat_grid( name, nlon, nlat, grid)
    ! Set up a simple lon/lat-grid that covers the entire globe

    ! In/output variables:
    character(len=*),       intent(in   ) :: name
    integer,                intent(in   ) :: nlon, nlat
    type(type_lonlat_grid), intent(  out) :: grid

    ! Local variables:
    character(len=*), parameter :: routine_name = 'setup_lonlat_grid'
    integer                     :: i,j

    ! Add routine to path
    call init_routine( routine_name)

    ! Name
    grid%name = name

    ! size
    grid%nlon = nlon
    grid%nlat = nlat

    ! allocate memory
    allocate( grid%lon( grid%nlon))
    allocate( grid%lat( grid%nlat))

    ! Fill in lon/lat values
    grid%dlon = 360._dp / real( grid%nlon, dp)
    do i = 1, grid%nlon
      grid%lon( i) = real( i, dp) * grid%dlon
    end do

    grid%dlat = 180._dp / real( grid%nlat-1, dp)
    do j = 1, grid%nlat
      grid%lat( j) = -90._dp + real( j-1, dp) * grid%dlat
    end do

    ! Metadata
    grid%lonmin = grid%lon( 1)
    grid%lonmax = grid%lon( grid%nlon)
    grid%latmin = grid%lat( 1)
    grid%latmax = grid%lat( grid%nlat)

    ! Secondary data
    call calc_lonlat_field_to_vector_form_translation_tables( grid)
    call setup_lonlat_grid_parallelisation( grid)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine setup_lonlat_grid

  subroutine setup_lonlat_grid_parallelisation( grid)

    ! In/output variables
    type(type_lonlat_grid), intent(inout) :: grid

    ! Local variables:
    character(len=*), parameter :: routine_name = 'setup_lonlat_grid_parallelisation'
    integer                     :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Parallelisation domains
    call partition_list( grid%n, par%i, par%n, grid%n1, grid%n2)
    grid%n_loc = grid%n2 + 1 - grid%n1

    ! Parallel array info
    grid%pai%n  = grid%n

    grid%pai%i1    = grid%n1
    grid%pai%i2    = grid%n2
    grid%pai%n_loc = grid%n_loc

    call MPI_ALLREDUCE( grid%pai%i1, grid%pai%i1_node, 1, MPI_INTEGER, MPI_MIN, par%mpi_comm_node, ierr)
    call MPI_ALLREDUCE( grid%pai%i2, grid%pai%i2_node, 1, MPI_INTEGER, MPI_MAX, par%mpi_comm_node, ierr)
    grid%pai%n_node = grid%pai%i2_node + 1 - grid%pai%i1_node

    grid%pai%i1_nih = grid%pai%i1_node
    grid%pai%i2_nih = grid%pai%i2_node
    grid%pai%n_nih  = grid%pai%n_node

    grid%pai%i1_hle = 0
    grid%pai%i2_hle = -1
    grid%pai%n_hle  = 0

    grid%pai%i1_hli = 0
    grid%pai%i2_hli = -1
    grid%pai%n_hli  = 0

    grid%pai%i1_hre = 0
    grid%pai%i2_hre = -1
    grid%pai%n_hre  = 0

    grid%pai%i1_hri = 0
    grid%pai%i2_hri = -1
    grid%pai%n_hri  = 0

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine setup_lonlat_grid_parallelisation

  pure function calc_projected_cell_polygon( self, projection, i, j) result( poly)
    !< Corners [x,y] of lon/lat-grid cell (i,j), projected onto the x/y-plane, in the
    !< order SW, SE, NE, NW (in lon/lat). Cells in the first/last row are bounded by the
    !< poles, where two of the corners coincide; the polygon is then a triangle.

    ! In/output variables:
    class(type_lonlat_grid), intent(in) :: self
    class(atype_projection), intent(in) :: projection
    integer,                 intent(in) :: i, j
    real(dp), dimension(4,2)            :: poly

    ! Local variables:
    real(dp) :: lon1, lon2, lat1, lat2

    lon1 = self%lon( i) - self%dlon / 2._dp
    lon2 = self%lon( i) + self%dlon / 2._dp
    lat1 = max( -90._dp, self%lat( j) - self%dlat / 2._dp)
    lat2 = min(  90._dp, self%lat( j) + self%dlat / 2._dp)

    poly( 1,:) = [projection%x( lon1, lat1), projection%y( lon1, lat1)]
    poly( 2,:) = [projection%x( lon2, lat1), projection%y( lon2, lat1)]
    poly( 3,:) = [projection%x( lon2, lat2), projection%y( lon2, lat2)]
    poly( 4,:) = [projection%x( lon1, lat2), projection%y( lon1, lat2)]

  end function calc_projected_cell_polygon

  pure function calc_projected_cell_centroid( self, projection, i, j) result( c)
    !< Centroid [x,y] of lon/lat-grid cell (i,j), projected onto the x/y-plane
    !< (i.e. the centroid of the polygon returned by calc_projected_cell_polygon)

    ! In/output variables:
    class(type_lonlat_grid), intent(in) :: self
    class(atype_projection), intent(in) :: projection
    integer,                 intent(in) :: i, j
    real(dp), dimension(2)              :: c

    ! Local variables:
    real(dp), dimension(4,2) :: poly
    real(dp)                 :: cross, A2
    integer                  :: k, kp1

    poly = self%calc_projected_cell_polygon( projection, i, j)

    ! Polygon centroid (relative to the first corner, to limit rounding errors);
    ! coinciding corners contribute nothing, and the result does not depend on orientation
    A2 = 0._dp
    c  = 0._dp
    do k = 1, 4
      kp1 = modulo( k, 4) + 1
      cross = (poly( k,1) - poly( 1,1)) * (poly( kp1,2) - poly( 1,2)) - &
              (poly( kp1,1) - poly( 1,1)) * (poly( k,2) - poly( 1,2))
      A2 = A2 + cross
      c  = c  + cross * (poly( k,:) + poly( kp1,:) - 2._dp * poly( 1,:))
    end do
    c = poly( 1,:) + c / (3._dp * A2)

  end function calc_projected_cell_centroid

  subroutine deallocate_lonlat_grid( grid)
    ! deallocate memory for a grid object

    ! In/output variables:
    type(type_lonlat_grid), intent(inout) :: grid

    ! Local variables:
    character(len=*), parameter :: routine_name = 'deallocate_lonlat_grid'

    ! Add routine to path
    call init_routine( routine_name)

    if (allocated( grid%lon )) deallocate( grid%lon )
    if (allocated( grid%lat )) deallocate( grid%lat )
    if (allocated( grid%ij2n)) deallocate( grid%ij2n)
    if (allocated( grid%n2ij)) deallocate( grid%n2ij)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine deallocate_lonlat_grid

  subroutine check_if_lonlat_grids_are_identical( grid1, grid2, isso)
    ! Check if two grids are identical

    ! In/output variables:
    type(type_lonlat_grid), intent(inout) :: grid1, grid2
    logical,                intent(  out) :: isso

    ! Local variables:
    character(len=*), parameter :: routine_name = 'check_if_lonlat_grids_are_identical'
    real(dp), parameter         :: tol = 1E-9_dp
    integer                     :: i,j

    ! Add routine to path
    call init_routine( routine_name)

    isso = .true.

    ! size
    if (grid1%nlon /= grid2%nlon .OR. grid1%nlat /= grid2%nlat) then
      isso = .false.
      return
    end if

    ! Coordinates
    do i = 1, grid1%nlon
      if ( 1._dp - max( 0.001_dp, abs( grid1%lon( i))) / max( 0.001_dp, abs( grid2%lon( i))) > tol) then
        isso = .false.
        return
      end if
    end do
    do j = 1, grid1%nlat
      if ( 1._dp - max( 0.001_dp, abs( grid1%lat( j))) / max( 0.001_dp, abs( grid2%lat( j))) > tol) then
        isso = .false.
        return
      end if
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine check_if_lonlat_grids_are_identical

  subroutine calc_lonlat_field_to_vector_form_translation_tables( grid)
    ! Calculate grid-cell-to-matrix-row translation tables

    ! In/output variables
    type(type_lonlat_grid), intent(inout) :: grid

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_lonlat_field_to_vector_form_translation_tables'
    integer                     :: i,j,n

    ! Add routine to path
    call init_routine( routine_name)

    ! Total number of grid cells
    grid%n = grid%nlon * grid%nlat

    ! allocate memory
    if (allocated( grid%ij2n)) deallocate( grid%ij2n)
    if (allocated( grid%n2ij)) deallocate( grid%n2ij)
    allocate( grid%ij2n( grid%nlon, grid%nlat), source = 0)
    allocate( grid%n2ij( grid%n   , 2        ), source = 0)

    ! Fill in tables
    n = 0
    do i = 1, grid%nlon
    do j = 1, grid%nlat
      n = n + 1
      grid%ij2n( i,j) = n
      grid%n2ij( n,:) = [i,j]
    end do
    end do

    ! Parallelisation domains
    call partition_list( grid%n, par%i, par%n, grid%n1, grid%n2)
    grid%n_loc = grid%n2 + 1 - grid%n1

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_lonlat_field_to_vector_form_translation_tables

! == subroutines for manipulating gridded data in distributed memory

  subroutine distribute_lonlat_gridded_data_from_primary_dp_2D( grid, d_grid, d_grid_vec_partial)
    ! Distribute a 2-D gridded data field from the primary.
    ! Input from primary: total data field in field form
    ! Output to all: partial data in vector form

    ! In/output variables:
    type(type_lonlat_grid),             intent(inout) :: grid
    real(dp), dimension(:,:), optional, intent(inout) :: d_grid
    real(dp), dimension(: ),            intent(  out) :: d_grid_vec_partial

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'distribute_lonlat_gridded_data_from_primary_dp_2D'
    integer                             :: n,i,j
    real(dp), dimension(:), allocatable :: d_grid_vec_total

    ! Add routine to path
    call init_routine( routine_name)

    ! Convert gridded data to vector form
    if (par%primary) then
      if (.not. present(d_grid)) call crash('d_grid should be present on the primary process')

      ! allocate memory
      allocate( d_grid_vec_total( grid%n), source = 0._dp)

      ! Convert to vector form
      do n = 1, grid%n
        i = grid%n2ij( n,1)
        j = grid%n2ij( n,2)
        d_grid_vec_total( n) = d_grid( i,j)
      end do

    end if

    ! Distribute vector-form data to the processes
    call distribute_from_primary( d_grid_vec_partial, d_grid_vec_total)

    ! Clean up after yourself
    if (par%primary) deallocate( d_grid_vec_total)

    ! Add routine to path
    call finalise_routine( routine_name)

  end subroutine distribute_lonlat_gridded_data_from_primary_dp_2D

  subroutine distribute_lonlat_gridded_data_from_primary_dp_3D( grid, d_grid, d_grid_vec_partial)
    ! Distribute a 3-D gridded data field from the primary.
    ! Input from primary: total data field in field form
    ! Output to all: partial data in vector form

    ! In/poutput variables:
    type(type_lonlat_grid),     intent(inout) :: grid
    real(dp), dimension(:,:,:), intent(inout) :: d_grid
    real(dp), dimension(:,:),   intent(  out) :: d_grid_vec_partial

    ! Local variables:
    character(len=*), parameter           :: routine_name = 'distribute_lonlat_gridded_data_from_primary_dp_3D'
    integer                               :: k
    real(dp), dimension(:,:), allocatable :: d_grid_2D
    real(dp), dimension(:  ), allocatable :: d_grid_vec_partial_2D

    ! Add routine to path
    call init_routine( routine_name)

    ! Safety
    if (par%primary .and. size( d_grid,3) /= size( d_grid_vec_partial,2)) call crash('vector sizes dont match!')

    ! allocate memory
    if (par%primary) allocate( d_grid_2D( size( d_grid,1), size( d_grid,2)), source = 0._dp)
    allocate( d_grid_vec_partial_2D( size( d_grid_vec_partial,1)), source = 0._dp)

    ! Treat each layer as a separate 2-D field
    do k = 1, size( d_grid_vec_partial,2)
      if (par%primary) d_grid_2D = d_grid( :,:,k)
      call distribute_lonlat_gridded_data_from_primary_dp_2D( grid, d_grid_2D, d_grid_vec_partial_2D)
      d_grid_vec_partial( :,k) = d_grid_vec_partial_2D
    end do

    ! Clean up after yourself
    if (par%primary) deallocate( d_grid_2D)
    deallocate( d_grid_vec_partial_2D)

    ! Add routine to path
    call finalise_routine( routine_name)

  end subroutine distribute_lonlat_gridded_data_from_primary_dp_3D

  subroutine gather_lonlat_gridded_data_to_primary_dp_2D( grid, d_grid_vec_partial, d_grid)
    ! Gather a 2-D gridded data field to the primary.
    ! Input from all: partial data in vector form
    ! Output to primary: total data field in field form

    ! In/output variables:
    type(type_lonlat_grid),   intent(inout) :: grid
    real(dp), dimension(:),   intent(inout) :: d_grid_vec_partial
    real(dp), dimension(:,:), intent(  out) :: d_grid

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'gather_lonlat_gridded_data_to_primary_dp_2D'
    integer                             :: n,i,j
    real(dp), dimension(:), allocatable :: d_grid_vec_total

    ! Add routine to path
    call init_routine( routine_name)

    ! allocate memory
    if (par%primary) allocate( d_grid_vec_total( grid%n), source = 0._dp)

    ! Gather data
    call gather_to_primary( d_grid_vec_partial, d_grid_vec_total)

    ! Convert to grid form
    if (par%primary) then
      do n = 1, grid%n
        i = grid%n2ij( n,1)
        j = grid%n2ij( n,2)
        d_grid( i,j) = d_grid_vec_total( n)
      end do
    end if

    ! Clean up after yourself
    if (par%primary) deallocate( d_grid_vec_total)

    ! Add routine to path
    call finalise_routine( routine_name)

  end subroutine gather_lonlat_gridded_data_to_primary_dp_2D

  subroutine gather_lonlat_gridded_data_to_primary_dp_3D( grid, d_grid_vec_partial, d_grid)
    ! Gather a 3-D gridded data field to the primary.
    ! Input from all: partial data in vector form
    ! Output to primary: total data field in field form

    ! In/output variables:
    type(type_lonlat_grid),     intent(inout) :: grid
    real(dp), dimension(:,:),   intent(inout) :: d_grid_vec_partial
    real(dp), dimension(:,:,:), intent(  out) :: d_grid

    ! Local variables:
    character(*), parameter               :: routine_name = 'gather_lonlat_gridded_data_to_primary_dp_3D'
    integer                               :: k
    real(dp), dimension(:,:), allocatable :: d_grid_2D
    real(dp), dimension(:  ), allocatable :: d_grid_vec_partial_2D

    ! Add routine to path
    call init_routine( routine_name)

    ! Safety
    if (par%primary .and. size( d_grid,3) /= size( d_grid_vec_partial,2)) call crash('vector sizes dont match!')

    ! allocate memory
    if (par%primary) allocate( d_grid_2D( grid%nlon, grid%nlat), source = 0._dp)
    allocate( d_grid_vec_partial_2D( grid%n_loc), source = 0._dp)

    ! Treat each layer as a separate 2-D field
    do k = 1, size( d_grid_vec_partial,2)
      d_grid_vec_partial_2D = d_grid_vec_partial( :,k)
      call gather_lonlat_gridded_data_to_primary_dp_2D( grid, d_grid_vec_partial_2D, d_grid_2D)
      if (par%primary) d_grid( :,:,k) = d_grid_2D
    end do

    ! Clean up after yourself
    if (par%primary) deallocate( d_grid_2D)
    deallocate( d_grid_vec_partial_2D)

    ! Add routine to path
    call finalise_routine( routine_name)

  end subroutine gather_lonlat_gridded_data_to_primary_dp_3D

end module lonlat_grid_basic
