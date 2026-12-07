module xy_grid_basic

  ! Functions for working with simple square x/y-grids

  use precisions, only: dp
  use mpi_basic, only: par
  use call_stack_and_comp_time_tracking, only: crash, init_routine, finalise_routine
  use basic_grid_mod, only: atype_grid
  use parameters
  use reallocate_mod, only: reallocate
  use interpolation, only: linint_points
  use projections, only: inverse_oblique_sg_projection
  use mpi_distributed_memory, only: partition_list
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use mpi_f08, only: MPI_ALLREDUCE, MPI_INTEGER, MPI_MIN, MPI_MAX
  use parallel_array_info_type, only: type_par_arr_info

  implicit none

  private

  public :: type_xy_grid

  type, extends(atype_grid) :: type_xy_grid
    ! A regular x/y-grid

    ! Basic properties
    integer                                 :: nx           !           Number of grid cells in the x-direction
    integer                                 :: ny           !           Number of grid cells in the x-direction
    integer                                 :: n            !           Total number of grid cells (= nx * ny)
    real(dp)                                :: dx           ! [m]       Resolution (square grid, so dy = dx)
    real(dp), dimension(:    ), allocatable :: x            ! [m]       x-coordinates
    real(dp), dimension(:    ), allocatable :: y            ! [m]       y-coordinates
    real(dp)                                :: xmin         ! [m]       x and y range of the square covered by the grid
    real(dp)                                :: xmax         ! [m]
    real(dp)                                :: ymin         ! [m]
    real(dp)                                :: ymax         ! [m]

    ! Remapping data
    real(dp)                                :: tol_dist     ! [m]       Horizontal distance tolerance; points closer together than this are assumed to be identical (typically set to a billionth of linear domain size)
    integer,  dimension(:,:  ), allocatable :: ij2n, n2ij   !           Conversion table for grid-form vs. vector-form data

    ! Lon/lat-coordinates
    real(dp)                                :: lambda_M
    real(dp)                                :: phi_M
    real(dp)                                :: beta_stereo
    real(dp), dimension(:,:  ), allocatable :: lon, lat

    ! Parallelisation
    integer                                 :: n1,n2,n_loc  ! Matrix rows owned by each process
    type(type_par_arr_info)                 :: pai

  contains

    procedure, public  :: setup                 => setup_xy_grid
    procedure, public  :: deallocate            => deallocate_xy_grid
    procedure, public  :: calc_secondary_data   => calc_secondary_xy_grid_data
    procedure, public  :: calc_matrix_operators => calc_xy_grid_matrix_operators
    procedure, private :: calc_field_to_vector_form_translation_tables
    procedure, private :: setup_parallelisation
    procedure, public  :: ij2fi, iijj2ni

  end type type_xy_grid

contains

  subroutine setup_xy_grid( self, name, xmin, xmax, ymin, ymax, dx, lambda_M, phi_M, beta_stereo)
    !< Set up a square grid that covers the specified domain

    ! In/output variables:
    class(type_xy_grid), intent(inout) :: self
    character(len=*),    intent(in   ) :: name
    real(dp),            intent(in   ) :: xmin, xmax, ymin, ymax        ! [m] Domain
    real(dp),            intent(in   ) :: dx                            ! [m] Resolution
    real(dp), optional,  intent(in   ) :: lambda_M, phi_M, beta_stereo

    ! Local variables:
    character(len=*), parameter :: routine_name = 'setup_xy_grid'
    real(dp)                    :: xmid, ymid
    integer                     :: nx_pos, ny_pos
    integer                     :: i,j,ii,jj

    ! Add routine to path
    call init_routine( routine_name)

    self%name = name
    self%dx = dx

    ! Determine how many grid points are needed to fully cover the domain

    xmid = (xmin + xmax) / 2._dp
    nx_pos = 0
    do while (xmid + real( nx_pos,dp) * self%dx + self%dx / 2._dp < xmax)
      nx_pos = nx_pos + 1
    end do
    self%nx = 1 + 2 * nx_pos

    ymid = (ymin + ymax) / 2._dp
    ny_pos = 0
    do while (ymid + real( ny_pos,dp) * self%dx + self%dx / 2._dp < ymax)
      ny_pos = ny_pos + 1
    end do
    self%ny = 1 + 2 * ny_pos

    ! Fill in x and y
    allocate( self%x( self%nx))
    allocate( self%y( self%ny))

    do i = 1, self%nx
      ii = i - (nx_pos+1)
      self%x( i) = xmid + real( ii,dp) * self%dx
    end do

    do j = 1, self%ny
      jj = j - (ny_pos+1)
      self%y( j) = ymid + real( jj,dp) * self%dx
    end do

    ! Calculate secondary grid geometry data
    call self%calc_secondary_data( lambda_M, phi_M, beta_stereo)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine setup_xy_grid

  subroutine deallocate_xy_grid( self)

    ! In/output variables:
    class(type_xy_grid), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'deallocate_xy_grid'

    ! Add routine to path
    call init_routine( routine_name)

    if (allocated( self%x   )) deallocate( self%x   )
    if (allocated( self%y   )) deallocate( self%y   )
    if (allocated( self%lon )) deallocate( self%lon )
    if (allocated( self%lat )) deallocate( self%lat )
    if (allocated( self%ij2n)) deallocate( self%ij2n)
    if (allocated( self%n2ij)) deallocate( self%n2ij)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine deallocate_xy_grid

  subroutine calc_secondary_xy_grid_data( self, lambda_M, phi_M, beta_stereo)
    !< Calculate secondary geometry data for a square grid

    ! In/output variables:
    class(type_xy_grid), intent(inout) :: self
    real(dp), optional,  intent(in   ) :: lambda_M, phi_M, beta_stereo

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_secondary_xy_grid_data'
    integer                     :: i,j
    real(dp), parameter         :: tol = 1E-9_dp

    ! Add routine to path
    call init_routine( routine_name)

    ! Resolution
    self%dx = abs( self%x( 2) - self%x( 1))

    ! Safety
    do i = 1, self%nx-1
      if (1._dp - abs(self%x( i+1) - self%x( i)) / self%dx > 1E-6_dp) then
        call crash( trim( self%name) // '" has an irregular x-dimension!')
      end if
    end do
    do j = 1, self%ny-1
      if (1._dp - abs(self%y( j+1) - self%y( j)) / self%dx > 1E-6_dp) then
        call crash( trim( self%name) // '" has an irregular y-dimension!')
      end if
    end do

    ! Domain size
    self%xmin = minval( self%x)
    self%xmax = maxval( self%x)
    self%ymin = minval( self%y)
    self%ymax = maxval( self%y)

    ! Tolerance; points lying within this distance of each other are treated as identical
    self%tol_dist = ((self%xmax - self%xmin) + (self%ymax - self%ymin)) * tol / 2._dp

    call self%calc_field_to_vector_form_translation_tables()
    call self%setup_parallelisation()

    ! Lon/lat-coordinates
    if (present( lambda_M) .or. present( phi_M) .or. present( beta_stereo)) then

      ! Safety
      if (.not. (present( lambda_M) .and. present( phi_M) .and. present( beta_stereo))) then
        call crash('need lambda_M, phi_M, and beta_stereo!')
      end if

      ! allocate memory
      allocate( self%lon( self%nx, self%ny))
      allocate( self%lat( self%nx, self%ny))

      ! Calculate lon/lat-coordinates for each grid point using the provided oblique stereographic projection parameters
      do i = 1, self%nx
      do j = 1, self%ny
        call inverse_oblique_sg_projection( self%x( i), self%y( j), lambda_M, phi_M, beta_stereo, self%lon( i,j), self%lat( i,j))
      end do
      end do

    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_secondary_xy_grid_data

  subroutine calc_xy_grid_matrix_operators( self, M_ddx_CSR, M_ddy_CSR)
    !< Calculate matrix operators for partial derivatives on a regular grid
    !< (needed for conservative remapping)

    ! In/output variables:
    class(type_xy_grid),      intent(in   ) :: self
    type(type_CSR_matrix_dp), intent(  out) :: M_ddx_CSR, M_ddy_CSR

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_xy_grid_matrix_operators'
    integer                     :: ncols, nrows, ncols_loc, nrows_loc, nnz_per_row_est, nnz_est_proc
    integer                     :: row, i, j, col
    real(dp)                    :: valpos, valneg

    ! Add routine to path
    call init_routine( routine_name)

    ! == Initialise the matrices using the native UFEMISM CSR-matrix format
    ! =====================================================================

    ! Matrix size
    ncols           = self%n      ! from
    ncols_loc       = self%n_loc
    nrows           = self%n      ! to
    nrows_loc       = self%n_loc
    nnz_per_row_est = 2
    nnz_est_proc    = nrows_loc * nnz_per_row_est

    call M_ddx_CSR%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc)
    call M_ddy_CSR%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc)

    ! == Fill matrix coefficients
    ! ===========================

    valpos =  1._dp / (2._dp * self%dx)
    valneg = -1._dp / (2._dp * self%dx)

    do row = self%n1, self%n2

      ! Grid indices
      i = self%n2ij( row,1)
      j = self%n2ij( row,2)

      ! Skip the border
      if (i == 1 .or. i == self%nx .or. j == 1 .or. j == self%ny) then
        M_ddx_CSR%ptr( row+1) = M_ddx_CSR%ptr( row)
        M_ddy_CSR%ptr( row+1) = M_ddy_CSR%ptr( row)
        cycle
      end if

    ! == d/dx

      ! Left
      col = self%ij2n( i-1,j)
      M_ddx_CSR%nnz = M_ddx_CSR%nnz + 1
      M_ddx_CSR%ind( M_ddx_CSR%nnz) = col
      M_ddx_CSR%val( M_ddx_CSR%nnz) = valneg

      ! Left
      col = self%ij2n( i+1,j)
      M_ddx_CSR%nnz = M_ddx_CSR%nnz + 1
      M_ddx_CSR%ind( M_ddx_CSR%nnz) = col
      M_ddx_CSR%val( M_ddx_CSR%nnz) = valpos

      ! Ptr
      M_ddx_CSR%ptr( row+1) = M_ddx_CSR%ptr( row) + 2

    ! == d/dy

      ! Left
      col = self%ij2n( i,j-1)
      M_ddy_CSR%nnz = M_ddy_CSR%nnz + 1
      M_ddy_CSR%ind( M_ddy_CSR%nnz) = col
      M_ddy_CSR%val( M_ddy_CSR%nnz) = valneg

      ! Left
      col = self%ij2n( i,j+1)
      M_ddy_CSR%nnz = M_ddy_CSR%nnz + 1
      M_ddy_CSR%ind( M_ddy_CSR%nnz) = col
      M_ddy_CSR%val( M_ddy_CSR%nnz) = valpos

      ! Ptr
      M_ddy_CSR%ptr( row+1) = M_ddy_CSR%ptr( row) + 2

    end do ! DO row = grid%n1, grid%n2

    call M_ddx_CSR%finalise
    call M_ddy_CSR%finalise

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_xy_grid_matrix_operators

  subroutine calc_field_to_vector_form_translation_tables( self)
    !< Calculate grid-cell-to-matrix-row translation tables

    ! In/output variables
    class(type_xy_grid), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_field_to_vector_form_translation_tables'
    integer                     :: i,j,fi

    ! Add routine to path
    call init_routine( routine_name)

    ! Total number of grid cells
    self%n = self%nx * self%ny

    ! Allocate memory
    if (allocated( self%ij2n)) deallocate( self%ij2n)
    if (allocated( self%n2ij)) deallocate( self%n2ij)
    allocate( self%ij2n( self%nx, self%ny), source = 0)
    allocate( self%n2ij( self%n , 2      ), source = 0)

    ! Fill in tables
    do i = 1, self%nx
    do j = 1, self%ny
      fi = self%ij2fi( i,j)
      self%ij2n( i,j) = fi
      self%n2ij( fi,:) = [i,j]
    end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_field_to_vector_form_translation_tables

  subroutine setup_parallelisation( grid)

    ! In/output variables
    class(type_xy_grid), intent(inout) :: grid

    ! Local variables:
    character(len=*), parameter :: routine_name = 'setup_parallelisation'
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

  end subroutine setup_parallelisation

  pure function iijj2ni( self,ii,jj) result( ni)
    class(type_xy_grid), intent(in) :: self
    integer,             intent(in) :: ii,jj
    integer                         :: ni
    ni = (ii-1) * (self%ny+1) + jj
  end function iijj2ni

  pure function ij2fi( self,i,j) result( fi)
    class(type_xy_grid), intent(in) :: self
    integer,             intent(in) :: i,j
    integer                         :: fi
    fi = (i-1) * (self%ny) + j
  end function ij2fi

end module xy_grid_basic
