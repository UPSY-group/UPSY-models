module ut_remapping_cdf_over_cell

  ! Unit tests for the cdf_over_cell remapping method (x/y-grid to mesh vertices/triangles)
  !
  ! The source field is f(x,y) = x, on a grid that is much finer than the mesh. The tests check:
  !   - geometry   : the first (min) and last (max) bins lie within dx of the leftmost and
  !                  rightmost x of the destination cell (independent of the remapping code:
  !                  every overlapping grid cell has its centre within dx/2 of the cell's x-range,
  !                  and the grid cells containing the cell's extreme points overlap with it)
  !   - monotonic  : the bins are non-decreasing
  !   - minmax     : the first and last bins equal the results of minval_over_cell/maxval_over_cell
  !   - nbins      : a different number of bins gives the same first and last bins
  !   - hybrid     : a hybrid distributed/shared destination array gives the same result

  use precisions, only: dp
  use mpi_basic, only: par
  use parameters, only: pi
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use ut_basic, only: unit_test
  use mesh_basic, only: type_mesh
  use xy_grid_basic, only: type_xy_grid
  use mpi_f08, only: MPI_WIN, MPI_ALLREDUCE, MPI_IN_PLACE, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD
  use mpi_distributed_shared_memory, only: allocate_dist_shared, deallocate_dist_shared
  use mesh_memory, only: allocate_mesh_primary, crop_mesh_primary
  use mesh_dummy_meshes, only: initialise_dummy_mesh_5
  use mesh_refinement_basic, only: refine_mesh_uniform
  use mesh_Lloyds_algorithm, only: Lloyds_algorithm_single_iteration
  use mesh_secondary, only: calc_all_secondary_mesh_data
  use mesh_disc_calc_matrix_operators_2D, only: calc_all_matrix_operators_mesh
  use UPSY_main, only: UPSY

  implicit none

  private

  public :: test_remapping_cdf_over_cell

  real(dp), parameter :: xmin = -1._dp
  real(dp), parameter :: xmax =  1._dp
  real(dp), parameter :: ymin = -1._dp
  real(dp), parameter :: ymax =  1._dp
  real(dp), parameter :: dx   =  0.02_dp
  integer,  parameter :: nbins = 5

contains

  subroutine test_remapping_cdf_over_cell( test_name_parent)

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter      :: routine_name = 'test_remapping_cdf_over_cell'
    character(len=1024), parameter      :: test_name_local = 'remapping/cdf_over_cell'
    character(len=1024)                 :: test_name
    type(type_mesh)                     :: mesh
    type(type_xy_grid)                  :: grid
    real(dp)                            :: alpha_min, res_max
    real(dp), dimension(:), allocatable :: d_grid
    integer                             :: n, i

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! Mesh
    call allocate_mesh_primary( mesh, 'dummy_mesh_cdf_over_cell', 100, 200)
    call initialise_dummy_mesh_5( mesh, xmin, xmax, ymin, ymax)
    alpha_min = 25._dp * pi / 180._dp
    res_max   = pi / 18._dp
    call refine_mesh_uniform( mesh, res_max, alpha_min)
    call Lloyds_algorithm_single_iteration( mesh, alpha_min)
    call crop_mesh_primary( mesh)
    call calc_all_secondary_mesh_data( mesh, 0._dp, -90._dp, 71._dp)
    call calc_all_matrix_operators_mesh( mesh)

    ! Grid, much finer than the mesh
    call grid%setup( 'grid_cdf_over_cell', xmin, xmax, ymin, ymax, dx, mesh%lambda_M, mesh%phi_M, mesh%beta_stereo)

    ! Source field f(x,y) = x
    allocate( d_grid( grid%n1: grid%n2))
    do n = grid%n1, grid%n2
      i = grid%n2ij( n,1)
      d_grid( n) = grid%x( i)
    end do

    call test_cdf_over_cell_vertices(  test_name, grid, d_grid, mesh)
    call test_cdf_over_cell_triangles( test_name, grid, d_grid, mesh)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_remapping_cdf_over_cell

  subroutine test_cdf_over_cell_vertices( test_name_parent, grid, d_grid, mesh)

    ! In/output variables:
    character(len=*),                         intent(in) :: test_name_parent
    type(type_xy_grid),                       intent(in) :: grid
    real(dp), dimension(grid%n1:grid%n2),     intent(in) :: d_grid
    type(type_mesh),                          intent(in) :: mesh

    ! Local variables:
    character(len=1024), parameter                :: routine_name = 'test_cdf_over_cell_vertices'
    character(len=1024)                           :: test_name
    real(dp), dimension(mesh%vi1:mesh%vi2,nbins)  :: d_cdf
    real(dp), dimension(mesh%vi1:mesh%vi2,2)      :: d_cdf2
    real(dp), dimension(mesh%vi1:mesh%vi2)        :: d_min, d_max
    real(dp), dimension(mesh%vi1:mesh%vi2)        :: x_lo, x_hi
    real(dp), dimension(:,:), contiguous, pointer :: d_cdf_nih => null()
    type(MPI_WIN)                                 :: wd_cdf_nih
    integer                                       :: vi, nVor

    ! Add routine to call stack
    call init_routine( routine_name)

    test_name = trim( test_name_parent) // '/vertices'

    ! x-range of each Voronoi cell
    do vi = mesh%vi1, mesh%vi2
      nVor = mesh%nVVor( vi)
      x_lo( vi) = minval( mesh%Vor( mesh%VVor( vi,1:nVor),1))
      x_hi( vi) = maxval( mesh%Vor( mesh%VVor( vi,1:nVor),1))
    end do

    ! Remap
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%a(), d_cdf , UPSY%remapping%method%cdf_over_cell())
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%a(), d_cdf2, UPSY%remapping%method%cdf_over_cell())
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%a(), d_min , UPSY%remapping%method%minval_over_cell())
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%a(), d_max , UPSY%remapping%method%maxval_over_cell())

    ! Hybrid destination
    call allocate_dist_shared( d_cdf_nih, wd_cdf_nih, &
      [mesh%pai_V%i1_nih, mesh%pai_V%i2_nih], [1, nbins])
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%a(), d_cdf_nih, UPSY%remapping%method%cdf_over_cell())

    call check_results( test_name, d_cdf, d_cdf2, d_min, d_max, x_lo, x_hi, &
      d_cdf_nih( mesh%vi1:mesh%vi2,:))

    call deallocate_dist_shared( d_cdf_nih, wd_cdf_nih)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_cdf_over_cell_vertices

  subroutine test_cdf_over_cell_triangles( test_name_parent, grid, d_grid, mesh)

    ! In/output variables:
    character(len=*),                         intent(in) :: test_name_parent
    type(type_xy_grid),                       intent(in) :: grid
    real(dp), dimension(grid%n1:grid%n2),     intent(in) :: d_grid
    type(type_mesh),                          intent(in) :: mesh

    ! Local variables:
    character(len=1024), parameter                :: routine_name = 'test_cdf_over_cell_triangles'
    character(len=1024)                           :: test_name
    real(dp), dimension(mesh%ti1:mesh%ti2,nbins)  :: d_cdf
    real(dp), dimension(mesh%ti1:mesh%ti2,2)      :: d_cdf2
    real(dp), dimension(mesh%ti1:mesh%ti2)        :: d_min, d_max
    real(dp), dimension(mesh%ti1:mesh%ti2)        :: x_lo, x_hi
    real(dp), dimension(:,:), contiguous, pointer :: d_cdf_nih => null()
    type(MPI_WIN)                                 :: wd_cdf_nih
    integer                                       :: ti

    ! Add routine to call stack
    call init_routine( routine_name)

    test_name = trim( test_name_parent) // '/triangles'

    ! x-range of each triangle
    do ti = mesh%ti1, mesh%ti2
      x_lo( ti) = minval( mesh%V( mesh%Tri( ti,:),1))
      x_hi( ti) = maxval( mesh%V( mesh%Tri( ti,:),1))
    end do

    ! Remap
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%b(), d_cdf , UPSY%remapping%method%cdf_over_cell())
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%b(), d_cdf2, UPSY%remapping%method%cdf_over_cell())
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%b(), d_min , UPSY%remapping%method%minval_over_cell())
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%b(), d_max , UPSY%remapping%method%maxval_over_cell())

    ! Hybrid destination
    call allocate_dist_shared( d_cdf_nih, wd_cdf_nih, &
      [mesh%pai_Tri%i1_nih, mesh%pai_Tri%i2_nih], [1, nbins])
    call UPSY%remapping%remap( grid, UPSY%Arakawa_grid%a(), d_grid, &
      mesh, UPSY%Arakawa_grid%b(), d_cdf_nih, UPSY%remapping%method%cdf_over_cell())

    call check_results( test_name, d_cdf, d_cdf2, d_min, d_max, x_lo, x_hi, &
      d_cdf_nih( mesh%ti1:mesh%ti2,:))

    call deallocate_dist_shared( d_cdf_nih, wd_cdf_nih)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_cdf_over_cell_triangles

  subroutine check_results( test_name, d_cdf, d_cdf2, d_min, d_max, x_lo, x_hi, d_cdf_hybrid)

    ! In/output variables:
    character(len=*),         intent(in) :: test_name
    real(dp), dimension(:,:), intent(in) :: d_cdf, d_cdf2, d_cdf_hybrid
    real(dp), dimension(:),   intent(in) :: d_min, d_max, x_lo, x_hi

    ! Local variables:
    logical :: test_result
    integer :: k

    ! Geometry
    test_result = &
      all( abs( d_cdf( :,1)     - x_lo) <= dx) .and. &
      all( abs( d_cdf( :,nbins) - x_hi) <= dx)
    call report( test_result, trim( test_name) // '/geometry')

    ! Monotonic
    test_result = .true.
    do k = 1, nbins-1
      test_result = test_result .and. all( d_cdf( :,k+1) >= d_cdf( :,k))
    end do
    call report( test_result, trim( test_name) // '/monotonic')

    ! Consistent with minval_over_cell / maxval_over_cell
    test_result = &
      all( d_cdf( :,1)     == d_min) .and. &
      all( d_cdf( :,nbins) == d_max)
    call report( test_result, trim( test_name) // '/minmax')

    ! Different number of bins
    test_result = &
      all( d_cdf2( :,1) == d_cdf( :,1)) .and. &
      all( d_cdf2( :,2) == d_cdf( :,nbins))
    call report( test_result, trim( test_name) // '/nbins')

    ! Hybrid destination
    test_result = all( d_cdf_hybrid == d_cdf)
    call report( test_result, trim( test_name) // '/hybrid')

  end subroutine check_results

  subroutine report( test_result, test_name)
    !< All processes must pass for the test to pass

    ! In/output variables:
    logical,          intent(in) :: test_result
    character(len=*), intent(in) :: test_name

    ! Local variables:
    logical :: test_result_all
    integer :: ierr

    test_result_all = test_result
    call MPI_ALLREDUCE( MPI_IN_PLACE, test_result_all, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
    call unit_test( test_result_all, test_name)

  end subroutine report

end module ut_remapping_cdf_over_cell
