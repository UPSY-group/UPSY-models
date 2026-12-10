module ct_ugrid

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mpi_basic, only: par
  use xy_grid_basic, only: type_xy_grid
  use mesh_basic, only: type_mesh
  use UPSY_main, only: UPSY
  use netcdf_io_main, only: open_existing_netcdf_file_for_reading, setup_xy_grid_from_file, &
    setup_lonlat_grid_from_file, setup_mesh_from_file, close_netcdf_file
  use assertions_basic, only: assert
  use ugrid_basic, only: type_ugrid
  use Arakawa_grid_mod, only: Arakawa_grid
  use netcdf_io_main, only: save_ugrid_as_netcdf
  use lonlat_grid_basic, only: type_lonlat_grid, setup_lonlat_grid

  implicit none

  private

  public :: run_all_ugrid_component_tests

contains

  subroutine run_all_ugrid_component_tests( output_dir, test_xy_grid_filenames, test_lonlat_grid_filenames, test_mesh_filenames)

    ! In/output variables:
    character(len=*),               intent(in) :: output_dir
    character(len=*), dimension(:), intent(in) :: test_xy_grid_filenames
    character(len=*), dimension(:), intent(in) :: test_lonlat_grid_filenames
    character(len=*), dimension(:), intent(in) :: test_mesh_filenames

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'run_all_ugrid_component_tests'
    integer                       :: i
    character(len=:), allocatable :: test_xy_grid_filename
    character(len=:), allocatable :: test_lonlat_grid_filename
    character(len=:), allocatable :: test_mesh_filename

    ! Add routine to call stack
    call init_routine( routine_name)

    if (par%primary) write(0,*) '  Running ugrid component tests...'
    if (par%primary) write(0,*) ''

    do i = 1, size( test_xy_grid_filenames)
      test_xy_grid_filename = trim( test_xy_grid_filenames( i))
      call run_ugrid_tests_on_xy_grid( output_dir, test_xy_grid_filename)
    end do

    do i = 1, size( test_lonlat_grid_filenames)
      test_lonlat_grid_filename = trim( test_lonlat_grid_filenames( i))
      call run_ugrid_tests_on_lonlat_grid( output_dir, test_lonlat_grid_filename)
    end do

    do i = 1, size( test_mesh_filenames)
      test_mesh_filename = trim( test_mesh_filenames( i))
      call run_ugrid_tests_on_mesh( output_dir, test_mesh_filename)
    end do

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_all_ugrid_component_tests

  subroutine run_ugrid_tests_on_xy_grid( output_dir, test_xy_grid_filename)

    ! In/output variables:
    character(len=*), intent(in) :: output_dir
    character(len=*), intent(in) :: test_xy_grid_filename

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'run_ugrid_tests_on_xy_grid'
    type(type_xy_grid)                 :: xy_grid
    character(len=:), allocatable      :: xy_grid_raw_name
    integer                            :: ncid
    type(type_ugrid)                   :: ugrid_a
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid
    integer, dimension(:), allocatable :: i_grid_to_i_ugrid
    character(len=:), allocatable      :: filename_a

    ! Add routine to call stack
    call init_routine( routine_name)

    xy_grid_raw_name = test_xy_grid_filename( index( test_xy_grid_filename,'/', back = .true.)+1: &
      len_trim( test_xy_grid_filename))
    if (par%primary) write(0,*) '      Running ugrid tests on x/y-grid ', &
      UPSY%stru%colour_string( trim( xy_grid_raw_name),'light blue'), '...'

    ! Set up the x/y-grid from the file
    call open_existing_netcdf_file_for_reading( trim( test_xy_grid_filename), ncid)
    call setup_xy_grid_from_file( test_xy_grid_filename, ncid, 'none', xy_grid)
    call close_netcdf_file( ncid)

    ! Convert x/y-grid to ugrid and save to NetCDF
    call ugrid_a%build_from_grid( xy_grid, Arakawa_grid%a(), i_ugrid_to_i_grid, i_grid_to_i_ugrid)
    filename_a = trim( output_dir) // '/ugrid_' // xy_grid_raw_name( 1:len_trim( xy_grid_raw_name)-3) // '_a.nc'
    call save_ugrid_as_netcdf( filename_a, ugrid_a)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_xy_grid

  subroutine run_ugrid_tests_on_lonlat_grid( output_dir, test_lonlat_grid_filename)

    ! In/output variables:
    character(len=*), intent(in) :: output_dir
    character(len=*), intent(in) :: test_lonlat_grid_filename

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'run_ugrid_tests_on_lonlat_grid'
    type(type_lonlat_grid)             :: lonlat_grid
    character(len=:), allocatable      :: lonlat_grid_raw_name
    integer                            :: ncid
    type(type_ugrid)                   :: ugrid
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid
    integer, dimension(:), allocatable :: i_grid_to_i_ugrid
    character(len=:), allocatable      :: filename
    real(dp), parameter                :: xmin        = -3040e3_dp
    real(dp), parameter                :: xmax        =  3040e3_dp
    real(dp), parameter                :: ymin        = -3040e3_dp
    real(dp), parameter                :: ymax        =  3040e3_dp

    ! Add routine to call stack
    call init_routine( routine_name)

    lonlat_grid_raw_name = test_lonlat_grid_filename( index( test_lonlat_grid_filename,'/', back = .true.)+1: &
      len_trim( test_lonlat_grid_filename))
    if (par%primary) write(0,*) '      Running ugrid tests on lon/lat-grid ', &
      UPSY%stru%colour_string( trim( lonlat_grid_raw_name),'light blue'), '...'

    ! Set up the lon/lat-grid from the file
    call open_existing_netcdf_file_for_reading( trim( test_lonlat_grid_filename), ncid)
    call setup_lonlat_grid_from_file( test_lonlat_grid_filename, ncid, lonlat_grid)
    call close_netcdf_file( ncid)

    ! Convert lon/lat-grid to ugrid and save to NetCDF
    call ugrid%build_from_grid( lonlat_grid, UPSY%Arakawa_grid%a(), &
      i_ugrid_to_i_grid, i_grid_to_i_ugrid, &
      choice_projection = 'oblique_stereographic_Antarctica', &
      xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax)

    filename = trim( output_dir) // '/ugrid_' // lonlat_grid_raw_name( 1:len_trim( lonlat_grid_raw_name)-3) // '.nc'
    call save_ugrid_as_netcdf( filename, ugrid)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_lonlat_grid

  subroutine run_ugrid_tests_on_mesh( output_dir, test_mesh_filename)

    ! In/output variables:
    character(len=*), intent(in) :: output_dir
    character(len=*), intent(in) :: test_mesh_filename

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'run_ugrid_tests_on_mesh'
    type(type_mesh)                    :: mesh
    character(len=:), allocatable      :: mesh_raw_name
    integer                            :: ncid
    type(type_ugrid)                   :: ugrid_a, ugrid_b
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_a
    integer, dimension(:), allocatable :: i_grid_to_i_ugrid_a
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_b
    integer, dimension(:), allocatable :: i_grid_to_i_ugrid_b
    character(len=:), allocatable      :: filename_a, filename_b

    ! Add routine to call stack
    call init_routine( routine_name)

    mesh_raw_name = test_mesh_filename( index( test_mesh_filename,'/', back = .true.)+1: &
      len_trim( test_mesh_filename))
    if (par%primary) write(0,*) '      Running ugrid tests on mesh ', &
      UPSY%stru%colour_string( trim( mesh_raw_name),'light blue'), '...'

    ! Set up the mesh from the file (includes calculating secondary geometry data and matrix operators)
    call open_existing_netcdf_file_for_reading( trim( test_mesh_filename), ncid)
    call setup_mesh_from_file( test_mesh_filename, ncid, 'none', mesh)
    call close_netcdf_file( ncid)

    ! Check mesh self-consistency
    call assert( mesh%is_self_consistent(), 'mesh is not self-consistent')

    ! Convert mesh to ugrid and save to NetCDF
    call ugrid_a%build_from_grid( mesh, Arakawa_grid%a(), i_ugrid_to_i_grid_a, i_grid_to_i_ugrid_a)
    filename_a = trim( output_dir) // '/ugrid_' // mesh_raw_name( 1:len_trim( mesh_raw_name)-3) // '_a.nc'
    call save_ugrid_as_netcdf( filename_a, ugrid_a)

    call ugrid_b%build_from_grid( mesh, Arakawa_grid%b(), i_ugrid_to_i_grid_b, i_grid_to_i_ugrid_b)
    filename_b = trim( output_dir) // '/ugrid_' // mesh_raw_name( 1:len_trim( mesh_raw_name)-3) // '_b.nc'
    call save_ugrid_as_netcdf( filename_b, ugrid_b)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_mesh

end module ct_ugrid
