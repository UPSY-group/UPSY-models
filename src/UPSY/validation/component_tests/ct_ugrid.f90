module ct_ugrid

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mpi_basic, only: par
  use xy_grid_basic, only: type_xy_grid
  use mesh_basic, only: type_mesh
  use UPSY_main, only: UPSY
  use netcdf_io_main, only: open_existing_netcdf_file_for_reading, setup_xy_grid_from_file, &
    setup_mesh_from_file, close_netcdf_file
  use assertions_basic, only: assert
  use ugrid_basic, only: type_ugrid
  use Arakawa_grid_mod, only: Arakawa_grid
  use netcdf_io_main, only: save_ugrid_as_netcdf
  use lonlat_grid_basic, only: type_lonlat_grid, setup_lonlat_grid

  implicit none

  private

  public :: run_all_ugrid_component_tests

contains

  subroutine run_all_ugrid_component_tests( output_dir, test_grid_filenames, test_mesh_filenames)

    ! In/output variables:
    character(len=*),               intent(in) :: output_dir
    character(len=*), dimension(:), intent(in) :: test_grid_filenames
    character(len=*), dimension(:), intent(in) :: test_mesh_filenames

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'run_all_ugrid_component_tests'
    integer                       :: i
    character(len=:), allocatable :: test_grid_filename
    character(len=:), allocatable :: test_mesh_filename

    ! Add routine to call stack
    call init_routine( routine_name)

    if (par%primary) write(0,*) '  Running ugrid component tests...'
    if (par%primary) write(0,*) ''

    do i = 1, size( test_grid_filenames)
      test_grid_filename = trim( test_grid_filenames( i))
      call run_ugrid_tests_on_xy_grid( output_dir, test_grid_filename)
    end do

    do i = 1, size( test_mesh_filenames)
      test_mesh_filename = trim( test_mesh_filenames( i))
      call run_ugrid_tests_on_mesh( output_dir, test_mesh_filename)
    end do

    call run_ugrid_tests_on_lonlat_grids( output_dir)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_all_ugrid_component_tests

  subroutine run_ugrid_tests_on_xy_grid( output_dir, test_grid_filename)

    ! In/output variables:
    character(len=*), intent(in) :: output_dir
    character(len=*), intent(in) :: test_grid_filename

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'run_ugrid_tests_on_xy_grid'
    type(type_xy_grid)            :: xy_grid
    character(len=:), allocatable :: xy_grid_raw_name
    integer                       :: ncid
    type(type_ugrid)              :: ugrid_a
    character(len=:), allocatable :: filename_a

    ! Add routine to call stack
    call init_routine( routine_name)

    xy_grid_raw_name = test_grid_filename( index( test_grid_filename,'/', back = .true.)+1: &
      len_trim( test_grid_filename))
    if (par%primary) write(0,*) '      Running ugrid tests on x/y-grid ', &
      UPSY%stru%colour_string( trim( xy_grid_raw_name),'light blue'), '...'

    ! Set up the x/y-grid from the file
    call open_existing_netcdf_file_for_reading( trim( test_grid_filename), ncid)
    call setup_xy_grid_from_file( test_grid_filename, ncid, xy_grid)
    call close_netcdf_file( ncid)

    ! Convert x/y-grid to ugrid and save to NetCDF
    call ugrid_a%build_from_grid( xy_grid, Arakawa_grid%a())
    filename_a = trim( output_dir) // '/ugrid_' // xy_grid_raw_name( 1:len_trim( xy_grid_raw_name)-3) // '_a.nc'
    call save_ugrid_as_netcdf( filename_a, ugrid_a)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_xy_grid

  subroutine run_ugrid_tests_on_mesh( output_dir, test_mesh_filename)

    ! In/output variables:
    character(len=*), intent(in) :: output_dir
    character(len=*), intent(in) :: test_mesh_filename

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'run_ugrid_tests_on_mesh'
    type(type_mesh)               :: mesh
    character(len=:), allocatable :: mesh_raw_name
    integer                       :: ncid
    type(type_ugrid)              :: ugrid_a, ugrid_b
    character(len=:), allocatable :: filename_a, filename_b

    ! Add routine to call stack
    call init_routine( routine_name)

    mesh_raw_name = test_mesh_filename( index( test_mesh_filename,'/', back = .true.)+1: &
      len_trim( test_mesh_filename))
    if (par%primary) write(0,*) '      Running ugrid tests on mesh ', &
      UPSY%stru%colour_string( trim( mesh_raw_name),'light blue'), '...'

    ! Set up the mesh from the file (includes calculating secondary geometry data and matrix operators)
    call open_existing_netcdf_file_for_reading( trim( test_mesh_filename), ncid)
    call setup_mesh_from_file( test_mesh_filename, ncid, mesh)
    call close_netcdf_file( ncid)

    ! Check mesh self-consistency
    call assert( mesh%is_self_consistent(), 'mesh is not self-consistent')

    ! Convert mesh to ugrid and save to NetCDF
    call ugrid_a%build_from_grid( mesh, Arakawa_grid%a())
    filename_a = trim( output_dir) // '/ugrid_' // mesh_raw_name( 1:len_trim( mesh_raw_name)-3) // '_a.nc'
    call save_ugrid_as_netcdf( filename_a, ugrid_a)

    call ugrid_b%build_from_grid( mesh, Arakawa_grid%b())
    filename_b = trim( output_dir) // '/ugrid_' // mesh_raw_name( 1:len_trim( mesh_raw_name)-3) // '_b.nc'
    call save_ugrid_as_netcdf( filename_b, ugrid_b)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_mesh

  subroutine run_ugrid_tests_on_lonlat_grids( output_dir)

    ! In/output variables:
    character(len=*), intent(in) :: output_dir

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'run_ugrid_tests_on_lonlat_grids'
    type(type_lonlat_grid), allocatable :: lonlat_grid
    integer, dimension(5), parameter    :: ns = [45, 90, 180, 360, 720]
    integer                             :: ni, nlon, nlat
    character(len=1024)                 :: name

    ! Add routine to call stack
    call init_routine( routine_name)

    do ni = 1, size( ns,1)

      allocate( lonlat_grid)

      nlon = ns( ni)
      nlat = ns( ni) + 1

      name = 'test_lonlat_grid_nlon{int_01}_nlat{int_02}'
      name = UPSY%stru%insert_val_into_string_int( name, '{int_01}', nlon)
      name = UPSY%stru%insert_val_into_string_int( name, '{int_02}', nlat)

      call setup_lonlat_grid( name, nlon, nlat, lonlat_grid)

      call run_ugrid_tests_on_lonlat_grid( output_dir, lonlat_grid)

      deallocate( lonlat_grid)

    end do

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_lonlat_grids

  subroutine run_ugrid_tests_on_lonlat_grid( output_dir, lonlat_grid)

    ! In/output variables:
    character(len=*),       intent(in) :: output_dir
    type(type_lonlat_grid), intent(in) :: lonlat_grid

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'run_ugrid_tests_on_lonlat_grid'
    type(type_ugrid)              :: ugrid
    real(dp), parameter           :: lambda_M    = 0._dp
    real(dp), parameter           :: phi_M       = -90._dp
    real(dp), parameter           :: beta_stereo = 71._dp
    real(dp), parameter           :: xmin        = -3040e3_dp
    real(dp), parameter           :: xmax        =  3040e3_dp
    real(dp), parameter           :: ymin        = -3040e3_dp
    real(dp), parameter           :: ymax        =  3040e3_dp
    character(len=:), allocatable :: filename

    ! Add routine to call stack
    call init_routine( routine_name)

    if (par%primary) write(0,*) '      Running ugrid tests on lon/lat-grid ', &
      UPSY%stru%colour_string( trim( lonlat_grid%name),'light blue'), '...'

    call ugrid%build_from_grid( lonlat_grid, UPSY%Arakawa_grid%a(), &
      lambda_M = lambda_M, phi_M = phi_M, beta_stereo = beta_stereo, &
      xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax)

    filename = trim( output_dir) // '/ugrid_' // trim( lonlat_grid%name) // '.nc'
    call save_ugrid_as_netcdf( filename, ugrid)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_ugrid_tests_on_lonlat_grid

end module ct_ugrid
