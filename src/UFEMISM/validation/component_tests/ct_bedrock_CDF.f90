module ct_bedrock_CDF

  use precisions, only: dp
  use UPSY_main, only: UPSY
  use mpi_f08, only: MPI_COMM_WORLD, MPI_BCAST, MPI_CHAR
  use model_configuration, only: C
  use mpi_basic, only: par
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mesh_basic, only: type_mesh
  use ice_model_main, only: type_ice_model
  use netcdf_io_main, only: open_existing_netcdf_file_for_reading, setup_mesh_from_file, &
    close_netcdf_file, create_new_netcdf_file_for_writing, setup_mesh_in_netcdf_file, &
    add_field_mesh_dp_2D_notime, write_to_field_multopt_mesh_dp_2D_notime
  use assertions_basic, only: assert
  use parameters, only: pi
  use ice_model_memory, only: allocate_ice_model
  use reference_geometry_types, only: type_reference_geometry
  use reference_geometries_main, only: initialise_reference_geometry_raw_idealised
  use netcdf_bedrock_CDF, only: setup_bedrock_CDF_in_netcdf_file

  implicit none

  private

  public :: run_all_bedrock_CDF_component_tests

contains

  subroutine run_all_bedrock_CDF_component_tests( foldername_output, test_mesh_filenames)

    ! In/output variables:
    character(len=*),               intent(in) :: foldername_output
    character(len=*), dimension(:), intent(in) :: test_mesh_filenames

    ! Local variables:
    character(len=*), parameter :: routine_name = 'run_all_bedrock_CDF_component_tests'
    integer                     :: i

    ! Add routine to call stack
    call init_routine( routine_name)

    if (par%primary) write(0,*) '  Running bedrock CDF component tests...'
    if (par%primary) write(0,*) ''

    do i = 1, size( test_mesh_filenames,1)
      call run_bedrock_CDF_test_on_mesh( foldername_output, test_mesh_filenames( i))
    end do

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_all_bedrock_CDF_component_tests

  subroutine run_bedrock_CDF_test_on_mesh( foldername_output, test_mesh_filename)

    ! In/output variables:
    character(len=*), intent(in) :: foldername_output
    character(len=*), intent(in) :: test_mesh_filename

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'run_bedrock_CDF_test_on_mesh'
    integer                       :: ncid
    type(type_mesh)               :: mesh
    type(type_ice_model)          :: ice
    type(type_reference_geometry) :: refgeo
    real(dp), parameter           :: dx_grid = 4e3_dp

    ! Add routine to call stack
    call init_routine( routine_name)

    if (par%primary) write(0,*) '      Running bedrock CDF test on mesh ', &
      UPSY%stru%colour_string(trim(test_mesh_filename( index( test_mesh_filename,'/',back=.true.)+1:&
      len_trim( test_mesh_filename))),'light blue'), '...'

    ! Set up the mesh from the file (includes calculating secondary geometry data and matrix operators)
    call open_existing_netcdf_file_for_reading( trim(test_mesh_filename), ncid)
    call setup_mesh_from_file( test_mesh_filename, ncid, 'none', mesh)
    call close_netcdf_file( ncid)

    ! Check mesh self-consistency
    call assert( mesh%is_self_consistent(), 'mesh is not self-consistent')

    call initialise_reference_geometry_raw_idealised( 'ANT', 'refgeo_for_bedrock_CDF', refgeo, &
      'sinsin', dx_grid, 'none')
    call allocate_ice_model( mesh, ice, 'ANT')

    C%choice_subgrid_grounded_fraction = 'bedrock_CDF'
    C%output_dir = foldername_output
    call ice%geom%initialise_bedrock_CDFs( mesh, refgeo, 'ANT')

    call write_results_to_file( foldername_output, test_mesh_filename, mesh, ice)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_bedrock_CDF_test_on_mesh

  subroutine write_results_to_file( foldername_output, test_mesh_filename, mesh, ice)

    ! In/output variables:
    character(len=*),     intent(in) :: foldername_output
    character(len=*),     intent(in) :: test_mesh_filename
    type(type_mesh),      intent(in) :: mesh
    type(type_ice_model), intent(in) :: ice

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'write_results_to_file'
    character(len=1024)           :: mesh_name
    integer                       :: i
    character(len=:), allocatable :: filename
    integer                       :: ncid

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Create a file and write the mesh to it
    mesh_name = test_mesh_filename( 1:len_trim( test_mesh_filename)-3)
    i = index( mesh_name, '/', back = .true.)
    mesh_name = mesh_name( i+1:len_trim( mesh_name))
    filename = trim( foldername_output) // '/res_' // trim( mesh_name) // '.nc'
    call create_new_netcdf_file_for_writing( filename, ncid)
    call setup_mesh_in_netcdf_file( filename, ncid, mesh)

    ! Add all the variables
    call setup_bedrock_CDF_in_netcdf_file( mesh, filename, ncid, ice%geom)

    ! Close the file
    call close_netcdf_file( ncid)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine write_results_to_file

end module ct_bedrock_CDF
