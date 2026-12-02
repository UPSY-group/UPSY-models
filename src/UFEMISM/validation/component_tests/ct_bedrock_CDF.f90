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
  use Halfar_SIA_solution, only: Halfar
  use conservation_of_mass_main, only: calc_dHi_dt
  use parameters, only: pi
  use ice_model_memory, only: allocate_ice_model

  implicit none

  private

  public :: run_all_bedrock_CDF_component_tests

contains

  subroutine run_all_bedrock_CDF_component_tests( foldername_output, test_mesh_filenames)

    ! In/output variables:
    character(len=*),               intent(in) :: foldername_output
    character(len=*), dimension(:), intent(in) :: test_mesh_filenames

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'run_all_bedrock_CDF_component_tests'
    character(len=1024)            :: foldername_mass_cons
    integer                        :: i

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
    character(len=1024), parameter      :: routine_name = 'run_bedrock_CDF_test_on_mesh'
    integer                             :: ncid
    type(type_mesh)                     :: mesh
    type(type_ice_model)                :: ice
    real(dp), dimension(:), allocatable :: Hi, u_vav_b, v_vav_b, dHi_dt_ex
    character(len=1024)                 :: ice_sheet_name

    ! Add routine to call stack
    call init_routine( routine_name)

    if (par%primary) write(0,*) '      Running bedrock CDF test on mesh ', &
      UPSY%stru%colour_string(trim(test_mesh_filename( index( test_mesh_filename,'/',back=.true.)+1:&
      len_trim( test_mesh_filename))),'light blue'), '...'

    ! Set up the mesh from the file (includes calculating secondary geometry data and matrix operators)
    call open_existing_netcdf_file_for_reading( trim(test_mesh_filename), ncid)
    call setup_mesh_from_file( test_mesh_filename, ncid, mesh)
    call close_netcdf_file( ncid)

    ! Check mesh self-consistency
    call assert( mesh%is_self_consistent(), 'mesh is not self-consistent')

    ! Run all the mapping tests with different test ice sheets
    call allocate_ice_model( mesh, ice, 'ANT')

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine run_bedrock_CDF_test_on_mesh

  ! !> Run the mass conservation test on a particular mesh and a particular ice sheet
  ! subroutine run_mass_cons_test_on_mesh_with_ice_sheet( foldername_output, test_mesh_filename, &
  !   mesh, ice, Hi, u_vav_b, v_vav_b, dHi_dt_ex, ice_sheet_name)

  !   ! In/output variables:
  !   character(len=*),                        intent(in   ) :: foldername_output
  !   character(len=*),                        intent(in   ) :: test_mesh_filename
  !   type(type_mesh),                         intent(in   ) :: mesh
  !   type(type_ice_model),                    intent(inout) :: ice
  !   real(dp), dimension(mesh%vi1:mesh%vi2),  intent(in   ) :: Hi
  !   real(dp), dimension(mesh%ti1:mesh%ti2),  intent(in   ) :: u_vav_b, v_vav_b
  !   real(dp), dimension(mesh%vi1:mesh%vi2),  intent(in   ) :: dHi_dt_ex
  !   character(len=1024),                     intent(in   ) :: ice_sheet_name

  !   ! Local variables:
  !   character(len=1024), parameter         :: routine_name = 'run_mass_cons_test_on_mesh_with_function'
  !   real(dp), dimension(mesh%vi1:mesh%vi2, mesh%nC_mem) :: u_vav_perp
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: dHb
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: SMB
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: BMB, LMB, AMB
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: fraction_margin
  !   logical,  dimension(mesh%vi1:mesh%vi2) :: mask_noice
  !   real(dp)                               :: dt
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: Hi_tplusdt
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: divQ, dHi_dt_target
  !   real(dp), dimension(mesh%vi1:mesh%vi2) :: dHi_dt_expl, dHi_dt_semiimpl, dHi_dt_impl, dHi_dt_overimpl

  !   ! Add routine to call stack
  !   call init_routine( routine_name)

  !   if (par%primary) write(0,*) '       Test ice sheet ' // &
  !     UPSY%stru%colour_string(trim(ice_sheet_name), 'light blue'), '...'

  !   dHb = 0._dp
  !   ice%geom%Hi(mesh%vi1:mesh%vi2) = Hi
  !   ice%geom%Hb(mesh%vi1:mesh%vi2) = 0._dp
  !   ice%geom%SL(mesh%vi1:mesh%vi2) = -100._dp
  !   call ice%geom%calc_all_secondary_geometry_variables( dHb)
  !   SMB             = 0._dp
  !   BMB             = 0._dp
  !   LMB             = 0._dp
  !   AMB             = 0._dp
  !   mask_noice      = .false.
  !   dHi_dt_target   = 0._dp
  !   dt              = 0.1_dp

  !   ice%vel%u_vav_b( mesh%ti1:mesh%ti2) = u_vav_b
  !   ice%vel%v_vav_b( mesh%ti1:mesh%ti2) = v_vav_b
  !   call ice%vel%calc_u_vav_perp()

  !   ! Calculate modelled thinning rates using different solvers
  !   ! =========================================================

  !   ! Explicit
  !   C%choice_ice_integration_method = 'explicit'
  !   call calc_dHi_dt( mesh, ice%geom, ice%vel, SMB, BMB, LMB, AMB, &
  !     mask_noice, dt, dHi_dt_expl, Hi_tplusdt, divQ, dHi_dt_target, ice%Qspill)

  !   ! Semi-implicit
  !   C%choice_ice_integration_method = 'semi-implicit'
  !   C%dHi_semiimplicit_fs = 0.5_dp
  !   call calc_dHi_dt( mesh, ice%geom, ice%vel, SMB, BMB, LMB, AMB, &
  !     mask_noice, dt, dHi_dt_semiimpl, Hi_tplusdt, divQ, dHi_dt_target, ice%Qspill)

  !   ! Implicit
  !   C%choice_ice_integration_method = 'semi-implicit'
  !   C%dHi_semiimplicit_fs = 1._dp
  !   call calc_dHi_dt( mesh, ice%geom, ice%vel, SMB, BMB, LMB, AMB, &
  !     mask_noice, dt, dHi_dt_impl, Hi_tplusdt, divQ, dHi_dt_target, ice%Qspill)

  !   ! Over-implicit
  !   C%choice_ice_integration_method = 'semi-implicit'
  !   C%dHi_semiimplicit_fs = 1.5_dp
  !   call calc_dHi_dt( mesh, ice%geom, ice%vel, SMB, BMB, LMB, AMB, &
  !     mask_noice, dt, dHi_dt_overimpl, Hi_tplusdt, divQ, dHi_dt_target, ice%Qspill)

  !   ! Write results to output
  !   call write_mass_cons_test_results_to_file( &
  !     foldername_output, test_mesh_filename, ice_sheet_name, mesh, Hi, dHi_dt_ex, &
  !     dHi_dt_expl, dHi_dt_semiimpl, dHi_dt_impl, dHi_dt_overimpl)

  !   ! Remove routine from call stack
  !   call finalise_routine( routine_name)

  ! end subroutine run_mass_cons_test_on_mesh_with_ice_sheet

  ! ! !> Write the results of mass conservation test= for a particular mesh to a file.
  ! subroutine write_mass_cons_test_results_to_file( &
  !   foldername_output, test_mesh_filename, function_name, mesh, Hi, dHi_dt_ex, &
  !   dHi_dt_expl, dHi_dt_semiimpl, dHi_dt_impl, dHi_dt_overimpl)

  !   ! In/output variables:
  !   character(len=*),                       intent(in) :: foldername_output
  !   character(len=*),                       intent(in) :: test_mesh_filename
  !   character(len=*),                       intent(in) :: function_name
  !   type(type_mesh),                        intent(in) :: mesh
  !   real(dp), dimension(mesh%vi1:mesh%vi2), intent(in) :: Hi
  !   real(dp), dimension(mesh%vi1:mesh%vi2), intent(in) :: dHi_dt_ex
  !   real(dp), dimension(mesh%vi1:mesh%vi2), intent(in) :: dHi_dt_expl
  !   real(dp), dimension(mesh%vi1:mesh%vi2), intent(in) :: dHi_dt_semiimpl
  !   real(dp), dimension(mesh%vi1:mesh%vi2), intent(in) :: dHi_dt_impl
  !   real(dp), dimension(mesh%vi1:mesh%vi2), intent(in) :: dHi_dt_overimpl

  !   ! Local variables:
  !   character(len=1024), parameter :: routine_name = 'write_mass_cons_test_results_to_file'
  !   integer                        :: ncid
  !   character(len=1024)            :: mesh_name
  !   character(len=1024)            :: filename
  !   integer                        :: i

  !   ! Add routine to call stack
  !   call init_routine( routine_name)

  !   ! Create a file and write the mesh to it
  !   mesh_name = test_mesh_filename( 1:len_trim( test_mesh_filename)-3)
  !   i = index( mesh_name, '/', back = .true.)
  !   mesh_name = mesh_name( i+1:len_trim( mesh_name))
  !   filename = trim( foldername_output) // '/res_' // &
  !     trim( mesh_name) // '_' // trim( function_name) // '.nc'
  !   call create_new_netcdf_file_for_writing( filename, ncid)
  !   call setup_mesh_in_netcdf_file( filename, ncid, mesh)

  !   ! ! Add all the variables
  !   call add_field_mesh_dp_2D_notime( filename, ncid, 'Hi')
  !   call add_field_mesh_dp_2D_notime( filename, ncid, 'dHi_dt_ex')
  !   call add_field_mesh_dp_2D_notime( filename, ncid, 'dHi_dt_explicit')
  !   call add_field_mesh_dp_2D_notime( filename, ncid, 'dHi_dt_semiimplicit')
  !   call add_field_mesh_dp_2D_notime( filename, ncid, 'dHi_dt_implicit')
  !   call add_field_mesh_dp_2D_notime( filename, ncid, 'dHi_dt_overimplicit')

  !   ! Write all the variables
  !   call write_to_field_multopt_mesh_dp_2D_notime( mesh, filename, ncid, 'Hi'                 , Hi)
  !   call write_to_field_multopt_mesh_dp_2D_notime( mesh, filename, ncid, 'dHi_dt_ex'          , dHi_dt_ex)
  !   call write_to_field_multopt_mesh_dp_2D_notime( mesh, filename, ncid, 'dHi_dt_explicit'    , dHi_dt_expl)
  !   call write_to_field_multopt_mesh_dp_2D_notime( mesh, filename, ncid, 'dHi_dt_semiimplicit', dHi_dt_semiimpl)
  !   call write_to_field_multopt_mesh_dp_2D_notime( mesh, filename, ncid, 'dHi_dt_implicit'    , dHi_dt_impl)
  !   call write_to_field_multopt_mesh_dp_2D_notime( mesh, filename, ncid, 'dHi_dt_overimplicit', dHi_dt_overimpl)

  !   ! Close the file
  !   call close_netcdf_file( ncid)

  !   ! Remove routine from call stack
  !   call finalise_routine( routine_name)

  ! end subroutine write_mass_cons_test_results_to_file

end module ct_bedrock_CDF
