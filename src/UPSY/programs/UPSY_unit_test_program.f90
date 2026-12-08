program UPSY_unit_test_program
  !< A program to run all of UPSY's unit tests

#include <petsc/finclude/petscsys.h>

  use basic_program_info, only: program_name
  use precisions, only: dp
  use mpi_basic, only: par
  use crash_mod, only: crash
  use model_configuration, only: C
  use petsc, only: PetscErrorF, PetscFinalize
  use mpi_basic, only: initialise_parallelisation
  use parameters, only: initialise_constants
  use call_stack_and_comp_time_tracking, only: initialise_control_and_resource_tracker
  use basic_model_utilities, only: print_model_start, print_model_end
  use ut_basic, only: create_unit_tests_output_folder, create_unit_tests_output_file, foldername_unit_tests_output
  use mpi_f08, only: MPI_WTIME, MPI_FINALIZE
  use git_commit_hash_and_package_versions, only: print_git_commit_hash_and_package_versions

  use ut_string, only: unit_tests_string_main
  use ut_mpi, only: unit_tests_mpi_distributed_memory_main
  use ut_petsc, only: unit_tests_petsc_main
  use ut_math_utilities, only: unit_tests_math_utilities_main
  use ut_mesh, only: unit_tests_mesh_main
  use ut_netcdf, only: unit_tests_netcdf_main
  use ut_fields, only: unit_tests_fields_main
  use ut_models, only: unit_tests_models_main
  use ut_remapping_cdf_over_cell, only: test_remapping_cdf_over_cell

  implicit none

  integer                        :: ierr
  character(len=1024)            :: foldername_output
  character(len=1024), parameter :: test_name = 'UPSY'
  real(dp)                       :: tstart, tstop, tcomp

  program_name = 'UPSY_unit_tests'

  ! Initialise MPI parallelisation and PETSc
  call initialise_parallelisation

  call print_git_commit_hash_and_package_versions

  ! Initialise constants (pi, NaN, ...)
  call initialise_constants

  ! Start the clock
  tstart = MPI_WTIME()

  ! Print the model start message to the terminal
  call print_model_start

  ! Initialise the control and resource tracker
  call initialise_control_and_resource_tracker

  ! Get the input arguments
  if (iargc() == 1) then
    call getarg( 1, foldername_output)                 ! path/to/UPSY-models/automated_testing/UPSY/unit_tests/results
    if (par%primary) write(0,*) ''
    if (par%primary) write(0,*) '   Writing unit test results to  ' // trim( foldername_output) // '...'
  else
    call crash('needs input argument foldername_output')
  end if

  ! Create the unit test output folder and file
  C%output_dir = trim( foldername_output)
  call create_unit_tests_output_folder( foldername_output)
  call create_unit_tests_output_file

  ! Run all the unit tests
  call unit_tests_string_main                ( test_name)
  call unit_tests_mpi_distributed_memory_main( test_name)
  call unit_tests_petsc_main                 ( test_name)
  call unit_tests_math_utilities_main        ( test_name)
  call unit_tests_mesh_main                  ( test_name)
  call unit_tests_netcdf_main                ( test_name)
  call unit_tests_fields_main                ( test_name)
  call unit_tests_models_main                ( test_name)
  call test_remapping_cdf_over_cell          ( test_name)

  ! Stop the clock
  tstop = MPI_WTIME()
  tcomp = tstop - tstart

  ! Print the UFEMISM end message to the terminal
  call print_model_end( tcomp)

  ! Finalise PETSc and MPI parallelisation
  PetscCall( PetscFinalize( ierr))

end program UPSY_unit_test_program