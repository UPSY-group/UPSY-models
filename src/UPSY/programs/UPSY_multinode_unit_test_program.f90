program UPSY_multinode_unit_test_program
  !< A program to run all of UPSY's multi-node unit tests

#include <petsc/finclude/petscsys.h>

  use basic_program_info, only: program_name
  use precisions, only: dp
  use mpi_basic, only: par
  use crash_mod, only: crash
  use model_configuration, only: C
  use petsc, only: PetscErrorF, PetscFinalize
  use mpi_basic, only: initialise_parallelisation_multinode_tests
  use parameters, only: initialise_constants
  use call_stack_and_comp_time_tracking, only: initialise_control_and_resource_tracker, crash
  use basic_model_utilities, only: print_model_start, print_model_end
  use ut_basic, only: create_unit_tests_output_folder, create_unit_tests_output_file, foldername_unit_tests_output
  use mpi_f08, only: MPI_WTIME, MPI_FINALIZE
  use git_commit_hash_and_package_versions, only: print_git_commit_hash_and_package_versions

  use ut_mpi_dist_shared_memory, only: unit_tests_mpi_hybrid_distributed_shared_memory_main
  use ut_halo_exchange, only: test_halo_exchange_main
  use ut_halo_exchange_mesh, only: test_mesh_halo_exchange_main
  use ut_mpi_CSR_matrix_algebra, only: test_CSR_matrix_algebra_main
  use ut_netcdf_CSR_matrix, only: test_netcdf_CSR_matrix
  use ut_mpi_petsc_matrix_vector_multiplication, only: test_petsc_matrix_vector_multiplication_main
  use ut_mpi_petsc_vectors, only: test_petsc_vectors_main
  use ut_mpi_petsc_matrix_solving, only: test_petsc_matrix_solving_main

  implicit none

  integer                        :: ierr
  character(len=1024)            :: foldername_output
  character(len=1024), parameter :: test_name = 'UPSY'
  real(dp)                       :: tstart, tstop, tcomp

  program_name = 'UPSY_multinode_unit_tests'

  ! Initialise MPI parallelisation and PETSc
  call initialise_parallelisation_multinode_tests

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
    call getarg( 1, foldername_output)                 ! path/to/UPSY-models/automated_testing/UPSY/unit_tests_multinode/results
    if (par%primary) write(0,*) ''
    if (par%primary) write(0,*) '   Writing unit test results to  ' // trim( foldername_output) // '...'
  else
    call crash('needs input argument foldername_output')
  end if

  ! Create the unit test output folder and file
  C%output_dir = trim( foldername_output)
  call create_unit_tests_output_folder( foldername_output)
  call create_unit_tests_output_file

  ! Run all the multi-node unit tests
  call unit_tests_mpi_hybrid_distributed_shared_memory_main( test_name)
  call test_halo_exchange_main( test_name)
  call test_mesh_halo_exchange_main( test_name)
  call test_CSR_matrix_algebra_main( test_name)
  call test_netcdf_CSR_matrix( test_name)
  call test_petsc_vectors_main( test_name)
  call test_petsc_matrix_vector_multiplication_main( test_name)
  call test_petsc_matrix_solving_main( test_name)

  ! Stop the clock
  tstop = MPI_WTIME()
  tcomp = tstop - tstart

  ! Print the UFEMISM end message to the terminal
  call print_model_end( tcomp)

  ! Finalise PETSc and MPI parallelisation
  PetscCall( PetscFinalize( ierr))

end program UPSY_multinode_unit_test_program