module ut_mpi_petsc_matrix_solving
  !< Unit tests for solving a PETSc matrix equation with purely distributed and
  !< hybrid distributed/shared memory vectors (run on 7 cores, 3 simulated nodes)

#include <petsc/finclude/petscsys.h>

  use tests_main
  use assertions_basic
  use ut_basic
  use precisions, only: dp
  use mpi_basic, only: par
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use petsc, only: PetscErrorF, tMat, MatDestroy
  use petsc_basic, only: mat_CSR2petsc, solve_matrix_equation_PETSc, solve_matrix_equation_CSR_PETSc
  use parallel_array_info_type, only: type_par_arr_info
  use mpi_distributed_shared_memory, only: allocate_dist_shared, deallocate_dist_shared, &
    dist_to_hybrid, hybrid_to_dist
  use ut_mpi_CSR_matrix_vector_multiplication, only: initialise_simple_matrix_equation_1, &
    initialise_test_pai
  use mpi_f08, only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, MPI_WIN

  implicit none

  private

  public :: test_petsc_matrix_solving_main

  ! The test matrix has a zero on its diagonal (row 6), which the default
  ! (block Jacobi/ILU) preconditioner cannot handle with one row per process;
  ! unpreconditioned GMRES solves this 7x7 system in at most 7 iterations.
  real(dp), parameter :: rtol = 1e-12_dp, abstol = 1e-14_dp, test_tolerance = 1e-8_dp

contains

  subroutine test_petsc_matrix_solving_main( test_name_parent)
    !< Test solve_matrix_equation_PETSc with all combinations of distributed/hybrid
    !< b and x, and solve_matrix_equation_CSR_PETSc

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter              :: routine_name = 'test_petsc_matrix_solving_main'
    character(len=1024), parameter              :: test_name_local = 'petsc_matrix_solving'
    character(len=1024)                         :: test_name
    type(type_CSR_matrix_dp)                    :: AA
    type(tMat)                                  :: A
    type(type_par_arr_info)                     :: pai
    real(dp), dimension(1)                      :: x_correct, b, x
    real(dp), dimension(:), contiguous, pointer :: b_nih => null()
    real(dp), dimension(:), contiguous, pointer :: x_nih => null()
    type(MPI_WIN)                               :: wb_nih, wx_nih
    integer                                     :: n_Axb_its, ierr

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on 7 cores
    call assert( test_eq( par%n, 7), 'should be run on 7 cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! A*x_correct = b
    call initialise_simple_matrix_equation_1( AA, x_correct, b)
    call mat_CSR2petsc( AA, A)
    call initialise_test_pai( pai)

    call allocate_dist_shared( b_nih, wb_nih, [1, pai%n_nih])
    call allocate_dist_shared( x_nih, wx_nih, [1, pai%n_nih])
    call dist_to_hybrid( pai, b, b_nih)

    ! b distributed, x distributed
    x = 0._dp
    call solve_matrix_equation_PETSc( A, pai, b, pai, x, rtol, abstol, n_Axb_its, &
      PETSc_PCtype = 'none')
    call check( test_tol( x, x_correct, test_tolerance), trim( test_name) // '/dist_dist')

    ! b distributed, x hybrid
    x_nih( pai%i1 - pai%i1_nih + 1) = 0._dp
    call solve_matrix_equation_PETSc( A, pai, b, pai, x_nih, rtol, abstol, n_Axb_its, &
      PETSc_PCtype = 'none')
    call hybrid_to_dist( pai, x_nih, x)
    call check( test_tol( x, x_correct, test_tolerance), trim( test_name) // '/dist_hybrid')

    ! b hybrid, x distributed
    x = 0._dp
    call solve_matrix_equation_PETSc( A, pai, b_nih, pai, x, rtol, abstol, n_Axb_its, &
      PETSc_PCtype = 'none')
    call check( test_tol( x, x_correct, test_tolerance), trim( test_name) // '/hybrid_dist')

    ! b hybrid, x hybrid
    x_nih( pai%i1 - pai%i1_nih + 1) = 0._dp
    call solve_matrix_equation_PETSc( A, pai, b_nih, pai, x_nih, rtol, abstol, n_Axb_its, &
      PETSc_PCtype = 'none')
    call hybrid_to_dist( pai, x_nih, x)
    call check( test_tol( x, x_correct, test_tolerance), trim( test_name) // '/hybrid_hybrid')

    ! CSR wrapper (uses the CSR matrix's own parallel array info)
    x = 0._dp
    call solve_matrix_equation_CSR_PETSc( AA, b, x, rtol, abstol, n_Axb_its, &
      PETSc_PCtype = 'none')
    call check( test_tol( x, x_correct, test_tolerance), trim( test_name) // '/CSR')

    ! Clean up after yourself
    call deallocate_dist_shared( b_nih, wb_nih)
    call deallocate_dist_shared( x_nih, wx_nih)
    PetscCall( MatDestroy( A, ierr))

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_petsc_matrix_solving_main

  subroutine check( test_result, test_name)
    !< Report a test as passed only if it passed on all processes

    ! In/output variables:
    logical,          intent(in) :: test_result
    character(len=*), intent(in) :: test_name

    ! Local variables:
    logical :: test_result_all
    integer :: ierr

    test_result_all = test_result
    call MPI_ALLREDUCE( MPI_IN_PLACE, test_result_all, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
    call unit_test( test_result_all, test_name)

  end subroutine check

end module ut_mpi_petsc_matrix_solving
