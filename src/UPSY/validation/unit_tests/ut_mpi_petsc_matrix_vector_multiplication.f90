module ut_mpi_petsc_matrix_vector_multiplication
  !< Unit tests for multiplying a PETSc matrix with purely distributed and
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
  use petsc_basic, only: mat_CSR2petsc, multiply_PETSc_matrix_with_vector_1D, &
    multiply_PETSc_matrix_with_vector_2D
  use parallel_array_info_type, only: type_par_arr_info
  use mpi_distributed_shared_memory, only: allocate_dist_shared, deallocate_dist_shared, &
    dist_to_hybrid, hybrid_to_dist
  use ut_mpi_CSR_matrix_vector_multiplication, only: initialise_simple_matrix_equation_1, &
    initialise_simple_matrix_equation_2, initialise_test_pai
  use mpi_f08, only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, MPI_WIN

  implicit none

  private

  public :: test_petsc_matrix_vector_multiplication_main

contains

  subroutine test_petsc_matrix_vector_multiplication_main( test_name_parent)
    !< Test multiply_PETSc_matrix_with_vector_1D/_2D with hybrid memory

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'test_petsc_matrix_vector_multiplication_main'
    character(len=1024), parameter :: test_name_local = 'petsc_matrix_vector_multiplication'
    character(len=1024)            :: test_name
    type(type_CSR_matrix_dp)       :: AA1, AA2
    real(dp), dimension(1)         :: x1, x2, y_correct1, y_correct2

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on 7 cores
    call assert( test_eq( par%n, 7), 'should be run on 7 cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    call initialise_simple_matrix_equation_1( AA1, x1, y_correct1)
    call initialise_simple_matrix_equation_2( AA2, x2, y_correct2)

    call test_multiply_petsc_matrix_with_vector( test_name, AA1, x1, y_correct1, 1)
    call test_multiply_petsc_matrix_with_vector( test_name, AA2, x2, y_correct2, 2)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_petsc_matrix_vector_multiplication_main

  subroutine test_multiply_petsc_matrix_with_vector( test_name_parent, &
    AA, x, y_correct, test_number)
    !< Test all combinations of distributed/hybrid x and y, in 1-D and 2-D

    ! In/output variables:
    character(len=*),         intent(in) :: test_name_parent
    type(type_CSR_matrix_dp), intent(in) :: AA
    real(dp), dimension(1),   intent(in) :: x, y_correct
    integer,                  intent(in) :: test_number

    ! Local variables:
    character(len=1024), parameter                :: routine_name = 'test_multiply_petsc_matrix_with_vector'
    integer, parameter                            :: nz = 3
    character(len=1024)                           :: test_name
    type(tMat)                                    :: A
    type(type_par_arr_info)                       :: pai
    real(dp), dimension(1)                        :: y
    real(dp), dimension(1,nz)                     :: x2, y2, y2_correct
    real(dp), dimension(:),   contiguous, pointer :: x_nih => null()
    real(dp), dimension(:),   contiguous, pointer :: y_nih => null()
    real(dp), dimension(:,:), contiguous, pointer :: x2_nih => null()
    real(dp), dimension(:,:), contiguous, pointer :: y2_nih => null()
    type(MPI_WIN)                                 :: wx_nih, wy_nih, wx2_nih, wy2_nih
    integer                                       :: k, ierr

    ! Add routine to call stack
    call init_routine( routine_name)

    write( test_name,'(i1)') test_number
    test_name = trim( test_name_parent) // '/' // trim( test_name)

    call mat_CSR2petsc( AA, A)
    call initialise_test_pai( pai)

    ! 1-D vectors, distributed and hybrid
    call allocate_dist_shared( x_nih, wx_nih, [1, pai%n_nih])
    call allocate_dist_shared( y_nih, wy_nih, [1, pai%n_nih])
    call dist_to_hybrid( pai, x, x_nih)

    ! 2-D arrays: column k is k times the 1-D vector
    do k = 1, nz
      x2(        :,k) = real( k,dp) * x
      y2_correct(:,k) = real( k,dp) * y_correct
    end do
    call allocate_dist_shared( x2_nih, wx2_nih, [1, pai%n_nih], [1, nz])
    call allocate_dist_shared( y2_nih, wy2_nih, [1, pai%n_nih], [1, nz])
    call dist_to_hybrid( pai, nz, x2, x2_nih)

    ! == 1-D ==

    y = 0._dp
    call multiply_PETSc_matrix_with_vector_1D( A, pai, x, pai, y)
    call check( test_tol( y, y_correct, 1e-10_dp), trim( test_name) // '_1D_dist_dist')

    call multiply_PETSc_matrix_with_vector_1D( A, pai, x, pai, y_nih)
    call hybrid_to_dist( pai, y_nih, y)
    call check( test_tol( y, y_correct, 1e-10_dp), trim( test_name) // '_1D_dist_hybrid')

    y = 0._dp
    call multiply_PETSc_matrix_with_vector_1D( A, pai, x_nih, pai, y)
    call check( test_tol( y, y_correct, 1e-10_dp), trim( test_name) // '_1D_hybrid_dist')

    y_nih( pai%i1-pai%i1_nih+1) = 0._dp
    call multiply_PETSc_matrix_with_vector_1D( A, pai, x_nih, pai, y_nih)
    call hybrid_to_dist( pai, y_nih, y)
    call check( test_tol( y, y_correct, 1e-10_dp), trim( test_name) // '_1D_hybrid_hybrid')

    ! == 2-D ==

    y2 = 0._dp
    call multiply_PETSc_matrix_with_vector_2D( A, pai, x2, pai, y2)
    call check( test_tol( y2, y2_correct, 1e-10_dp), trim( test_name) // '_2D_dist_dist')

    call multiply_PETSc_matrix_with_vector_2D( A, pai, x2, pai, y2_nih)
    call hybrid_to_dist( pai, nz, y2_nih, y2)
    call check( test_tol( y2, y2_correct, 1e-10_dp), trim( test_name) // '_2D_dist_hybrid')

    y2 = 0._dp
    call multiply_PETSc_matrix_with_vector_2D( A, pai, x2_nih, pai, y2)
    call check( test_tol( y2, y2_correct, 1e-10_dp), trim( test_name) // '_2D_hybrid_dist')

    y2_nih( pai%i1-pai%i1_nih+1,:) = 0._dp
    call multiply_PETSc_matrix_with_vector_2D( A, pai, x2_nih, pai, y2_nih)
    call hybrid_to_dist( pai, nz, y2_nih, y2)
    call check( test_tol( y2, y2_correct, 1e-10_dp), trim( test_name) // '_2D_hybrid_hybrid')

    ! Clean up after yourself
    call deallocate_dist_shared( x_nih , wx_nih )
    call deallocate_dist_shared( y_nih , wy_nih )
    call deallocate_dist_shared( x2_nih, wx2_nih)
    call deallocate_dist_shared( y2_nih, wy2_nih)
    PetscCall( MatDestroy( A, ierr))

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_multiply_petsc_matrix_with_vector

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

end module ut_mpi_petsc_matrix_vector_multiplication
