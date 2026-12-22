module ut_mpi_petsc_vectors
  !< Unit tests for converting purely distributed and hybrid distributed/shared
  !< memory Fortran arrays to/from PETSc vectors (run on 7 cores, 3 simulated nodes)

#include <petsc/finclude/petscsys.h>

  use tests_main
  use assertions_basic
  use ut_basic
  use precisions, only: dp
  use mpi_basic, only: par
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use petsc, only: PetscErrorF, tVec, VecDestroy, VecGetSize, VecGetOwnershipRange, VecGetValues
  use petsc_basic, only: vec_double2petsc, vec_petsc2double
  use parallel_array_info_type, only: type_par_arr_info
  use mpi_distributed_shared_memory, only: allocate_dist_shared, deallocate_dist_shared, &
    dist_to_hybrid, hybrid_to_dist
  use ut_mpi_CSR_matrix_vector_multiplication, only: initialise_test_pai
  use mpi_f08, only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, MPI_WIN

  implicit none

  private

  public :: test_petsc_vectors_main

contains

  subroutine test_petsc_vectors_main( test_name_parent)
    !< Test vec_double2petsc and vec_petsc2double with distributed and hybrid arrays

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter              :: routine_name = 'test_petsc_vectors_main'
    character(len=1024), parameter              :: test_name_local = 'petsc_vectors'
    character(len=1024)                         :: test_name
    type(type_par_arr_info)                     :: pai
    real(dp), dimension(1)                      :: xx, xx2
    real(dp), dimension(:), contiguous, pointer :: xx_nih => null()
    real(dp), dimension(:), contiguous, pointer :: xx2_nih => null()
    type(MPI_WIN)                               :: wxx_nih, wxx2_nih
    type(tVec)                                  :: x
    integer                                     :: n_glob, i1, i2, ierr
    real(dp), dimension(1)                      :: x_get

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on 7 cores
    call assert( test_eq( par%n, 7), 'should be run on 7 cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! Vector of length 7, one element per process: element i has value 10*i
    call initialise_test_pai( pai)
    xx = 10._dp * real( pai%i1, dp)

    call allocate_dist_shared( xx_nih , wxx_nih , [1, pai%n_nih])
    call allocate_dist_shared( xx2_nih, wxx2_nih, [1, pai%n_nih])
    call dist_to_hybrid( pai, xx, xx_nih)

    ! == Distributed -> PETSc ==

    call vec_double2petsc( pai, xx, x)
    call check_vector( x, pai, xx, trim( test_name) // '/dist2petsc')

    ! PETSc -> distributed
    xx2 = 0._dp
    call vec_petsc2double( x, pai, xx2)
    call check( test_eq( xx2, xx), trim( test_name) // '/petsc2dist')

    ! PETSc -> hybrid
    xx2_nih( pai%i1 - pai%i1_nih + 1) = 0._dp
    call vec_petsc2double( x, pai, xx2_nih)
    call hybrid_to_dist( pai, xx2_nih, xx2)
    call check( test_eq( xx2, xx), trim( test_name) // '/petsc2hybrid')

    PetscCall( VecDestroy( x, ierr))

    ! == Hybrid -> PETSc ==

    call vec_double2petsc( pai, xx_nih, x)
    call check_vector( x, pai, xx, trim( test_name) // '/hybrid2petsc')
    PetscCall( VecDestroy( x, ierr))

    ! Clean up after yourself
    call deallocate_dist_shared( xx_nih , wxx_nih )
    call deallocate_dist_shared( xx2_nih, wxx2_nih)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  contains

    subroutine check_vector( x, pai, xx_correct, test_name)
      !< Check the global size, ownership range, and values (by global index) of x
      type(tVec),              intent(in) :: x
      type(type_par_arr_info), intent(in) :: pai
      real(dp), dimension(1),  intent(in) :: xx_correct
      character(len=*),        intent(in) :: test_name

      PetscCall( VecGetSize( x, n_glob, ierr))
      PetscCall( VecGetOwnershipRange( x, i1, i2, ierr))
      PetscCall( VecGetValues( x, 1, [pai%i1-1], x_get, ierr))
      call check( test_eq( n_glob, pai%n) .and. test_eq( i1, pai%i1-1) .and. &
        test_eq( i2, pai%i2) .and. test_eq( x_get, xx_correct), test_name)

    end subroutine check_vector

  end subroutine test_petsc_vectors_main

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

end module ut_mpi_petsc_vectors
