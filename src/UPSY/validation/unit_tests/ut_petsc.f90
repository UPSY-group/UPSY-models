module ut_petsc

  ! Unit tests for different PETSc routines
  !
  ! Convention: xx = Fortran, x = PETSc

#include <petsc/finclude/petscsys.h>

  use petsc, only: PetscErrorF, tMat, MatDestroy, tVec, VecDestroy, VecGetSize, VecGetOwnershipRange, &
    VecGetValues, MatAssembled
  use precisions, only: dp
  use iso_c_binding, only: c_bool
  use mpi_basic, only: par
  use mpi_f08, only: MPI_ALLREDUCE, MPI_INTEGER, MPI_MIN, MPI_MAX
  use parallel_array_info_type, only: type_par_arr_info
  use call_stack_and_comp_time_tracking, only: warning, crash, happy, init_routine, finalise_routine
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use CSR_matrix_vector_multiplication, only: multiply_CSR_matrix_with_vector_1D
  use petsc_basic, only: mat_CSR2petsc, mat_petsc2CSR, multiply_petsc_matrix_with_vector_1D, &
    vec_double2petsc, vec_petsc2double
  use tests_main
  use assertions_basic
  use ut_basic

  implicit none

  private

  public :: unit_tests_petsc_main

contains

  subroutine unit_tests_petsc_main( test_name_parent)
    ! Run all unit tests for the PETSc subroutines

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'unit_tests_petsc_main'
    character(len=1024), parameter :: test_name_local = 'petsc'
    character(len=1024)            :: test_name

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on two cores
    call assert( test_eq( par%n, 2), 'should be run on two cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! Run all unit tests for the PETSc subroutines
    call test_vec_double_petsc_conversion( test_name)
    call test_multiply_PETSc_matrix_with_vector_1D( test_name)
    call test_matrix_PETSc_CSR_conversion( test_name)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine unit_tests_petsc_main

  subroutine test_vec_double_petsc_conversion( test_name_parent)
    !< Test vec_double2petsc and vec_petsc2double

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter      :: routine_name = 'test_vec_double_petsc_conversion'
    character(len=1024), parameter      :: test_name_local = 'vec_double_petsc_conversion'
    character(len=1024)                 :: test_name
    real(dp), dimension(:), allocatable :: xx, xx2, xx_get
    integer,  dimension(:), allocatable :: ii
    type(tVec)                          :: x
    type(type_par_arr_info)             :: pai
    integer                             :: n_glob, i1, i2, i, ierr

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on two cores
    call assert( test_eq( par%n, 2), 'should be run on two cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! Global vector [1, 2, 3, 4, 5, 6]; process 0 owns 1-2, process 1 owns 3-6
    if (par%i == 0) then
      xx = [1._dp, 2._dp]
    else
      xx = [3._dp, 4._dp, 5._dp, 6._dp]
    end if

    if (par%i == 0) then
      call initialise_distributed_pai( 6, 1, 2, pai)
    else
      call initialise_distributed_pai( 6, 3, 6, pai)
    end if

    call vec_double2petsc( pai, xx, x)

    ! Global size and ownership range (0-based, exclusive at the end)
    PetscCall( VecGetSize( x, n_glob, ierr))
    PetscCall( VecGetOwnershipRange( x, i1, i2, ierr))
    call unit_test( test_eq( n_glob, 6), trim( test_name) // '/global_size')
    if (par%i == 0) then
      call unit_test( test_eq( i1, 0) .and. test_eq( i2, 2), trim( test_name) // '/ownership_range')
    else
      call unit_test( test_eq( i1, 2) .and. test_eq( i2, 6), trim( test_name) // '/ownership_range')
    end if

    ! Values, retrieved by global index
    ii = [(i, i = i1, i2-1)]
    allocate( xx_get( size( xx)))
    PetscCall( VecGetValues( x, size( ii), ii, xx_get, ierr))
    call unit_test( test_eq( xx_get, real( ii+1, dp)), trim( test_name) // '/values')

    ! Round trip
    allocate( xx2( size( xx)), source = 0._dp)
    call vec_petsc2double( x, pai, xx2)
    call unit_test( test_eq( xx2, xx), trim( test_name) // '/round_trip')

    ! Clean up after yourself
    PetscCall( VecDestroy( x, ierr))

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_vec_double_petsc_conversion

  subroutine test_multiply_PETSc_matrix_with_vector_1D( test_name_parent)
    ! Test mmultiply_PETSc_matrix_with_vector_1D

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter          :: routine_name = 'test_multiply_PETSc_matrix_with_vector_1D'
    character(len=1024), parameter          :: test_name_local = 'multiply_PETSc_matrix_with_vector_1D'
    character(len=1024)                     :: test_name
    type(type_CSR_matrix_dp)                :: AA
    type(tMat)                              :: A
    real(dp), dimension(:    ), allocatable :: xx, yy, yy_correct
    type(type_par_arr_info)                 :: pai
    integer                                 :: ierr

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on two cores
    call assert( test_eq( par%n, 2), 'should be run on two cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! == multiply_CSR_matrix_with_vector_1D

    ! Perform the following matrix-vector multiplication:
    !
    ! [  1,   ,   ,   ,   ,   ] [ 1] = [  1]
    ! [  2,  3,   ,   ,   ,   ] [ 2] = [  8]
    ! [   ,  4,   ,  5,   ,   ] [ 3] = [ 28]
    ! [   ,   ,   ,  6,  7,   ] [ 4] = [ 59]
    ! [   ,   ,   ,   ,  8,   ] [ 5] = [ 40]
    ! [   ,   ,   ,   ,  9, 10] [ 6] = [105]

    ! Let process 0 own rows 1-2, and let process 1 own rows 3-6
    if (par%i == 0) then

      ! A
      AA%m       = 6
      AA%m_loc   = 2
      AA%i1      = 1
      AA%i2      = 2
      AA%n       = 6
      AA%n_loc   = 2
      AA%j1      = 1
      AA%j2      = 2
      AA%nnz     = 3
      AA%nnz_max = AA%nnz
      allocate( AA%ptr( AA%m+1))
      allocate( AA%ind( AA%nnz_max))
      allocate( AA%val( AA%nnz_max))

      AA%ptr = [1, 2, 4, 4, 4, 4, 4]
      AA%ind = [1, 1, 2]
      AA%val = [1._dp, 2._dp, 3._dp]

      ! x,y
      allocate( xx( 2), source = 0._dp)
      allocate( yy( 2), source = 0._dp)
      allocate( yy_correct( 2), source = 0._dp)

      xx = [1._dp, 2._dp]
      yy_correct = [1._dp, 8._dp]

    elseif (par%i == 1) then

      ! A
      AA%m       = 6
      AA%m_loc   = 4
      AA%i1      = 3
      AA%i2      = 6
      AA%n       = 6
      AA%n_loc   = 4
      AA%j1      = 3
      AA%j2      = 6
      AA%nnz     = 7
      AA%nnz_max = AA%nnz
      allocate( AA%ptr( AA%m+1))
      allocate( AA%ind( AA%nnz_max))
      allocate( AA%val( AA%nnz_max))

      AA%ptr = [1, 1, 1, 3, 5, 6, 8]
      AA%ind = [2, 4, 4, 5, 5, 5, 6]
      AA%val = [4._dp, 5._dp, 6._dp, 7._dp, 8._dp, 9._dp, 10._dp]

      ! x,y
      allocate( xx( 4), source = 0._dp)
      allocate( yy( 4), source = 0._dp)
      allocate( yy_correct( 4), source = 0._dp)

      xx = [3._dp, 4._dp, 5._dp, 6._dp]
      yy_correct = [28._dp, 59._dp, 40._dp, 105._dp]

    end if

    call AA%finalise

    ! Turn AA into a PETSc matrix
    call mat_CSR2petsc( AA, A)

    ! Perform the multiplication
    call initialise_distributed_pai( AA%m, AA%i1, AA%i2, pai)
    call multiply_PETSc_matrix_with_vector_1D( A, pai, xx, pai, yy)

    ! Check results
    call unit_test( test_eq( yy, yy_correct), test_name)

    ! Clean up after yourself
    call  AA%deallocate
    PetscCall( MatDestroy( A, ierr))
    deallocate( xx)
    deallocate( yy)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_multiply_PETSc_matrix_with_vector_1D

  subroutine initialise_distributed_pai( n, i1, i2, pai)
    !< Parallel array info for a purely distributed vector (no halos), of which
    !< this process owns elements i1:i2

    ! In/output variables:
    integer,                 intent(in   ) :: n, i1, i2
    type(type_par_arr_info), intent(  out) :: pai

    ! Local variables:
    integer :: ierr

    pai%n     = n
    pai%i1    = i1
    pai%i2    = i2
    pai%n_loc = i2 + 1 - i1

    call MPI_ALLREDUCE( pai%i1, pai%i1_node, 1, MPI_INTEGER, MPI_MIN, par%mpi_comm_node, ierr)
    call MPI_ALLREDUCE( pai%i2, pai%i2_node, 1, MPI_INTEGER, MPI_MAX, par%mpi_comm_node, ierr)
    pai%n_node = pai%i2_node + 1 - pai%i1_node

    pai%i1_nih = pai%i1_node
    pai%i2_nih = pai%i2_node
    pai%n_nih  = pai%n_node

    pai%i1_hle = 0
    pai%i2_hle = -1
    pai%n_hle  = 0
    pai%i1_hli = 0
    pai%i2_hli = -1
    pai%n_hli  = 0
    pai%i1_hre = 0
    pai%i2_hre = -1
    pai%n_hre  = 0
    pai%i1_hri = 0
    pai%i2_hri = -1
    pai%n_hri  = 0

  end subroutine initialise_distributed_pai

  subroutine test_matrix_PETSc_CSR_conversion( test_name_parent)
    ! Test matrix conversion between PETSc and CSR formats

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter  :: routine_name = 'test_matrix_PETSc_CSR_conversion'
    character(len=1024), parameter  :: test_name_local = 'matrix_PETSc_CSR_conversion'
    character(len=1024)             :: test_name
    type(type_CSR_matrix_dp)        :: AA, AA2
    type(tMat)                      :: A
    PetscBool                       :: is_assembled
    logical                         :: found_errors
    integer                         :: ierr

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on two cores
    call assert( test_eq( par%n, 2), 'should be run on two cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    found_errors = .false.

    ! == Initialise CSR matrix

    ! Set up the following matrix
    !
    ! [  1,   ,   ,   ,   ,   ]
    ! [  2,  3,   ,   ,   ,   ]
    ! [   ,  4,   ,  5,   ,   ]
    ! [   ,   ,   ,  6,  7,   ]
    ! [   ,   ,   ,   ,  8,   ]
    ! [   ,   ,   ,   ,  9, 10]

    ! Let process 0 own rows 1-2, and let process 1 own rows 3-6
    if     (par%i == 0) then

      ! A
      AA%m       = 6
      AA%m_loc   = 2
      AA%i1      = 1
      AA%i2      = 2
      AA%n       = 6
      AA%n_loc   = 2
      AA%j1      = 1
      AA%j2      = 2
      AA%nnz     = 3
      AA%nnz_max = AA%nnz
      allocate( AA%ptr( AA%i1: AA%i2+1), source = 1)
      allocate( AA%ind( AA%nnz_max))
      allocate( AA%val( AA%nnz_max))

      AA%ptr = [1, 2, 4]
      AA%ind = [1, 1, 2]
      AA%val = [1._dp, 2._dp, 3._dp]

    elseif (par%i == 1) then

      ! A
      AA%m       = 6
      AA%m_loc   = 4
      AA%i1      = 3
      AA%i2      = 6
      AA%n       = 6
      AA%n_loc   = 4
      AA%j1      = 3
      AA%j2      = 6
      AA%nnz     = 7
      AA%nnz_max = AA%nnz
      allocate( AA%ptr( AA%i1: AA%i2+1), source = 1)
      allocate( AA%ind( AA%nnz_max))
      allocate( AA%val( AA%nnz_max))

      AA%ptr = [1, 3, 5, 6, 8]
      AA%ind = [2, 4, 4, 5, 5, 5, 6]
      AA%val = [4._dp, 5._dp, 6._dp, 7._dp, 8._dp, 9._dp, 10._dp]

    end if

    call AA%finalise

    ! == Convert to PETSc format and back to CSR

    call mat_CSR2petsc( AA, A )
    call mat_petsc2CSR( A , AA2)

    ! Check results
    call unit_test( test_tol ( AA, AA2, 1e-12_dp), test_name)

    ! The PETSc matrix must be ready to use (i.e. assembled)
    PetscCall( MatAssembled( A, is_assembled, ierr))
    call unit_test( logical( is_assembled), trim( test_name) // '/assembled')

    ! Clean up after yourself
    PetscCall( MatDestroy( A, ierr))

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_matrix_PETSc_CSR_conversion

end module ut_petsc
