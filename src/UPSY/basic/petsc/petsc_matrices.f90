submodule(petsc_basic) petsc_matrices

#include <petsc/finclude/petscsys.h>

contains

  subroutine mat_petsc2CSR( A, AA)
    ! Convert a PETSC parallel matrix to a CSR-format matrix

    ! In/output variables:
    type(tMat),               intent(in   ) :: A
    type(type_CSR_matrix_dp), intent(  out) :: AA

    ! Local variables:
    character(len=*), parameter                 :: routine_name = 'mat_petsc2CSR'
    integer                                     :: ierr
    integer                                     :: m_glob, n_glob, m_loc, n_loc, istart, iend, row_glob, row_loc
    integer                                     :: ncols
    integer,  dimension(:), pointer             :: cols_
    real(dp), dimension(:), pointer             :: vals_
    integer,  dimension(:), allocatable, target :: cols
    real(dp), dimension(:), allocatable, target :: vals
    integer,  dimension(:), allocatable         :: nnz_row_loc
    integer                                     :: nnz_loc
    integer                                     :: k

    ! Add routine to path
    call init_routine( routine_name)

    ! Retrieve global and local matrix size and ownership range
    PetscCall( MatGetSize(           A, m_glob, n_glob, ierr))
    PetscCall( MatGetLocalSize(      A, m_loc , n_loc , ierr))
    PetscCall( MatGetOwnershipRange( A, istart, iend  , ierr))

    ! Find number of non-zeros in each row
    allocate( nnz_row_loc( m_loc ))
    allocate( cols(        n_glob))
    allocate( vals(        n_glob))

    cols_ => cols
    vals_ => vals

    do row_glob = istart+1, iend ! +1 because PETSc indexes from 0
      row_loc = row_glob - istart
      PetscCall( MatGetRow( A, row_glob-1, ncols, cols_, vals_, ierr))
      nnz_row_loc( row_loc) = ncols
      PetscCall( MatRestoreRow( A, row_glob-1, ncols, cols_, vals_, ierr))
    end do

    nnz_loc = sum( nnz_row_loc)

    call AA%allocate( m_glob, n_glob, m_loc, n_loc, nnz_loc)

    ! Copy data from the PETSc matrix to the CSR arrays
    do row_glob = istart+1, iend ! +1 because PETSc indexes from 0
      PetscCall( MatGetRow( A, row_glob-1, ncols, cols_, vals_, ierr))
      if (ncols > 0) then
        do k = 1, ncols
          call AA%add_entry( row_glob, cols_( k)+1, vals_( k))
        end do
      else
        call AA%add_empty_row( row_glob)
      end if
      PetscCall( MatRestoreRow( A, row_glob-1, ncols, cols_, vals_, ierr))
    end do

    call AA%finalise()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine mat_petsc2CSR

  subroutine mat_CSR2petsc( AA, A)
    ! Convert a CSR-format matrix in regular Fortran arrays to a PETSC parallel matrix
    !
    ! NOTE: the PETSc documentation seems to advise against using the MatCreateMPIAIJWithArrays
    !       routine used here. However, for the advised way of using MatSetValues with preallocation
    !       I've not been able to find a way that is fast enough to be useful without having to
    !       preallocate -WAY- too much memory. Especially for the remapping matrices, which
    !       can have hundreds or even thousands of non-zero elements per row, this can make the
    !       model run hella slow, whereas the current solution seems to work perfectly. So there you go.

    ! In/output variables:
    type(type_CSR_matrix_dp), intent(in   ) :: AA
    type(tMat),               intent(  out) :: A

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'mat_CSR2petsc'
    integer                             :: ierr
    integer                             :: i, k1, k2, nnz_proc, ii, k, kk
    integer,  dimension(:), allocatable :: ptr_proc, ind_proc
    real(dp), dimension(:), allocatable :: val_proc

    ! Add routine to path
    call init_routine( routine_name)

    if (.not. AA%is_finalised) call crash('A is not finalised')

    ! Determine number of non-zeros for this process
    nnz_proc = AA%nnz

    ! allocate memory for local CSR-submatrix
    allocate( ptr_proc( 0:AA%m_loc      ))
    allocate( ind_proc( 0:nnz_proc   - 1))
    allocate( val_proc( 0:nnz_proc   - 1))

    ! Copy matrix data
    do i = AA%i1, AA%i2

      ! ptr
      ii = i - AA%i1
      ptr_proc( ii) = AA%ptr( i) - AA%ptr( AA%i1)

      ! index and val
      k1 = AA%ptr( i)
      k2 = AA%ptr( i+1) - 1
      do k = k1, k2
        kk = k - AA%ptr( AA%i1)
        ind_proc( kk) = AA%ind( k) - 1
        val_proc( kk) = AA%val( k)
      end do

    end do
    ! Last row
    ptr_proc( AA%m_loc) = AA%ptr( AA%i2+1) - AA%ptr( AA%i1)

    ! Create PETSc matrix
    PetscCall( MatCreateMPIAIJWithArrays( PETSC_COMM_WORLD, AA%m_loc, AA%n_loc, AA%m, AA%n, ptr_proc, ind_proc, val_proc, A, ierr))

    ! Assemble matrix and vectors, using the 2-step process:
    !   MatAssemblyBegin(), MatAssemblyEnd()
    ! Computations can be done while messages are in transition
    ! by placing code between these two statements.

    PetscCall( MatAssemblyBegin( A, MAT_FINAL_ASSEMBLY, ierr))
    PetscCall( MatAssemblyEnd(   A, MAT_FINAL_ASSEMBLY, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine mat_CSR2petsc

  subroutine combine_diag_scaled( A, vec, scalar, B)
    !< B = scalar * diag( vec) * A   (B freshly created)

    ! In/output variables:
    type(tMat), intent(in   ) :: A
    type(tVec), intent(in   ) :: vec
    real(dp),   intent(in   ) :: scalar
    type(tMat), intent(  out) :: B

    ! Local variables:
    character(len=*), parameter :: routine_name = 'combine_diag_scaled'
    integer                     :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    PetscCall( MatDuplicate( A, MAT_COPY_VALUES, B, ierr))
    PetscCall( MatDiagonalScale( B, vec, PETSC_NULL_VEC, ierr))
    if (scalar /= 1._dp) then
      PetscCall( MatScale( B, scalar, ierr))
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine combine_diag_scaled

  subroutine add_diag_scaled( A, B, vec, scalar)
    !< A = A + scalar * diag( vec) * B

    ! In/output variables:
    type(tMat), intent(inout) :: A
    type(tMat), intent(in   ) :: B
    type(tVec), intent(in   ) :: vec
    real(dp),   intent(in   ) :: scalar

    ! Local variables:
    character(len=*), parameter :: routine_name = 'add_diag_scaled'
    type(tMat)                  :: tmp
    integer                     :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    PetscCall( MatDuplicate( B, MAT_COPY_VALUES, tmp, ierr))
    PetscCall( MatDiagonalScale( tmp, vec, PETSC_NULL_VEC, ierr))
    if (scalar /= 1._dp) then
      PetscCall( MatScale( tmp, scalar, ierr))
    end if
    PetscCall( MatAXPY( A, 1._dp, tmp, DIFFERENT_NONZERO_PATTERN, ierr))
    PetscCall( MatDestroy( tmp, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine add_diag_scaled

  subroutine add_to_diagonal( A, scalar, vec)
    !< A = A + scalar * diag( vec)

    ! In/output variables:
    type(tMat),             intent(inout) :: A
    real(dp),               intent(in   ) :: scalar
    real(dp), dimension(:), intent(in   ) :: vec

    ! Local variables:
    character(len=*), parameter     :: routine_name = 'add_to_diagonal'
    type(tVec)                      :: x_dummy, dvec
    real(dp), dimension(:), pointer :: dvec_loc
    integer                         :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Create a vector with the same parallel layout as the rows of A
    PetscCall( MatCreateVecs( A, x_dummy, dvec, ierr))
    PetscCall( VecGetArray( dvec, dvec_loc, ierr))
    if (size( dvec_loc,1) /= size( vec,1)) then
      call crash('matrix and vector sub-sizes dont match')
    end if
    dvec_loc = scalar * vec
    PetscCall( VecRestoreArray( dvec, dvec_loc, ierr))

    PetscCall( MatDiagonalSet( A, dvec, ADD_VALUES, ierr))

    PetscCall( VecDestroy( x_dummy, ierr))
    PetscCall( VecDestroy( dvec, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine add_to_diagonal

end submodule petsc_matrices
