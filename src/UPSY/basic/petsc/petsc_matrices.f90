submodule(petsc_basic) petsc_matrices

#include <petsc/finclude/petscsys.h>

contains

  subroutine mat_petsc2CSR( A, AA)
    !< Convert a PETSc parallel matrix to a CSR-format matrix

    ! In/output variables:
    type(tMat),               intent(in   ) :: A
    type(type_CSR_matrix_dp), intent(  out) :: AA

    ! Local variables:
    character(len=*), parameter     :: routine_name = 'mat_petsc2CSR'
    integer                         :: ierr
    integer                         :: m_glob, n_glob, m_loc, n_loc, row1, row2, row, ncols, k
    type(sMatInfo)                  :: info
    integer,  dimension(:), pointer :: cols
    real(dp), dimension(:), pointer :: vals

    ! Add routine to path
    call init_routine( routine_name)

    ! Retrieve global and local matrix size and ownership range
    ! (PETSc ranges are 0-based and exclusive at the end)
    PetscCall( MatGetSize(           A, m_glob, n_glob, ierr))
    PetscCall( MatGetLocalSize(      A, m_loc , n_loc , ierr))
    PetscCall( MatGetOwnershipRange( A, row1  , row2  , ierr))

    ! Allocate the CSR matrix for the number of non-zeros stored on this process
    ! (+10 so that add_entry doesn't extend it just before the end; finalise crops it)
    PetscCall( MatGetInfo( A, MAT_LOCAL, info, ierr))
    call AA%allocate( m_glob, n_glob, m_loc, n_loc, nint( info%nz_used) + 10)

    ! Copy the rows owned by this process (MatGetRow gives 0-based global column indices)
    do row = row1, row2-1
      PetscCall( MatGetRow( A, row, ncols, cols, vals, ierr))
      if (ncols > 0) then
        do k = 1, ncols
          call AA%add_entry( row+1, cols( k)+1, vals( k))
        end do
      else
        call AA%add_empty_row( row+1)
      end if
      PetscCall( MatRestoreRow( A, row, ncols, cols, vals, ierr))
    end do

    call AA%finalise()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine mat_petsc2CSR

  subroutine mat_CSR2petsc( AA, A)
    !< Convert a CSR-format matrix to a PETSc parallel matrix
    !<
    !< NOTE: the PETSc documentation seems to advise against using the MatCreateMPIAIJWithArrays
    !<       routine used here. However, for the advised way of using MatSetValues with preallocation
    !<       I've not been able to find a way that is fast enough to be useful without having to
    !<       preallocate -WAY- too much memory. Especially for the remapping matrices, which
    !<       can have hundreds or even thousands of non-zero elements per row, this can make the
    !<       model run hella slow, whereas the current solution seems to work perfectly. So there you go.

    ! In/output variables:
    type(type_CSR_matrix_dp), intent(in   ) :: AA
    type(tMat),               intent(  out) :: A

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'mat_CSR2petsc'
    integer                             :: ierr
    integer                             :: k1, k2
    integer,  dimension(:), allocatable :: ptr_loc, ind_loc

    ! Add routine to path
    call init_routine( routine_name)

    if (.not. AA%is_finalised) call crash('A is not finalised')

    ! The non-zeros of the rows owned by this process
    k1 = AA%ptr( AA%i1)
    k2 = AA%ptr( AA%i2+1) - 1

    ! PETSc needs 0-based row pointers (relative to this process's first row)
    ! and 0-based global column indices; the values can be passed as they are
    ptr_loc = AA%ptr( AA%i1:AA%i2+1) - k1
    ind_loc = AA%ind( k1:k2) - 1

    ! Create the PETSc matrix. MatCreateMPIAIJWithArrays copies the data, and
    ! assembles the matrix, so it's ready to use.
    PetscCall( MatCreateMPIAIJWithArrays( PETSC_COMM_WORLD, AA%m_loc, AA%n_loc, AA%m, AA%n, ptr_loc, ind_loc, AA%val( k1:k2), A, ierr))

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
