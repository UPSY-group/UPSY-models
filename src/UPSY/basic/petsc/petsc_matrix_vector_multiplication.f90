submodule(petsc_basic) petsc_matrix_vector_multiplication
  !< Multiply a PETSc matrix with Fortran vectors: y = A*x
  !<
  !< The Fortran arrays are wrapped in place as PETSc vectors (VecPlaceArray) that
  !< share the matrix's row/column layout (MatCreateVecs), so no data is copied and
  !< the only communication is that done by MatMult itself.
  !<
  !< Each of xx and yy can be either purely distributed (size n_loc) or hybrid
  !< distributed/shared (size n_nih, i.e. the node's shared array including
  !< halos); the parallel array info (pai_x, pai_y) is used to tell which, and to
  !< locate the range owned by this process. PETSc only reads this process's own
  !< part of x and only writes its own rows of y, so the halos of a hybrid y are
  !< not updated: do a halo exchange afterwards if they are needed.

#include <petsc/finclude/petscsys.h>

contains

  subroutine multiply_PETSc_matrix_with_vector_1D( A, pai_x, xx, pai_y, yy)
    !< Multiply a PETSc matrix with a Fortran vector: y = A*x

    ! In- and output variables:
    type(tMat),                                 intent(in   ) :: A
    type(type_par_arr_info),                    intent(in   ) :: pai_x
    real(dp), dimension(:), contiguous, target, intent(in   ) :: xx
    type(type_par_arr_info),                    intent(in   ) :: pai_y
    real(dp), dimension(:), contiguous, target, intent(  out) :: yy

    ! Local variables:
    character(len=*), parameter :: routine_name = 'multiply_PETSc_matrix_with_vector_1D'
    integer                     :: ierr
    integer                     :: j1, j2, i1, i2
    type(tVec)                  :: x, y

    ! Add routine to path
    call init_routine( routine_name)

    call get_owned_ranges( A, pai_x, size( xx,1), pai_y, size( yy,1), j1, j2, i1, i2)

    ! Make sure all processes on this node are done writing to the (shared) input,
    ! and done reading the (shared) output, before anyone starts
    call sync_node

    ! Create vectors with the same parallel layout as A (x: columns, y: rows)
    PetscCall( MatCreateVecs( A, x, y, ierr))

    call multiply_in_place( A, x, y, xx( j1:j2), yy( i1:i2))

    ! Clean up after yourself
    PetscCall( VecDestroy( x, ierr))
    PetscCall( VecDestroy( y, ierr))

    ! Make sure all processes on this node are done writing to the (shared) output
    ! before anyone reads it
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_PETSc_matrix_with_vector_1D

  subroutine multiply_PETSc_matrix_with_vector_2D( A, pai_x, xx, pai_y, yy)
    !< Multiply a PETSc matrix with each column of a Fortran array: y(:,k) = A*x(:,k)

    ! In- and output variables:
    type(tMat),                                   intent(in   ) :: A
    type(type_par_arr_info),                      intent(in   ) :: pai_x
    real(dp), dimension(:,:), contiguous, target, intent(in   ) :: xx
    type(type_par_arr_info),                      intent(in   ) :: pai_y
    real(dp), dimension(:,:), contiguous, target, intent(  out) :: yy

    ! Local variables:
    character(len=*), parameter :: routine_name = 'multiply_PETSc_matrix_with_vector_2D'
    integer                     :: ierr
    integer                     :: j1, j2, i1, i2, k
    type(tVec)                  :: x, y

    ! Add routine to path
    call init_routine( routine_name)

    ! Safety
    if (size( xx,2) /= size( yy,2)) then
      call crash('vector sizes dont match!')
    end if

    call get_owned_ranges( A, pai_x, size( xx,1), pai_y, size( yy,1), j1, j2, i1, i2)

    ! Make sure all processes on this node are done writing to the (shared) input,
    ! and done reading the (shared) output, before anyone starts
    call sync_node

    ! Create vectors with the same parallel layout as A (x: columns, y: rows)
    ! once, and let them use each column in turn as storage
    PetscCall( MatCreateVecs( A, x, y, ierr))

    do k = 1, size( xx,2)
      call multiply_in_place( A, x, y, xx( j1:j2,k), yy( i1:i2,k))
    end do

    ! Clean up after yourself
    PetscCall( VecDestroy( x, ierr))
    PetscCall( VecDestroy( y, ierr))

    ! Make sure all processes on this node are done writing to the (shared) output
    ! before anyone reads it
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_PETSc_matrix_with_vector_2D

  subroutine multiply_in_place( A, x, y, xx_loc, yy_loc)
    !< y = A*x, with x and y using xx_loc and yy_loc (this process's own part of
    !< the Fortran arrays) as storage. The contiguous attribute guarantees that the
    !< arrays handed to PETSc stay valid until MatMult is done.

    ! In- and output variables:
    type(tMat),                                 intent(in   ) :: A
    type(tVec),                                 intent(inout) :: x, y
    real(dp), dimension(:), contiguous, target, intent(in   ) :: xx_loc
    real(dp), dimension(:), contiguous, target, intent(  out) :: yy_loc

    ! Local variables:
    integer :: ierr

    PetscCall( VecPlaceArray( x, xx_loc, ierr))
    PetscCall( VecPlaceArray( y, yy_loc, ierr))
    PetscCall( MatMult( A, x, y, ierr))
    PetscCall( VecResetArray( x, ierr))
    PetscCall( VecResetArray( y, ierr))

  end subroutine multiply_in_place

  subroutine get_owned_ranges( A, pai_x, nx, pai_y, ny, j1, j2, i1, i2)
    !< Find the ranges xx(j1:j2), yy(i1:i2) owned by this process in arrays of
    !< size nx, ny, and check that the parallel layout of A matches pai_x, pai_y

    ! In- and output variables:
    type(tMat),              intent(in   ) :: A
    type(type_par_arr_info), intent(in   ) :: pai_x
    integer,                 intent(in   ) :: nx
    type(type_par_arr_info), intent(in   ) :: pai_y
    integer,                 intent(in   ) :: ny
    integer,                 intent(  out) :: j1, j2, i1, i2

    ! Local variables:
    integer :: ierr
    integer :: row1, row2, col1, col2

    ! A's rows must be distributed like y, and its columns like x
    ! (PETSc ranges are 0-based and exclusive at the end)
    PetscCall( MatGetOwnershipRange(       A, row1, row2, ierr))
    PetscCall( MatGetOwnershipRangeColumn( A, col1, col2, ierr))
    if (row1 /= pai_y%i1 - 1 .or. row2 /= pai_y%i2 .or. &
        col1 /= pai_x%i1 - 1 .or. col2 /= pai_x%i2) then
      call crash('parallel layout of matrix doesnt match that of the vectors!')
    end if

    call get_owned_range( pai_x, nx, j1, j2)
    call get_owned_range( pai_y, ny, i1, i2)

  end subroutine get_owned_ranges

  subroutine get_owned_range( pai, n, i1, i2)
    !< Find the range d(i1:i2) owned by this process in an array d of size n,
    !< which is either purely distributed (n = n_loc) or hybrid (n = n_nih)

    ! In- and output variables:
    type(type_par_arr_info), intent(in   ) :: pai
    integer,                 intent(in   ) :: n
    integer,                 intent(  out) :: i1, i2

    if (n == pai%n_loc) then
      i1 = 1
    elseif (n == pai%n_nih) then
      i1 = pai%i1 - pai%i1_nih + 1
    else
      call crash('array doesnt meet expected size for either distributed or hybrid distributed/shared memory')
    end if
    i2 = i1 + pai%n_loc - 1

  end subroutine get_owned_range

end submodule petsc_matrix_vector_multiplication
