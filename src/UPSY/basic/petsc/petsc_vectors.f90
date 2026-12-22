submodule(petsc_basic) petsc_vectors
  !< Conversion between Fortran arrays and PETSc parallel vectors
  !<
  !< The Fortran array can be either purely distributed (size n_loc) or hybrid
  !< distributed/shared (size n_nih, i.e. the node's shared array including
  !< halos); the parallel array info (pai) is used to tell which, and to locate the
  !< range owned by this process. Only that range is copied to/from the vector's
  !< local storage (VecGetArray), so no communication is needed beyond PETSc's own
  !< setup of the parallel layout when a vector is created. The halos of a hybrid
  !< array are not updated by vec_petsc2double: do a halo exchange afterwards if
  !< they are needed.

#include <petsc/finclude/petscsys.h>

contains

  subroutine vec_double2petsc( pai, xx, x)
    !< Convert a Fortran double-precision array to a (new) PETSc parallel vector

    ! In- and output variables:
    type(type_par_arr_info), intent(in   ) :: pai
    real(dp), dimension(:),  intent(in   ) :: xx
    type(tVec),              intent(  out) :: x

    ! Local variables:
    character(len=*), parameter     :: routine_name = 'vec_double2petsc'
    integer                         :: ierr
    integer                         :: i1, i2
    real(dp), dimension(:), pointer :: x_loc

    ! Add routine to path
    call init_routine( routine_name)

    call pai%get_owned_range( size( xx,1), i1, i2)

    ! Create parallel vector with the same layout as the Fortran array
    PetscCall( VecCreate( PETSC_COMM_WORLD, x, ierr))
    PetscCall( VecSetSizes( x, pai%n_loc, pai%n, ierr))
    PetscCall( VecSetFromOptions( x, ierr))

    ! Make sure all processes on this node are done writing to the (shared) input
    ! before anyone starts reading it
    call sync_node

    ! Copy data into the vector's local storage
    PetscCall( VecGetArray( x, x_loc, ierr))
    x_loc = xx( i1:i2)
    PetscCall( VecRestoreArray( x, x_loc, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine vec_double2petsc

  subroutine vec_petsc2double( x, pai, xx)
    !< Convert a PETSc parallel vector to a Fortran double-precision array

    ! In- and output variables:
    type(tVec),              intent(in   ) :: x
    type(type_par_arr_info), intent(in   ) :: pai
    real(dp), dimension(:),  intent(  out) :: xx

    ! Local variables:
    character(len=*), parameter     :: routine_name = 'vec_petsc2double'
    integer                         :: ierr
    integer                         :: i1, i2, row1, row2
    real(dp), dimension(:), pointer :: x_loc

    ! Add routine to path
    call init_routine( routine_name)

    call pai%get_owned_range( size( xx,1), i1, i2)

    ! Safety: the vector must be distributed like the Fortran array
    ! (PETSc ranges are 0-based and exclusive at the end)
    PetscCall( VecGetOwnershipRange( x, row1, row2, ierr))
    if (row1 /= pai%i1 - 1 .or. row2 /= pai%i2) then
      call crash('parallel layout of PETSc vector doesnt match that of Fortran array!')
    end if

    ! Make sure all processes on this node are done reading the (shared) output
    ! before anyone starts writing to it
    call sync_node

    ! Copy data from the vector's local storage
    PetscCall( VecGetArrayRead( x, x_loc, ierr))
    xx( i1:i2) = x_loc
    PetscCall( VecRestoreArrayRead( x, x_loc, ierr))

    ! Make sure all processes on this node are done writing to the (shared) output
    ! before anyone reads it
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine vec_petsc2double

end submodule petsc_vectors
