module remapping_types

  ! Derived types used for remapping

#include <petsc/finclude/petscsys.h>

  use petsc, only: PetscErrorF, tMat, MatDestroy
  use precisions, only: dp

  implicit none

  type type_map
    ! A mapping object

    logical             :: is_in_use = .false.  ! Flag that indicates whether this map is in use
    character(len=1024) :: name_src  = ''       ! Name of the source grid
    character(len=1024) :: name_dst  = ''       ! Name of the destination grid
    character(len=1024) :: method    = ''       ! Remapping method (nearest-neighbour, bilinear, 2-nd order conservative, etc.)
    type(tMat)          :: M                    ! The actual operator matrix

  contains

    final :: finalise

  end type type_map

contains

  subroutine finalise( self)
    type(type_map) :: self
    integer :: ierr
    PetscCall( MatDestroy( self%M, ierr))
  end subroutine finalise

end module remapping_types
