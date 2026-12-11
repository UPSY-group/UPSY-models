module apply_maps

  use remapping_types, only: type_map

  implicit none

  private

  public :: Atlas

  ! The Atlas: the complete collection of all mapping objects.
  type(type_map), dimension(1000) :: Atlas

contains

end module apply_maps
