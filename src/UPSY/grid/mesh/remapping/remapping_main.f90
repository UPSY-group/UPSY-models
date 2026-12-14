module remapping_main

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mesh_basic, only: type_mesh
  use interpolation, only: remap_cons_2nd_order_1D
  use apply_maps, only: Atlas
  use parameters, only: NaN

  implicit none

  private

  public :: Atlas

contains

end module remapping_main
