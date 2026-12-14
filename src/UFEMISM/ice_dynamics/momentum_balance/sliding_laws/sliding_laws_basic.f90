module sliding_laws_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: crash
  use models_basic, only: atype_model
  use mesh_basic, only: type_mesh
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model

  implicit none

  private

  public :: atype_sliding_law

  type, abstract, extends(atype_model) :: atype_sliding_law

    contains

      procedure(calc_basal_friction_coefficient_ifc), deferred :: calc_basal_friction_coefficient

  end type atype_sliding_law

  ! Abstract interfaces for deferred procedures
  ! ===========================================

  abstract interface

    subroutine calc_basal_friction_coefficient_ifc( self, mesh, geom, bed_roughness, &
      u_base_b, v_base_b, effective_pressure, till_yield_stress, basal_friction_coefficient)
      import atype_sliding_law, type_mesh, atype_ice_geometry_model_data, type_bed_roughness_model, dp
      class(atype_sliding_law),               intent(inout) :: self
      type(type_mesh),                        intent(in   ) :: mesh
      class(atype_ice_geometry_model_data),   intent(in   ) :: geom
      type(type_bed_roughness_model),         intent(in   ) :: bed_roughness
      real(dp), dimension(mesh%ti1:mesh%ti2), intent(in   ) :: u_base_b
      real(dp), dimension(mesh%ti1:mesh%ti2), intent(in   ) :: v_base_b
      real(dp), dimension(mesh%vi1:mesh%vi2), intent(in   ) :: effective_pressure
      real(dp), dimension(mesh%vi1:mesh%vi2), intent(  out) :: till_yield_stress
      real(dp), dimension(mesh%vi1:mesh%vi2), intent(  out) :: basal_friction_coefficient
    end subroutine calc_basal_friction_coefficient_ifc

  end interface

contains

end module sliding_laws_basic