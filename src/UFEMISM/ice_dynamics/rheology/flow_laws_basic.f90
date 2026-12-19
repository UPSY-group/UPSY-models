module flow_laws_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine, crash
  use models_basic, only: atype_model
  use mesh_basic, only: type_mesh
  use ice_model_data, only: atype_ice_model_data
  use ice_geometry_model_data, only: atype_ice_geometry_model_data

  implicit none

  private

  public :: atype_flow_law

  type, abstract, extends( atype_model) :: atype_flow_law

    contains

      procedure(calc_flow_law_prefactors_ifc), deferred, public :: calc_flow_law_prefactors
      procedure(calc_effective_viscosity_ifc), deferred, public :: calc_effective_viscosity

  end type atype_flow_law

  ! Abstract interfaces for deferred procedures
  ! ===========================================

  abstract interface

    subroutine calc_flow_law_prefactors_ifc( self, mesh, ice, geom)
      import atype_flow_law, type_mesh, atype_ice_model_data, atype_ice_geometry_model_data
      class(atype_flow_law),                intent(inout) :: self
      type(type_mesh),                      intent(in   ) :: mesh
      class(atype_ice_model_data),          intent(in   ) :: ice
      class(atype_ice_geometry_model_data), intent(in   ) :: geom
    end subroutine calc_flow_law_prefactors_ifc

    pure elemental function calc_effective_viscosity_ifc( self, &
      A_flow, epsilon_sq, epsilon_sq_0) result( eta)
      import atype_flow_law, dp
      class(atype_flow_law), intent(in   ) :: self
      real(dp),              intent(in   ) :: A_flow
      real(dp),              intent(in   ) :: epsilon_sq
      real(dp),              intent(in   ) :: epsilon_sq_0
      real(dp)                             :: eta
    end function calc_effective_viscosity_ifc

  end interface

end module flow_laws_basic
