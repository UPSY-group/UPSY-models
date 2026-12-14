module sliding_laws_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: crash
  use models_basic, only: atype_model
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model

  implicit none

  private

  public :: atype_sliding_law

  type, abstract, extends(atype_model) :: atype_sliding_law

    contains

      procedure(calc_basal_friction_coefficient_ifc), deferred, public :: calc_basal_friction_coefficient

      procedure, public                             :: get_model_name
      procedure(get_sliding_law_name_ifc), deferred :: get_sliding_law_name

  end type atype_sliding_law

  ! Abstract interfaces for deferred procedures
  ! ===========================================

  abstract interface

    subroutine calc_basal_friction_coefficient_ifc( self, geom, bed_roughness, &
      u_base_a, v_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)
      import atype_sliding_law, atype_ice_geometry_model_data, type_bed_roughness_model, dp
      class(atype_sliding_law),                         intent(in   ) :: self
      class(atype_ice_geometry_model_data),             intent(in   ) :: geom
      type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: u_base_a
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: v_base_a
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient
    end subroutine calc_basal_friction_coefficient_ifc

    function get_sliding_law_name_ifc( self) result( sliding_law_name)
      import atype_sliding_law
      class(atype_sliding_law), intent(in) :: self
      character(len=:), allocatable :: sliding_law_name
    end function get_sliding_law_name_ifc

  end interface

contains

  function get_model_name( self) result( model_name)
    class(atype_sliding_law), intent(in) :: self
    character(len=:), allocatable :: model_name
    model_name = 'sliding_law_' // self%get_sliding_law_name()
  end function get_model_name

end module sliding_laws_basic