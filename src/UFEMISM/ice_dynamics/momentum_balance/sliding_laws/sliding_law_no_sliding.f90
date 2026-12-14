module sliding_law_no_sliding

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use sliding_laws_basic, only: atype_sliding_law
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use parameters, only: NaN

  implicit none

  private

  public :: type_sliding_law_no_sliding

  type, extends(atype_sliding_law) :: type_sliding_law_no_sliding

    contains

      procedure, public :: get_sliding_law_name
      procedure, public :: calc_basal_friction_coefficient_vel_on_a => calc_basal_friction_coefficient

  end type type_sliding_law_no_sliding

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, &
    u_base_a, v_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)

    ! In/output variables:
    class(type_sliding_law_no_sliding),               intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: u_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: v_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_basal_friction_coefficient_no_sliding'

    ! Add routine to path
    call init_routine( routine_name)

    ! No sliding allowed (implemented directly in the linear equations
    ! of the momentum balance; choice of basal_friction_coefficient is trivial)
    till_yield_stress         ( self%mesh%vi1:self%mesh%vi2) = NaN
    basal_friction_coefficient( self%mesh%vi1:self%mesh%vi2) = NaN

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  function get_sliding_law_name( self) result( sliding_law_name)
    class(type_sliding_law_no_sliding), intent(in) :: self
    character(len=:), allocatable                  :: sliding_law_name
    sliding_law_name = 'no_sliding'
  end function get_sliding_law_name

end module sliding_law_no_sliding