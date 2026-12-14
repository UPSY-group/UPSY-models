module sliding_law_Zoet_Iverson

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use sliding_laws_basic, only: atype_sliding_law
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use model_configuration, only: C
  use parameters, only: NaN

  implicit none

  private

  public :: type_sliding_law_Zoet_Iverson

  type, extends(atype_sliding_law) :: type_sliding_law_Zoet_Iverson

    contains

      procedure, public :: get_sliding_law_name
      procedure, public :: calc_basal_friction_coefficient_vel_on_a => calc_basal_friction_coefficient

  end type type_sliding_law_Zoet_Iverson

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, &
    u_base_a, v_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)
    ! Zoet-Iverson sliding law (Zoet & Iverson, 2020)

    ! In/output variables:
    class(type_sliding_law_Zoet_Iverson),               intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: u_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: v_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_basal_friction_coefficient_Zoet_Iverson'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: bed_roughness_applied
    integer                                          :: vi
    real(dp)                                         :: uabs

    ! Add routine to path
    call init_routine( routine_name)

    ! Scale bed roughness based on grounded area fractions
    call self%apply_grounded_fractions_to_bed_roughness( geom, &
      bed_roughness%till_friction_angle, bed_roughness_applied)

    ! Calculate the till yield stress from the effective pressure and bed roughness
    till_yield_stress = effective_pressure * tand( bed_roughness_applied)
    call self%extend_till_yield_stress_to_neighbours( geom, till_yield_stress)

    do vi = self%mesh%vi1, self%mesh%vi2

      ! Include a normalisation term following Bueler & Brown (2009) to prevent divide-by-zero errors.
      uabs = sqrt( C%slid_delta_v**2 + u_base_a( vi)**2 + v_base_a( vi)**2)

      ! Zoet & Iverson (2020), Eq. (3) (divided by u to give beta = tau_b / u)
      basal_friction_coefficient( vi) = till_yield_stress( vi) * &
        (uabs**(1._dp / C%slid_ZI_p - 1._dp)) * ((uabs + C%slid_ZI_ut)**(-1._dp / C%slid_ZI_p))

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  function get_sliding_law_name( self) result( sliding_law_name)
    class(type_sliding_law_Zoet_Iverson), intent(in) :: self
    character(len=:), allocatable                  :: sliding_law_name
    sliding_law_name = 'Zoet_Iverson'
  end function get_sliding_law_name

end module sliding_law_Zoet_Iverson