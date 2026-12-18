module sliding_law_Budd

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use sliding_laws_basic, only: atype_sliding_law
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use ice_model_data, only: atype_ice_model_data
  use model_configuration, only: C

  implicit none

  private

  public :: type_sliding_law_Budd

  type, extends(atype_sliding_law) :: type_sliding_law_Budd

    contains

      procedure, public :: get_sliding_law_name
      procedure, public :: calc_basal_friction_coefficient_vel_on_a => calc_basal_friction_coefficient
      procedure, public :: calc_dbeta_a_duv_base_a

  end type type_sliding_law_Budd

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, &
    uabs_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)

    ! In/output variables:
    class(type_sliding_law_Budd),                     intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: uabs_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_basal_friction_coefficient_Budd'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: bed_roughness_applied
    integer                                          :: vi

    ! Add routine to path
    call init_routine( routine_name)

    ! Scale bed roughness based on grounded area fractions
    call self%apply_grounded_fractions_to_bed_roughness( geom, &
      bed_roughness%till_friction_angle, bed_roughness_applied)

    ! Calculate the till yield stress from the effective pressure and bed roughness
    till_yield_stress = effective_pressure * tand( bed_roughness_applied)
    call self%extend_till_yield_stress_to_neighbours( geom, till_yield_stress)

    do vi = self%mesh%vi1, self%mesh%vi2
      basal_friction_coefficient( vi) = till_yield_stress( vi) * &
        uabs_base_a( vi) ** (C%slid_Budd_q_plastic - 1._dp) / (C%slid_Budd_u_threshold ** C%slid_Budd_q_plastic)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  subroutine calc_dbeta_a_duv_base_a( self, ice, u_base_b, v_base_b, dbeta_a_du_a, dbeta_a_dv_a)
    !< Calculate the Jacobian of the basal friction coefficient on the a-grid,
    !< with respect to the basal velocities on the a-grid. This Jacobian only
    !< has non-zero elements on the diagonal, so we return it as a vector.

    ! In/output variables:
    class(type_sliding_law_Budd),                     intent(in   ) :: self
    class(atype_ice_model_data),                      intent(in   ) :: ice
    real(dp), dimension(:),                           intent(in   ) :: u_base_b, v_base_b
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: dbeta_a_du_a, dbeta_a_dv_a  ! Diagonals of the (nV x nV) matrices

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_dbeta_a_duv_base_a'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: u_base_a, v_base_a
    real(dp)                                         :: q_zi, ut_zi, uabs, dbeta_duabs
    integer                                          :: vi

    ! Add routine to path
    call init_routine( routine_name)

    call crash('not implemented yet for sliding law ' // self%get_sliding_law_name())

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_dbeta_a_duv_base_a

  function get_sliding_law_name( self) result( sliding_law_name)
    class(type_sliding_law_Budd), intent(in) :: self
    character(len=:), allocatable                  :: sliding_law_name
    sliding_law_name = 'Budd'
  end function get_sliding_law_name

end module sliding_law_Budd