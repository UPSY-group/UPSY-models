module sliding_law_Zoet_Iverson

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use sliding_laws_basic, only: atype_sliding_law
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use ice_model_data, only: atype_ice_model_data
  use model_configuration, only: C
  use parameters, only: NaN
  use mesh_disc_apply_operators, only: map_b_a_2D

  implicit none

  private

  public :: type_sliding_law_Zoet_Iverson

  type, extends(atype_sliding_law) :: type_sliding_law_Zoet_Iverson

    contains

      procedure, public :: get_sliding_law_name
      procedure, public :: calc_basal_friction_coefficient_vel_on_a => calc_basal_friction_coefficient
      procedure, public :: calc_dbeta_a_duv_base_a

  end type type_sliding_law_Zoet_Iverson

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, &
    uabs_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)
    ! Zoet-Iverson sliding law (Zoet & Iverson, 2020)

    ! In/output variables:
    class(type_sliding_law_Zoet_Iverson),             intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: uabs_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_basal_friction_coefficient_Zoet_Iverson'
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

    ! Zoet & Iverson (2020), Eq. (3) (divided by u to give beta = tau_b / u)
    do vi = self%mesh%vi1, self%mesh%vi2
      basal_friction_coefficient( vi) = till_yield_stress( vi) * &
        (uabs_base_a( vi)**(1._dp / C%slid_ZI_p - 1._dp)) * ((uabs_base_a( vi) + C%slid_ZI_ut)**(-1._dp / C%slid_ZI_p))
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  subroutine calc_dbeta_a_duv_base_a( self, ice, u_base_b, v_base_b, dbeta_a_du_a, dbeta_a_dv_a)
    !< Calculate the Jacobian of the basal friction coefficient on the a-grid,
    !< with respect to the basal velocities on the a-grid. This Jacobian only
    !< has non-zero elements on the diagonal, so we return it as a vector.

    ! In/output variables:
    class(type_sliding_law_Zoet_Iverson),             intent(in   ) :: self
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

    ! Map basal velocities from the b-grid to the a-grid
    call map_b_a_2D( self%mesh, u_base_b, u_base_a)
    call map_b_a_2D( self%mesh, v_base_b, v_base_a)

    q_zi  = 1._dp / C%slid_ZI_p
    ut_zi = C%slid_ZI_ut

    do vi = self%mesh%vi1, self%mesh%vi2
      uabs = sqrt( C%slid_delta_v**2 + u_base_a( vi)**2 + v_base_a( vi)**2)
      dbeta_duabs = ice%till_yield_stress( vi) * uabs**(q_zi - 2._dp) * (uabs + ut_zi)**(-q_zi - 1._dp) &
        * ((q_zi - 1._dp) * ut_zi - uabs)
      dbeta_a_du_a( vi) = dbeta_duabs * u_base_a( vi) / uabs
      dbeta_a_dv_a( vi) = dbeta_duabs * v_base_a( vi) / uabs
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_dbeta_a_duv_base_a

  function get_sliding_law_name( self) result( sliding_law_name)
    class(type_sliding_law_Zoet_Iverson), intent(in) :: self
    character(len=:), allocatable                  :: sliding_law_name
    sliding_law_name = 'Zoet_Iverson'
  end function get_sliding_law_name

end module sliding_law_Zoet_Iverson