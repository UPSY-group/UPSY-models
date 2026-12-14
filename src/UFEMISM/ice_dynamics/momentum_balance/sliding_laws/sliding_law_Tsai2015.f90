module sliding_law_Tsai2015

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use sliding_laws_basic, only: atype_sliding_law
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use model_configuration, only: C
  use parameters, only: NaN

  implicit none

  private

  public :: type_sliding_law_Tsai2015

  type, extends(atype_sliding_law) :: type_sliding_law_Tsai2015

    contains

      procedure, public :: get_sliding_law_name
      procedure, public :: calc_basal_friction_coefficient_vel_on_a => calc_basal_friction_coefficient

  end type type_sliding_law_Tsai2015

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, &
    u_base_a, v_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)
    ! Modified power-law relation according to Tsai et al. (2015)
    ! (implementation based on equations provided by Asay-Davis et al., 2016)
    !
    ! Asay-Davis et al.: Experimental design for three interrelated marine ice sheet and ocean model
    ! intercomparison projects: MISMIP v. 3 (MISMIP+), ISOMIP v. 2 (ISOMIP+) and MISOMIP v. 1 (MISOMIP1),
    ! Geoscientific Model Development 9, 2471-2497, 2016
    !
    ! Tsai et al.: Marine ice-sheet profiles and stability under Coulomb basal conditions,
    ! Journal of Glaciology 61, 205–215, doi:10.3189/2015JoG14J221, 2015.

    ! In/output variables:
    class(type_sliding_law_Tsai2015),                 intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: u_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: v_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_basal_friction_coefficient_Tsai2015'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: alpha_sq_applied
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: beta_sq_applied
    integer                                          :: vi
    real(dp)                                         :: uabs

    ! Add routine to path
    call init_routine( routine_name)

    till_yield_stress( self%mesh%vi1:self%mesh%vi2) = NaN

    ! Scale bed roughness based on grounded area fractions
    call self%apply_grounded_fractions_to_bed_roughness( geom, &
      bed_roughness%alpha_sq, alpha_sq_applied)
    call self%apply_grounded_fractions_to_bed_roughness( geom, &
      bed_roughness%beta_sq, beta_sq_applied)

    ! Calculate beta
    do vi = self%mesh%vi1, self%mesh%vi2

      ! Include a normalisation term following Bueler & Brown (2009) to prevent divide-by-zero errors.
      uabs = sqrt( C%slid_delta_v**2 + u_base_a( vi)**2 + v_base_a( vi)**2)

      ! Asay-Davis et al. (2016), Eq. 7
      basal_friction_coefficient( vi) = min( alpha_sq_applied( vi) * effective_pressure( vi), &
        beta_sq_applied( vi) * uabs ** (1._dp / C%slid_Weertman_m)) * uabs**(-1._dp)

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  function get_sliding_law_name( self) result( sliding_law_name)
    class(type_sliding_law_Tsai2015), intent(in) :: self
    character(len=:), allocatable                  :: sliding_law_name
    sliding_law_name = 'Tsai2015'
  end function get_sliding_law_name

end module sliding_law_Tsai2015