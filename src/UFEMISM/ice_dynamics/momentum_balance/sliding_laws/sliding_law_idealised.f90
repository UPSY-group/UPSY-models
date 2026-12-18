module sliding_law_idealised

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use sliding_laws_basic, only: atype_sliding_law
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use ice_model_data, only: atype_ice_model_data
  use parameters, only: NaN, pi
  use model_configuration, only: C
  use Schoof_SSA_solution, only: Schoof2006_icestream
  use crash_mod, only: crash

  implicit none

  private

  public :: type_sliding_law_idealised

  type, extends(atype_sliding_law) :: type_sliding_law_idealised

    contains

      procedure, public :: get_sliding_law_name
      procedure, public :: calc_basal_friction_coefficient_vel_on_a => calc_basal_friction_coefficient
      procedure, public :: calc_dbeta_a_duv_base_a

      procedure, private :: calc_basal_friction_coefficient_idealised_SSA_icestream
      procedure, private :: calc_basal_friction_coefficient_idealised_ISMIP_HOM_C
      procedure, private :: calc_basal_friction_coefficient_idealised_ISMIP_HOM_D

  end type type_sliding_law_idealised

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, &
    uabs_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)

    ! In/output variables:
    class(type_sliding_law_idealised),                intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: uabs_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_basal_friction_coefficient_idealised'

    ! Add routine to path
    call init_routine( routine_name)

    ! Use the specified idealised sliding law
    select case (C%choice_idealised_sliding_law)
    case default
      call crash('unknown choice_idealised_sliding_law "' // trim( C%choice_idealised_sliding_law) // '"')
    case ('SSA_icestream')
      call self%calc_basal_friction_coefficient_idealised_SSA_icestream( uabs_base_a, &
        till_yield_stress, basal_friction_coefficient)
    case ('ISMIP-HOM_C')
      till_yield_stress( self%mesh%vi1:self%mesh%vi2) = NaN
      call self%calc_basal_friction_coefficient_idealised_ISMIP_HOM_C( basal_friction_coefficient)
    case ('ISMIP-HOM_D')
      till_yield_stress( self%mesh%vi1:self%mesh%vi2) = NaN
      call self%calc_basal_friction_coefficient_idealised_ISMIP_HOM_D( basal_friction_coefficient)
    case ('ISMIP-HOM_E')
      call crash('ISMIP-HOM experiment E is not implemented in UFEMISM')
    case ('ISMIP-HOM_F')
      call crash('ISMIP-HOM experiment F is not implemented in UFEMISM')
    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  subroutine calc_dbeta_a_duv_base_a( self, ice, u_base_b, v_base_b, dbeta_a_du_a, dbeta_a_dv_a)
    !< Calculate the Jacobian of the basal friction coefficient on the a-grid,
    !< with respect to the basal velocities on the a-grid. This Jacobian only
    !< has non-zero elements on the diagonal, so we return it as a vector.

    ! In/output variables:
    class(type_sliding_law_idealised),                intent(in   ) :: self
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
    class(type_sliding_law_idealised), intent(in) :: self
    character(len=:), allocatable                  :: sliding_law_name
    sliding_law_name = 'idealised'
  end function get_sliding_law_name

  subroutine calc_basal_friction_coefficient_idealised_SSA_icestream( self, uabs_base_a, &
    till_yield_stress, basal_friction_coefficient)

    ! In/output variables:
    class(type_sliding_law_idealised),                intent(in   ) :: self
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: uabs_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_basal_friction_coefficient_idealised_SSA_icestream'
    integer                     :: vi
    real(dp)                    :: y, u

    ! Add routine to path
    call init_routine( routine_name)

    do vi = self%mesh%vi1, self%mesh%vi2

      y = self%mesh%V( vi,2)

      call Schoof2006_icestream( &
        C%uniform_Glens_flow_factor, &
        C%Glens_flow_law_exponent, &
        C%refgeo_idealised_SSA_icestream_Hi, &
        C%refgeo_idealised_SSA_icestream_dhdx, &
        C%refgeo_idealised_SSA_icestream_L, &
        C%refgeo_idealised_SSA_icestream_m, &
        y, u, till_yield_stress( vi))

      basal_friction_coefficient( vi) = till_yield_stress( vi) / uabs_base_a( vi)

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient_idealised_SSA_icestream

  subroutine calc_basal_friction_coefficient_idealised_ISMIP_HOM_C( self, basal_friction_coefficient)

    ! In/output variables:
    class(type_sliding_law_idealised),                intent(in   ) :: self
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_basal_friction_coefficient_idealised_ISMIP_HOM_C'
    integer                     :: vi
    real(dp)                    :: x,y

    ! Add routine to path
    call init_routine( routine_name)

    do vi = self%mesh%vi1, self%mesh%vi2
      x = self%mesh%V( vi,1)
      y = self%mesh%V( vi,2)
      basal_friction_coefficient( vi) = 1000._dp + &
        1000._dp * sin( 2._dp * pi * x / C%refgeo_idealised_ISMIP_HOM_L) * &
                   sin( 2._dp * pi * y / C%refgeo_idealised_ISMIP_HOM_L)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient_idealised_ISMIP_HOM_C

  subroutine calc_basal_friction_coefficient_idealised_ISMIP_HOM_D( self, basal_friction_coefficient)

    ! In/output variables:
    class(type_sliding_law_idealised),                intent(in   ) :: self
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_basal_friction_coefficient_idealised_ISMIP_HOM_D'
    integer                     :: vi
    real(dp)                    :: x

    ! Add routine to path
    call init_routine( routine_name)

    do vi = self%mesh%vi1, self%mesh%vi2
      x = self%mesh%V( vi,1)
      basal_friction_coefficient( vi) = 1000._dp + &
        1000._dp * sin( 2._dp * pi * x / C%refgeo_idealised_ISMIP_HOM_L)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient_idealised_ISMIP_HOM_D

end module sliding_law_idealised