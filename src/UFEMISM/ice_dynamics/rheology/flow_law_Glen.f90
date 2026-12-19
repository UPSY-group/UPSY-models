module flow_law_Glen

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use flow_laws_basic, only: atype_flow_law
  use mesh_basic, only: type_mesh
  use ice_model_data, only: atype_ice_model_data
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use model_configuration, only: C
  use parameters, only: R_gas

  implicit none

  private

  public :: type_flow_law_Glen

  type, extends( atype_flow_law) :: type_flow_law_Glen

      real(dp), dimension(:,:), allocatable :: A_flow

    contains

      procedure, public :: calc_flow_law_prefactors => calc_Glen_flow_factor_A
      procedure, public :: calc_effective_viscosity => calc_effective_viscosity_Glen

      procedure, public :: get_flow_law_name

  end type type_flow_law_Glen

contains

  subroutine calc_Glen_flow_factor_A( self, mesh, ice, geom)

    ! In/output variables
    class(type_flow_law_Glen),            intent(inout) :: self
    type(type_mesh),                      intent(in   ) :: mesh
    class(atype_ice_model_data),          intent(in   ) :: ice
    class(atype_ice_geometry_model_data), intent(in   ) :: geom

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_Glen_flow_factor_A'
    integer                     :: vi,k
    real(dp), parameter         :: T_switch    = 263.15_dp     ! [K]           Temperature separating the "low" from the "high" temperature regime
    real(dp), parameter         :: A_low_temp  = 1.14E-05_dp   ! [Pa^-3 yr^-1] The constant a in the Arrhenius relationship
    real(dp), parameter         :: A_high_temp = 5.47E+10_dp   ! [Pa^-3 yr^-1] The constant a in the Arrhenius relationship
    real(dp), parameter         :: Q_low_temp  = 6.0E+04_dp    ! [J mol^-1]    Activation energy for creep in the Arrhenius relationship
    real(dp), parameter         :: Q_high_temp = 13.9E+04_dp   ! [J mol^-1]    Activation energy for creep in the Arrhenius relationship

    ! Add routine to path
    call init_routine( routine_name)

    select case (C%choice_ice_rheology_Glen)
    case default
      call crash('unknown choice_ice_rheology_Glen "' // trim( C%choice_ice_rheology_Glen) // '"!')
    case ('uniform')
      ! Apply a uniform value for the ice flow factor

      self%A_flow = C%uniform_Glens_flow_factor

    case ('Huybrechts1992')

      ! Calculate the ice flow factor as a function of the ice temperature according to the Arrhenius relationship (Huybrechts, 1992)
      do vi = mesh%vi1, mesh%vi2
      do k = 1, C%nz

        if (ice%Ti( vi,k) < T_switch) then
          self%A_flow( vi,k) = A_low_temp  * EXP(-Q_low_temp  / (R_gas * ice%Ti( vi,k)))
        else
          self%A_flow( vi,k) = A_high_temp * EXP(-Q_high_temp / (R_gas * ice%Ti( vi,k)))
        end if

      end do
      end do

    end select

    ! Apply the flow enhancement factors
    do vi = mesh%vi1, mesh%vi2

      select case (C%choice_enhancement_factor_transition)
      case ('separate')

        ! Totally separate values for grounded and floating areas
        if (geom%mask_grounded_ice( vi)) then
          self%A_flow( vi,:) = self%A_flow( vi,:) * C%m_enh_sheet
        elseif (geom%mask_floating_ice( vi)) then
          self%A_flow( vi,:) = self%A_flow( vi,:) * C%m_enh_shelf
        end if

      case ('interp')

        if (geom%Hi( vi) > 0._dp .and. geom%Hib( vi) < geom%SL( vi)) then
          ! Interpolation between grounded and floating values depending on grounded fraction
          self%A_flow( vi,:) = self%A_flow( vi,:) * &
            (       geom%fraction_gr( vi)  * C%m_enh_sheet + &
             (1._dp-geom%fraction_gr( vi)) * C%m_enh_shelf)
        elseif (geom%mask_grounded_ice( vi)) then
          self%A_flow( vi,:) = self%A_flow( vi,:) * C%m_enh_sheet
        elseif (geom%mask_floating_ice( vi)) then
          self%A_flow( vi,:) = self%A_flow( vi,:) * C%m_enh_shelf
        end if

      case default
        call crash('unknown choice_enhancement_factor_transition "' // trim( C%choice_enhancement_factor_transition) // '"!')
      end select

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_Glen_flow_factor_A

  pure elemental function calc_effective_viscosity_Glen( self, &
    epsilon_sq, epsilon_sq_0) result( eta)

    ! In/output variables:
    class(type_flow_law_Glen), intent(in   ) :: self
    real(dp),                  intent(in   ) :: epsilon_sq
    real(dp),                  intent(in   ) :: epsilon_sq_0
    real(dp)                                 :: eta

    ! Local variables:
    real(dp)            :: exponent_A, exponent_epsilon_sq
    real(dp), parameter :: A_flow_min = 1e-18_dp
    real(dp)            :: eta_max

    exponent_A          = -1._dp / C%Glens_flow_law_exponent
    exponent_epsilon_sq = (1._dp - C%Glens_flow_law_exponent) / (2._dp*C%Glens_flow_law_exponent)

    ! Calculate maximum allowed effective viscosity, for stability
    eta_max = 0.5_dp * A_flow_min**exponent_A * epsilon_sq_0**exponent_epsilon_sq

    ! DENK DROM
    error stop
    ! eta = 0.5_dp * self%A_flow**exponent_A * epsilon_sq**exponent_epsilon_sq

    ! Apply limits for numerical stability
    eta = min( max( eta, C%visc_eff_min), eta_max)

  end function calc_effective_viscosity_Glen

  function get_flow_law_name( self) result( flow_law_name)
    class(type_flow_law_Glen), intent(in) :: self
    character(len=:), allocatable         :: flow_law_name
    flow_law_name = 'Glen'
  end function get_flow_law_name

end module flow_law_Glen
