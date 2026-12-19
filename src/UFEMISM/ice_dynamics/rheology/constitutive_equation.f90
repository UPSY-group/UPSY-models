module constitutive_equation

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine, crash
  use model_configuration, only: C
  use parameters
  use mesh_basic, only: type_mesh
  use ice_model_data, only: atype_ice_model_data
  use ice_geometry_model_data, only: atype_ice_geometry_model_data

  implicit none

  private

  public :: calc_vertically_averaged_effective_viscosity_Glen, calc_effective_viscosity_Glen_3D, &
    calc_effective_viscosity_Glen_3D_uv_only, calc_ice_rheology_Glen

contains

  ! ===== Glen's Flow Law =====
  ! ===========================

  ! The flow law itself, relating the effective viscosity to the effective strain rate,
  ! and a (temperature-dependent) "flow factor"

  subroutine calc_vertically_averaged_effective_viscosity_Glen( A_flow_vav, &
    epsilon_sq_vav, epsilon_sq_0, eta_vav)

    ! In/output variables:
    real(dp), dimension(:), intent(in   ) :: A_flow_vav
    real(dp), dimension(:), intent(in   ) :: epsilon_sq_vav
    real(dp),               intent(in   ) :: epsilon_sq_0
    real(dp), dimension(:), intent(  out) :: eta_vav

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_vertically_averaged_effective_viscosity_Glen'
    real(dp)                    :: exponent_A, exponent_epsilon_sq
    real(dp), parameter         :: A_flow_min = 1e-18_dp
    real(dp)                    :: eta_max
    integer                     :: i

    ! Add routine to path
    call init_routine( routine_name)

    exponent_A          = -1._dp / C%Glens_flow_law_exponent
    exponent_epsilon_sq = (1._dp - C%Glens_flow_law_exponent) / (2._dp*C%Glens_flow_law_exponent)

    ! Calculate maximum allowed effective viscosity, for stability
    eta_max = 0.5_dp * A_flow_min**exponent_A * epsilon_sq_0**exponent_epsilon_sq

    do i = 1, size( A_flow_vav,1)
      eta_vav( i) = 0.5_dp * A_flow_vav( i)**exponent_A * &
        (epsilon_sq_vav( i))**exponent_epsilon_sq
      ! Apply limits for numerical stability
      eta_vav( i) = min( max( eta_vav( i), C%visc_eff_min), eta_max)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_vertically_averaged_effective_viscosity_Glen

  subroutine calc_effective_viscosity_Glen_3D( A_flow, &
    epsilon_sq, epsilon_sq_0, eta)

    ! In/output variables:
    real(dp), dimension(:,:), intent(in   ) :: A_flow
    real(dp), dimension(:,:), intent(in   ) :: epsilon_sq
    real(dp),                 intent(in   ) :: epsilon_sq_0
    real(dp), dimension(:,:), intent(  out) :: eta

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_effective_viscosity_Glen_3D'
    real(dp)                    :: exponent_A, exponent_epsilon_sq
    real(dp), parameter         :: A_flow_min = 1e-18_dp
    real(dp)                    :: eta_max
    integer                     :: i,k

    ! Add routine to path
    call init_routine( routine_name)

    exponent_A          = -1._dp / C%Glens_flow_law_exponent
    exponent_epsilon_sq = (1._dp - C%Glens_flow_law_exponent) / (2._dp*C%Glens_flow_law_exponent)

    ! Calculate maximum allowed effective viscosity, for stability
    eta_max = 0.5_dp * A_flow_min**exponent_A * epsilon_sq_0**exponent_epsilon_sq

    do i = 1, size( A_flow,1)
    do k = 1, size( A_flow,2)
      eta( i,k) = 0.5_dp * A_flow( i,k)**exponent_A * &
        (epsilon_sq( i,k))**exponent_epsilon_sq
      ! Apply limits for numerical stability
      eta( i,k) = min( max( eta( i,k), C%visc_eff_min), eta_max)
    end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_effective_viscosity_Glen_3D

  pure function calc_effective_viscosity_Glen_3D_uv_only( Glens_flow_law_epsilon_sq_0_applied, &
    du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, A) RESULT( eta)
    !< Calculate the effective viscosity eta as a function of the strain rates du/dx,
    !< du/dy, du/dz, dv/dx, dv/dy, dv/dz (so excluding the gradients of w),
    !< according to Glen's flow law.

    ! In/output variables:
    real(dp), intent(in)    :: Glens_flow_law_epsilon_sq_0_applied
    real(dp), intent(in)    :: du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz
    real(dp), intent(in)    :: A
    real(dp)                :: eta

    ! Local variables:
    real(dp) :: epsilon_sq

    ! Calculate the square of the effective strain rate epsilon
    epsilon_sq = du_dx**2 + &
                 dv_dy**2 + &
                 du_dx * dv_dy + &
                 0.25_dp * (du_dy + dv_dx)**2 + &
                 0.25_dp * (du_dz**2 + dv_dz**2) + &
                 Glens_flow_law_epsilon_sq_0_applied

    ! Calculate the effective viscosity eta
    eta = 0.5_dp * A**(-1._dp / C%Glens_flow_law_exponent) * &
      (epsilon_sq)**((1._dp - C%Glens_flow_law_exponent) / (2._dp*C%Glens_flow_law_exponent))

  end function calc_effective_viscosity_Glen_3D_uv_only

  ! The calculation of the temperature-dependent flow factor

  subroutine calc_ice_rheology_Glen( mesh, ice, geom)
    !< Calculate the flow factor A in Glen's flow law

    ! In/output variables
    type(type_mesh),                      intent(in   ) :: mesh
    class(atype_ice_model_data),          intent(inout) :: ice
    class(atype_ice_geometry_model_data), intent(in   ) :: geom

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'calc_ice_rheology_Glen'
    integer                        :: vi,k
    real(dp), parameter            :: T_switch    = 263.15_dp     ! [K]           Temperature separating the "low" from the "high" temperature regime
    real(dp), parameter            :: A_low_temp  = 1.14E-05_dp   ! [Pa^-3 yr^-1] The constant a in the Arrhenius relationship
    real(dp), parameter            :: A_high_temp = 5.47E+10_dp   ! [Pa^-3 yr^-1] The constant a in the Arrhenius relationship
    real(dp), parameter            :: Q_low_temp  = 6.0E+04_dp    ! [J mol^-1]    Activation energy for creep in the Arrhenius relationship
    real(dp), parameter            :: Q_high_temp = 13.9E+04_dp   ! [J mol^-1]    Activation energy for creep in the Arrhenius relationship

    ! Add routine to path
    call init_routine( routine_name)

    select case (C%choice_ice_rheology_Glen)
    case default
      call crash('unknown choice_ice_rheology_Glen "' // trim( C%choice_ice_rheology_Glen) // '"!')
    case ('uniform')
      ! Apply a uniform value for the ice flow factor

      ice%A_flow = C%uniform_Glens_flow_factor

    case ('Huybrechts1992')

      ! Calculate the ice flow factor as a function of the ice temperature according to the Arrhenius relationship (Huybrechts, 1992)
      do vi = mesh%vi1, mesh%vi2
      do k = 1, C%nz

        if (ice%Ti( vi,k) < T_switch) then
          ice%A_flow( vi,k) = A_low_temp  * EXP(-Q_low_temp  / (R_gas * ice%Ti( vi,k)))
        else
          ice%A_flow( vi,k) = A_high_temp * EXP(-Q_high_temp / (R_gas * ice%Ti( vi,k)))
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
          ice%A_flow( vi,:) = ice%A_flow( vi,:) * C%m_enh_sheet
        elseif (geom%mask_floating_ice( vi)) then
          ice%A_flow( vi,:) = ice%A_flow( vi,:) * C%m_enh_shelf
        end if

      case ('interp')

        if (geom%Hi( vi) > 0._dp .and. geom%Hib( vi) < geom%SL( vi)) then
          ! Interpolation between grounded and floating values depending on grounded fraction
          ice%A_flow( vi,:) = ice%A_flow( vi,:) * &
            (       geom%fraction_gr( vi)  * C%m_enh_sheet + &
             (1._dp-geom%fraction_gr( vi)) * C%m_enh_shelf)
        elseif (geom%mask_grounded_ice( vi)) then
          ice%A_flow( vi,:) = ice%A_flow( vi,:) * C%m_enh_sheet
        elseif (geom%mask_floating_ice( vi)) then
          ice%A_flow( vi,:) = ice%A_flow( vi,:) * C%m_enh_shelf
        end if

      case default
        call crash('unknown choice_enhancement_factor_transition "' // trim( C%choice_enhancement_factor_transition) // '"!')
      end select

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_ice_rheology_Glen

end module constitutive_equation
