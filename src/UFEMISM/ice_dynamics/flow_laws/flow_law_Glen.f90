module flow_law_Glen

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use flow_laws_basic, only: atype_flow_law
  use mesh_basic, only: type_mesh
  use ice_model_data, only: atype_ice_model_data
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use model_configuration, only: C
  use parameters, only: NaN, R_gas
  use mpi_f08, only: MPI_WIN
  use Arakawa_grid_mod, only: Arakawa_grid
  use fields_dimensions, only: third_dimension
  use UPSY_main, only: UPSY
  use mesh_disc_apply_operators, only: map_ak_bks
  use mesh_zeta, only: vertical_average

  implicit none

  private

  public :: type_flow_law_Glen

  type, extends( atype_flow_law) :: type_flow_law_Glen

      real(dp), dimension(:,:), contiguous, pointer :: A_flow_ak     => null()
      real(dp), dimension(:  ), contiguous, pointer :: A_flow_vav_a  => null()
      real(dp), dimension(:,:), contiguous, pointer :: A_flow_bks    => null()
      type(MPI_WIN) :: wA_flow_ak, wA_flow_vav_a, wA_flow_bks

    contains

      procedure, public :: allocate_flow_law   => flow_law_Glen_allocate
      procedure, public :: deallocate_flow_law => flow_law_Glen_deallocate
      procedure, public :: remap_flow_law      => flow_law_Glen_remap

      procedure, public  :: calc_flow_law_prefactors => calc_Glen_flow_factor_A
      procedure, private :: calc_A_flow_ak
      procedure, private :: calc_A_flow_vav_a
      procedure, private :: calc_A_flow_bks

      procedure, public :: calc_effective_viscosity_ak    => calc_effective_viscosity_Glen_ak
      procedure, public :: calc_effective_viscosity_vav_a => calc_effective_viscosity_Glen_vav_a
      procedure, public :: calc_deta_depsilon_sq_vav_a    => calc_deta_depsilon_sq_Glen_vav_a
      procedure, public :: calc_effective_viscosity_bks   => calc_effective_viscosity_Glen_bks

      procedure, public :: get_flow_law_name

  end type type_flow_law_Glen

contains

  subroutine flow_law_Glen_allocate( self)

    ! In/output variables:
    class(type_flow_law_Glen), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'flow_law_Glen_allocate'

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Allocate all the stuff that is specific to Glen's flow law

    call self%create_field( self%A_flow_ak, self%wA_flow_ak, &
      self%mesh, Arakawa_grid%a(), third_dimension%ice_zeta( C%nz, C%choice_zeta_grid, C%zeta_irregular_log_R), &
      name      = 'A_flow_ak', &
      long_name = "Glen's flow law prefactor", &
      units     = 'Pa^-n yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())

    call self%create_field( self%A_flow_vav_a, self%wA_flow_vav_a, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'A_flow_vav_a', &
      long_name = "Glen's flow law prefactor", &
      units     = 'Pa^-n yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())

    call self%create_field( self%A_flow_bks, self%wA_flow_bks, &
      self%mesh, Arakawa_grid%b(), third_dimension%ice_zeta_stag( C%nz, C%choice_zeta_grid, C%zeta_irregular_log_R), &
      name      = 'A_flow_bks', &
      long_name = "Glen's flow law prefactor", &
      units     = 'Pa^-n yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine flow_law_Glen_allocate

  subroutine flow_law_Glen_deallocate( self)

    ! In/output variables:
    class(type_flow_law_Glen), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'flow_law_Glen_deallocate'

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Deallocate all the stuff that is specific to Glen's flow law
    nullify( self%A_flow_ak)
    nullify( self%A_flow_vav_a)
    nullify( self%A_flow_bks)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine flow_law_Glen_deallocate

  subroutine flow_law_Glen_remap( self, mesh_new)

    ! In/output variables:
    class(type_flow_law_Glen), intent(inout) :: self
    type(type_mesh), target,   intent(in   ) :: mesh_new

    ! Local variables:
    character(len=*), parameter :: routine_name = 'flow_law_Glen_remap'

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Remap all the stuff that is specific to Glen's flow law
    call self%remap_field( mesh_new, 'A_flow_ak'   , self%A_flow_ak)
    call self%remap_field( mesh_new, 'A_flow_vav_a', self%A_flow_vav_a)
    call self%remap_field( mesh_new, 'A_flow_bks'  , self%A_flow_bks)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine flow_law_Glen_remap

  subroutine calc_Glen_flow_factor_A( self, ice, geom)

    ! In/output variables
    class(type_flow_law_Glen),            intent(inout) :: self
    class(atype_ice_model_data),          intent(in   ) :: ice
    class(atype_ice_geometry_model_data), intent(in   ) :: geom

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_Glen_flow_factor_A'

    ! Add routine to path
    call init_routine( routine_name)

    call self%calc_A_flow_ak( ice, geom)
    call self%calc_A_flow_vav_a()
    call self%calc_A_flow_bks()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_Glen_flow_factor_A

  subroutine calc_A_flow_ak( self, ice, geom)

    ! In/output variables
    class(type_flow_law_Glen),            intent(inout) :: self
    class(atype_ice_model_data),          intent(in   ) :: ice
    class(atype_ice_geometry_model_data), intent(in   ) :: geom

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_A_flow_ak'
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

      self%A_flow_ak( self%mesh%vi1:self%mesh%vi2,:) = C%uniform_Glens_flow_factor

    case ('Huybrechts1992')

      ! Calculate the ice flow factor as a function of the ice temperature according to the Arrhenius relationship (Huybrechts, 1992)
      do vi = self%mesh%vi1, self%mesh%vi2
      do k = 1, C%nz

        if (ice%Ti( vi,k) < T_switch) then
          self%A_flow_ak( vi,k) = A_low_temp  * EXP(-Q_low_temp  / (R_gas * ice%Ti( vi,k)))
        else
          self%A_flow_ak( vi,k) = A_high_temp * EXP(-Q_high_temp / (R_gas * ice%Ti( vi,k)))
        end if

      end do
      end do

    end select

    ! Apply the flow enhancement factors
    do vi = self%mesh%vi1, self%mesh%vi2

      select case (C%choice_enhancement_factor_transition)
      case ('separate')

        ! Totally separate values for grounded and floating areas
        if (geom%mask_grounded_ice( vi)) then
          self%A_flow_ak( vi,:) = self%A_flow_ak( vi,:) * C%m_enh_sheet
        elseif (geom%mask_floating_ice( vi)) then
          self%A_flow_ak( vi,:) = self%A_flow_ak( vi,:) * C%m_enh_shelf
        end if

      case ('interp')

        if (geom%Hi( vi) > 0._dp .and. geom%Hib( vi) < geom%SL( vi)) then
          ! Interpolation between grounded and floating values depending on grounded fraction
          self%A_flow_ak( vi,:) = self%A_flow_ak( vi,:) * &
            (       geom%fraction_gr( vi)  * C%m_enh_sheet + &
             (1._dp-geom%fraction_gr( vi)) * C%m_enh_shelf)
        elseif (geom%mask_grounded_ice( vi)) then
          self%A_flow_ak( vi,:) = self%A_flow_ak( vi,:) * C%m_enh_sheet
        elseif (geom%mask_floating_ice( vi)) then
          self%A_flow_ak( vi,:) = self%A_flow_ak( vi,:) * C%m_enh_shelf
        end if

      case default
        call crash('unknown choice_enhancement_factor_transition "' // trim( C%choice_enhancement_factor_transition) // '"!')
      end select

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_A_flow_ak

  subroutine calc_A_flow_vav_a( self)

    ! In/output variables:
    class(type_flow_law_Glen), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'calc_A_flow_vav_a'
    integer                            :: vi
    real(dp), dimension( self%mesh%nz) :: A_prof

    ! Add routine to path
    call init_routine( routine_name)

    do vi = self%mesh%vi1, self%mesh%vi2
      A_prof = self%A_flow_ak( vi,:)
      self%A_flow_vav_a( vi) = vertical_average( self%mesh%zeta, A_prof)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_A_flow_vav_a

  subroutine calc_A_flow_bks( self)

    ! In/output variables:
    class(type_flow_law_Glen), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter                                       :: routine_name = 'calc_A_flow_bks'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2,1:self%mesh%nz  ) :: A_flow_ak_loc
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2,1:self%mesh%nz-1) :: A_flow_bks_loc

    ! Add routine to path
    call init_routine( routine_name)

    A_flow_ak_loc = self%A_flow_ak( self%mesh%vi1:self%mesh%vi2,1:self%mesh%nz)
    call map_ak_bks( self%mesh, A_flow_ak_loc, A_flow_bks_loc)
    self%A_flow_bks( self%mesh%ti1:self%mesh%ti2,1:self%mesh%nz-1) = A_flow_bks_loc

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_A_flow_bks

  subroutine calc_effective_viscosity_Glen_ak( self, &
    epsilon_sq_ak, epsilon_sq_0, eta_ak)

    ! In/output variables:
    class(type_flow_law_Glen),                                       intent(in   ) :: self
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2,1:self%mesh%nz), intent(in   ) :: epsilon_sq_ak
    real(dp),                                                        intent(in   ) :: epsilon_sq_0
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2,1:self%mesh%nz), intent(  out) :: eta_ak

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_effective_viscosity_Glen_ak'
    real(dp)                    :: eta_max
    integer                     :: vi,k

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate maximum allowed effective viscosity, for stability
    eta_max = calc_eta_max( epsilon_sq_0)

    do vi = self%mesh%vi1, self%mesh%vi2
    do k = 1, self%mesh%nz
      eta_ak( vi,k) = calc_eta_raw( self%A_flow_ak( vi,k), epsilon_sq_ak( vi,k), epsilon_sq_0)
      ! Apply limits for numerical stability
      eta_ak( vi,k) = min( max( eta_ak( vi,k), C%visc_eff_min), eta_max)
    end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_effective_viscosity_Glen_ak

  subroutine calc_effective_viscosity_Glen_vav_a( self, &
    epsilon_sq_vav_a, epsilon_sq_0, eta_vav_a)

    ! In/output variables:
    class(type_flow_law_Glen),                        intent(in   ) :: self
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: epsilon_sq_vav_a
    real(dp),                                         intent(in   ) :: epsilon_sq_0
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: eta_vav_a

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_effective_viscosity_Glen_vav_a'
    real(dp)                    :: eta_max
    integer                     :: vi

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate maximum allowed effective viscosity, for stability
    eta_max = calc_eta_max( epsilon_sq_0)

    do vi = self%mesh%vi1, self%mesh%vi2
      eta_vav_a( vi) = calc_eta_raw( self%A_flow_vav_a( vi), epsilon_sq_vav_a( vi), epsilon_sq_0)
      ! Apply limits for numerical stability
      eta_vav_a( vi) = min( max( eta_vav_a( vi), C%visc_eff_min), eta_max)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_effective_viscosity_Glen_vav_a

  subroutine calc_deta_depsilon_sq_Glen_vav_a( self, &
    epsilon_sq_vav_a, epsilon_sq_0, deta_depsilon_sq_vav_a)
    !< Derivative of the vertically averaged effective viscosity with respect to the
    !< effective strain rate squared, consistent with calc_effective_viscosity_Glen_vav_a:
    !<
    !<   eta = 1/2 A^(-1/n) (epsilon_sq + epsilon_sq_0)^m,   m = (1 - n) / (2n)
    !<
    !<   => d eta / d epsilon_sq = m * eta / (epsilon_sq + epsilon_sq_0)
    !<
    !< Where eta is limited to [visc_eff_min, eta_max], it does not depend on the
    !< strain rate, so the derivative is zero there.

    ! In/output variables:
    class(type_flow_law_Glen),                        intent(in   ) :: self
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: epsilon_sq_vav_a
    real(dp),                                         intent(in   ) :: epsilon_sq_0
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: deta_depsilon_sq_vav_a

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_deta_depsilon_sq_Glen_vav_a'
    real(dp)                    :: exponent_epsilon_sq
    real(dp)                    :: eta_max, eta
    integer                     :: vi

    ! Add routine to path
    call init_routine( routine_name)

    exponent_epsilon_sq = (1._dp - C%Glens_flow_law_exponent) / (2._dp*C%Glens_flow_law_exponent)

    ! Maximum allowed effective viscosity (same as in calc_effective_viscosity_Glen_vav_a)
    eta_max = calc_eta_max( epsilon_sq_0)

    do vi = self%mesh%vi1, self%mesh%vi2

      ! Effective viscosity before applying the limits
      eta = calc_eta_raw( self%A_flow_vav_a( vi), epsilon_sq_vav_a( vi), epsilon_sq_0)

      if (eta < C%visc_eff_min .or. eta > eta_max) then
        ! Eta is limited here, so it doesn't depend on the strain rate
        deta_depsilon_sq_vav_a( vi) = 0._dp
      else
        deta_depsilon_sq_vav_a( vi) = exponent_epsilon_sq * eta / (epsilon_sq_vav_a( vi) + epsilon_sq_0)
      end if

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_deta_depsilon_sq_Glen_vav_a

  subroutine calc_effective_viscosity_Glen_bks( self, &
    epsilon_sq_bks, epsilon_sq_0, eta_bks)

    ! In/output variables:
    class(type_flow_law_Glen),                                         intent(in   ) :: self
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2,1:self%mesh%nz-1), intent(in   ) :: epsilon_sq_bks
    real(dp),                                                          intent(in   ) :: epsilon_sq_0
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2,1:self%mesh%nz-1), intent(  out) :: eta_bks

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_effective_viscosity_Glen_bks'
    real(dp)                    :: eta_max
    integer                     :: ti,ks

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate maximum allowed effective viscosity, for stability
    eta_max = calc_eta_max( epsilon_sq_0)

    do ti = self%mesh%ti1, self%mesh%ti2
    do ks = 1, self%mesh%nz-1
      eta_bks( ti,ks) = calc_eta_raw( self%A_flow_bks( ti,ks), epsilon_sq_bks( ti,ks), epsilon_sq_0)
      ! Apply limits for numerical stability
      eta_bks( ti,ks) = min( max( eta_bks( ti,ks), C%visc_eff_min), eta_max)
    end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_effective_viscosity_Glen_bks

  ! == Helper functions shared by the effective viscosity routines and their derivatives

  pure elemental function calc_eta_raw( A_flow, epsilon_sq, epsilon_sq_0) result( eta)
    !< Effective viscosity according to Glen's flow law, before applying the limits:
    !<
    !<   eta = 1/2 A^(-1/n) (epsilon_sq + epsilon_sq_0)^((1 - n) / (2n))

    ! In/output variables:
    real(dp), intent(in) :: A_flow
    real(dp), intent(in) :: epsilon_sq
    real(dp), intent(in) :: epsilon_sq_0
    real(dp)             :: eta

    ! Local variables:
    real(dp) :: exponent_A, exponent_epsilon_sq

    exponent_A          = -1._dp / C%Glens_flow_law_exponent
    exponent_epsilon_sq = (1._dp - C%Glens_flow_law_exponent) / (2._dp*C%Glens_flow_law_exponent)

    eta = 0.5_dp * A_flow**exponent_A * (epsilon_sq + epsilon_sq_0)**exponent_epsilon_sq

  end function calc_eta_raw

  pure function calc_eta_max( epsilon_sq_0) result( eta_max)
    !< Maximum allowed effective viscosity, for numerical stability: the viscosity at
    !< zero strain rate for a very small flow factor A_flow_min

    ! In/output variables:
    real(dp), intent(in) :: epsilon_sq_0
    real(dp)             :: eta_max

    ! Local variables:
    real(dp), parameter :: A_flow_min = 1e-18_dp

    eta_max = calc_eta_raw( A_flow_min, 0._dp, epsilon_sq_0)

  end function calc_eta_max

  function get_flow_law_name( self) result( flow_law_name)
    class(type_flow_law_Glen), intent(in) :: self
    character(len=:), allocatable         :: flow_law_name
    flow_law_name = 'Glen'
  end function get_flow_law_name

end module flow_law_Glen
