module climate_matrix
  ! ===========================
  ! == Climate matrix
  ! ===========================
  ! Climate matrix with warm + cold snapshots, forced with CO2 
  ! (from record or from inverse routine) from Berends et al., 2018
  ! Generalised for different timeframes, L.B. Stap (2021)

  use precisions                                             , only: dp
  use mpi_basic                                              , only: par, sync
  use call_stack_and_comp_time_tracking                      , only: crash, init_routine, finalise_routine
  use model_configuration                                    , only: C
  use parameters
  use mpi_f08, only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, MPI_INTEGER
  use mesh_basic                                             , only: type_mesh
  use ice_model_data                                         , only: atype_ice_model_data
  use ice_geometry_model_data                                , only: atype_ice_geometry_model_data
  use ice_model_main                                         , only: type_ice_model
  use xy_grid_basic                                          , only: type_xy_grid
  use climate_model_types                                    , only: type_climate_model, type_climate_model_matrix, type_climate_model_snapshot_deprecated
  use global_forcing_types                                   , only: type_global_forcing
  use SMB_model                                              , only: atype_SMB_model
  use SMB_IMAU_ITM                                           , only: type_SMB_model_IMAU_ITM
  use SMB_ITM_v2                                             , only: type_SMB_model_ITM_v2
  use reallocate_mod                                         , only: reallocate_bounds
  use netcdf_io_main
  use mesh_data_smoothing                                    , only: smooth_Gaussian
  use climate_model_utilities                                , only: allocate_climate_snapshot, read_climate_snapshot, adapt_precip_CC, adapt_precip_Roe, get_insolation_at_time
  use assertions_basic                                       , only: assert
  use reference_geometry_types                               , only: type_reference_geometry
  use climate_model_basic                                    , only: atype_climate_model
  use climate_model_types                                    , only: type_climate_model
  use series_utilities                                       , only: update_timeframes_from_record, interpolate_value_from_forcing_record

  implicit none

  private
  public :: type_climate_model_snapshot_plus_anomalies

    type, extends(atype_climate_model) :: type_climate_model_matrix

      type(type_climate_model_snapshot)             :: GCM_PI
      type(type_climate_model_snapshot)             :: GCM_warm
      type(type_climate_model_snapshot)             :: GCM_cold

      ! The present-day climate
      type(type_climate_model_snapshot)             :: PD_obs

      ! GCM bias
      real(dp), dimension(:,:), contiguous, pointer :: GCM_bias_T2m     => null()
      real(dp), dimension(:,:), contiguous, pointer :: GCM_bias_Precip  => null()
      real(dp), dimension(:  ), contiguous, pointer :: GCM_bias_Hs      => null()
      real(dp), dimension(:,:), contiguous, pointer :: GCM_bias_Wind_LR => null()
      real(dp), dimension(:,:), contiguous, pointer :: GCM_bias_Wind_DU => null()
      integer :: wGCM_bias_T2m, wGCM_bias_Precip, wGCM_bias_Hs, wGCM_bias_Wind_LR, wGCM_bias_Wind_DU

      ! Total yearly absorbed insolation, used in the climate matrix for interpolation
      real(dp), dimension(:  ), contiguous, pointer ::  I_abs
      integer :: wI_abs

      real(dp), dimension(:  ), allocatable         :: lambda

      real(dp)                                      :: CO2
      real(dp)                                      :: orbit_time                    ! the time (in ky ago) for the orbital forcing (Q_TOA can then be read from laskar data)
      real(dp)                                      :: orbit_ecc                     ! orbital parameters
      real(dp)                                      :: orbit_obl
      real(dp)                                      :: orbit_pre
      real(dp)                                      :: sealevel

      contains
        procedure, public :: allocate_climate_model   => climate_model_matrix_allocate
        procedure, public :: deallocate_climate_model => climate_model_matrix_deallocate
        procedure, public :: initialise_climate_model => climate_model_matrix_initialise
        procedure, public :: run_climate_model        => climate_model_matrix_run
        procedure, public :: remap_climate_model      => climate_model_matrix_remap
        procedure, public :: get_climate_model_name

        procedure, private :: run_climate_model_matrix_temperature
        procedure, private :: run_climate_model_matrix_precipitation
        procedure, private :: weighting_fields_matrix_temperature
        procedure, private :: weighting_fields_matrix_precipitation
        procedure, private :: initialise_matrix_calc_GCM_bias
        procedure, private :: initialise_matrix_apply_bias_correction
        procedure, private :: calc_lapse_rate_over_ice
        procedure, private :: initialise_matrix_calc_spatially_variable_lapserate
        procedure, private :: calc_regional_avrg_temperature_outside_icesheet
        procedure, private :: initialise_matrix_calc_absorbed_insolation

        procedure, private :: apply_geometry_downscaling_corrections

        procedure, private :: update_climate_timeframes
        procedure, private :: interpolate_between_climate_anomaly_timeframes

        procedure, private :: initialise_insolation_forcing
        procedure, private :: get_insolation_at_time
        procedure, private :: update_insolation_timeframes_from_file
    end type type_climate_model_matrix

  

contains


  ! ====================================
  ! Main routines
  ! ====================================
  subroutine climate_model_matrix_allocate( self, geom)

    ! In/output variables:
    class(type_climate_model_matrix),          intent(inout) :: self
    class(atype_ice_geometry_model_data),      intent(in   ) :: geom

    ! Local variables:
    character(len=*), parameter :: routine_name = 'climate_model_matrix_allocate'

    ! Add routine to call stack
    call init_routine( routine_name)

    call self%GCM_PI%allocate()
    call self%GCM_warm%allocate()
    call self%GCM_cold%allocate()
    call self%PD_obs%allocate()

    call self%create_field( self%GCM_bias_T2m, self%wGCM_bias_T2m, &
      self%mesh, Arakawa_grid%a(), third_dimension%month(), &
      name      = 'GCM_bias_T2m', &
      long_name = 'Monthly 2-m air temperature GCM bias', &
      units     = 'K', &
      remap_method = 'reallocate')

    call self%create_field( self%GCM_bias_Precip, self%wGCM_bias_Precip, &
      self%mesh, Arakawa_grid%a(), third_dimension%month(), &
      name      = 'GCM_bias_Precip', &
      long_name = 'Monthly precipitation GCM bias', &
      units     = 'm.w.e. month^-1', &
      remap_method = 'reallocate')

    call self%create_field( self%GCM_bias_Hs, self%wGCM_bias_Hs, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'GCM_bias_Hs', &
      long_name = 'Surface elevation GCM bias', &
      units     = 'm', &
      remap_method = 'reallocate')

    call self%create_field( self%GCM_bias_T2m, self%wGCM_bias_T2m, &
      self%mesh, Arakawa_grid%a(), third_dimension%month(), &
      name      = 'GCM_bias_T2m', &
      long_name = 'Monthly 2-m air temperature GCM bias', &
      units     = 'K', &
      remap_method = 'reallocate')

    call self%create_field( self%GCM_bias_Wind_LR, self%wGCM_bias_Wind_LR, &
      self%mesh, Arakawa_grid%a(), third_dimension%month(), &
      name      = 'GCM_bias_Wind_LR', &
      long_name = 'Monthly left-right GCM bias', &
      units     = 'm.w.e. month^-1', &
      remap_method = 'reallocate')

    call self%create_field( self%GCM_bias_Wind_DU, self%wGCM_bias_Wind_DU, &
      self%mesh, Arakawa_grid%a(), third_dimension%month(), &
      name      = 'GCM_bias_Wind_DU', &
      long_name = 'Monthly down-up GCM bias', &
      units     = 'm.w.e. month^-1', &
      remap_method = 'reallocate')

    call self%create_field( self%I_abs, self%wI_abs, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'I_abs', &
      long_name = 'Total absorbed insolation', &
      units     = 'W m^-2', &
      remap_method = 'reallocate')

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine climate_model_matrix_allocate

  subroutine climate_model_matrix_deallocate( self)

    ! In/output variables:
    class(type_climate_model_matrix), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'climate_model_matrix_deallocate'

    ! Add routine to call stack
    call init_routine( routine_name)

    call self%GCM_PI%deallocate()
    call self%GCM_warm%deallocate()
    call self%GCM_cold%deallocate()
    call self%PD_obs%deallocate()

    nullify( self%GCM_bias_T2m)
    nullify( self%GCM_bias_Precip)
    nullify( self%GCM_bias_Hs)

    nullify( self%GCM_bias_Wind_LR)
    nullify( self%GCM_bias_Wind_DU)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine climate_model_matrix_deallocate

  subroutine climate_matrix_initialise(self, geom, refgeo_PD, refgeo_init)
    ! Initialise the climate model

    ! In- and output variables
    class(type_climate_model_matrix),       intent(inout) :: self
    class(atype_ice_geometry_model_data),   intent(in   ) :: geom
    type(type_reference_geometry),          intent(in   ) :: refgeo_PD
    type(type_reference_geometry),          intent(in   ) :: refgeo_init
    ! TODO: how to get the global forcing type?

    ! Local variables:
    character(LEN=256), parameter                      :: routine_name = 'climate_matrix_initialise'
    integer                                            :: vi, m

    ! Add routine to path
    call init_routine( routine_name)

    call self%GCM_PI%initialise(   geom, refgeo_PD, refgeo_init)
    call self%GCM_warm%initialise( geom, refgeo_PD, refgeo_init)
    call self%GCM_cold%initialise( geom, refgeo_PD, refgeo_init)
    call self%PD_obs%initialise(   geom, refgeo_PD, refgeo_init)

    ! Get the orbit time
    self%GCM_PI%orbit_time   = 0._dp
    self%GCM_warm%orbit_time = C%climate_matrix_warm_orbit_time
    self%GCM_cold%orbit_time = C%climate_matrix_cold_orbit_time

    ! Calculate spatially variable lapse rate

    ! Use a uniform value for the warm snapshot [this assumes "warm" is actually identical to PI!]
    self%GCM_warm%lambda( self%mesh%vi1:self%mesh%vi2) = C%climate_matrix_constant_lapserate

    if     (self%region_name() == 'NAM' .OR. self%region_name() == 'EAS') then
      call self%initialise_matrix_calc_spatially_variable_lapserate()
    elseif (self%region_name() == 'GLR' .OR. self%region_name() == 'ANT') then
      self%GCM_cold%lambda( self%mesh%vi1:self%mesh%vi2) = C%climate_matrix_constant_lapserate
      call sync
    end if

    ! Calculate GCM bias
    call self%initialise_matrix_calc_GCM_bias()

    ! Apply bias correction
    if (C%climate_matrix_biascorrect_warm) call initialise_matrix_apply_bias_correction( self%mesh, self%GCM_warm, self%GCM_bias_T2m, self%GCM_bias_Precip)
    if (C%climate_matrix_biascorrect_cold) call initialise_matrix_apply_bias_correction( self%mesh, self%GCM_cold, self%GCM_bias_T2m, self%GCM_bias_Precip)

    ! Get reference absorbed insolation for the GCM snapshots
    call initialise_matrix_calc_absorbed_insolation( self%mesh, self%GCM_warm, self%region_name(), self%ice, geom)
    call initialise_matrix_calc_absorbed_insolation( self%mesh, self%GCM_cold, self%region_name(), self%ice, geom)

    ! initialise the insolation forcing
    call self%initialise_insolation_forcing()

    ! Initialise applied climate with present-day observations
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12
        self%T2m(     vi,m) = self%PD_obs%T2m_baseline(     vi,m)
        self%Precip(  vi,m) = self%PD_obs%Precip_baseline(  vi,m)
        self%Wind_LR( vi,m) = self%PD_obs%Wind_LR( vi,m)
        self%Wind_DU( vi,m) = self%PD_obs%Wind_DU( vi,m)
      end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine climate_matrix_initialise

  subroutine climate_model_matrix_run(self, geom, SMB, forcing, time)
    ! In/output variables:
    class(type_climate_model_matrix),       intent(inout) :: self
    class(atype_ice_geometry_model_data),   intent(in   ) :: geom
    class(atype_SMB_model),                 intent(in)    :: SMB
    type(type_global_forcing),              intent(in)    :: forcing
    real(dp),                               intent(in)    :: time
    

    ! Local variables:
    character(LEN=256), parameter                      :: routine_name = 'climate_model_matrix_run'
    integer                                            :: vi ,m

    ! Add routine to path
    call init_routine( routine_name)

    !IF (par%primary)  WRITE(*,"(A)") '      Running climate matrix model...'

    ! Update insolation forcing at model time
    call self%get_insolation_at_time(time)

    ! moved to global_forcings_main
    !CALL update_CO2_at_model_time( time, forcing)

    ! Use the (CO2 + absorbed insolation)-based interpolation scheme for temperature
    select type (SMB)
    class default
      call crash('climate matrix can only be run with IMAU-ITM or ITM_v2 as the SMB model')
    class is (type_SMB_model_IMAU_ITM)
      call self%run_climate_model_matrix_temperature( SMB, forcing)
    class is (type_SMB_model_ITM_v2)
      call self%run_climate_model_matrix_temperature( SMB, forcing)
    end select

    ! Use the (CO2 + ice-sheet geometry)-based interpolation scheme for precipitation
    call self%run_climate_model_matrix_precipitation(geom, forcing)

    ! == Safety checks from UFE1.x
    ! ================
#if (DO_ASSERTIONS)
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12
        call assert( self%T2m( vi,m) >= 150._dp, 'excessively low temperatures (<150K) detected!')
        call assert( self%T2m( vi,m) >= 0._dp, 'negative temperatures (<0K) detected!')
        call assert( self%T2m( vi,m) == self%T2m( vi,m), 'NaN temperatures  detected!')
        call assert( self%Precip( vi,m) > 0._dp, 'zero/negative precipitation detected!')
        call assert( self%Precip( vi,m) == self%Precip( vi,m), 'NaN precipitation detected!')
      end do
    end do
    call sync
#endif

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine climate_model_matrix_run
  
  subroutine climate_matrix_model_remap(self, mesh_new)
    ! In/out variables
    class(type_climate_model_matrix),     intent(inout) :: self
    type(type_mesh), target,              intent(in   ) :: mesh_new

    ! Local variables:
    character(LEN=256), parameter                         :: routine_name = 'climate_matrix_model_remap'

    ! Add routine to path
    call init_routine( routine_name)

    if (par%primary)  WRITE(*,"(A)") '      Remapping climate matrix model data to the new mesh...'

    ! reallocate main variables of GCM snapshots
    call self%PD_obs%remap(mesh_new)
    call self%GCM_PI%remap(mesh_new)
    call self%GCM_warm%remap(mesh_new)
    call self%GCM_cold%remap(mesh_new)

    call self%remap_field( mesh_new, 'GCM_bias_T2m',     self%GCM_bias_T2m)
    call self%remap_field( mesh_new, 'GCM_bias_Precip',  self%GCM_bias_Precip)
    call self%remap_field( mesh_new, 'GCM_bias_Hs',      self%GCM_bias_Hs)
    call self%remap_field( mesh_new, 'GCM_bias_Wind_LR', self%GCM_bias_Wind_LR)
    call self%remap_field( mesh_new, 'GCM_bias_Wind_DU', self%GCM_bias_Wind_DU)
    
    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine climate_matrix_model_remap


  ! ====================================
  ! Private matrix-related routines
  ! ====================================
  subroutine run_climate_model_matrix_temperature(self, geom, SMB, forcing)
    ! The (CO2 + absorbed insolation)-based matrix interpolation for temperature, from Berends et al. (2018)

    ! In/output variables:
    class(type_climate_model_matrix),     intent(inout)   :: self
    class(atype_ice_geometry_model_data), intent(in   )   :: geom
    type(atype_SMB_model),                intent(in)      :: SMB
    type(type_global_forcing),            intent(in)      :: forcing

    ! Local variables:
    character(LEN=256), parameter                      :: routine_name = 'run_climate_model_matrix_temperature'
    integer                                            :: vi ,m
    real(dp)                                           :: CO2, w_CO2
    real(dp), DIMENSION(:    ), allocatable            :: w_tot
    real(dp), DIMENSION(:,:  ), allocatable            :: T_ref_GCM
    real(dp), DIMENSION(:    ), allocatable            :: Hs_GCM, lambda_GCM
    real(dp), parameter                                :: w_cutoff = 0.5_dp        ! Crop weights to [-w_cutoff, 1 + w_cutoff]

    ! Add routine to path
    call init_routine( routine_name)

    ! Allocate shared memory
    allocate( w_tot(        self%mesh%vi1:self%mesh%vi2))
    allocate( T_ref_GCM(    self%mesh%vi1:self%mesh%vi2, 12))
    allocate( Hs_GCM(       self%mesh%vi1:self%mesh%vi2))
    allocate( lambda_GCM(   self%mesh%vi1:self%mesh%vi2))

    !IF (par%primary)  WRITE(*,"(A)") '   Running climate matrix temperature model...'

    ! Find CO2 interpolation weight (use either prescribed or modelled CO2)
    ! =====================================================================

    select case (C%choice_matrix_forcing)

      case default
        call crash('unknown choice_forcing_method"' // TRIM(C%choice_matrix_forcing) // '"!')
      case ('CO2_direct')
        CO2 = forcing%CO2_obs
      case ('d18O_inverse_CO2')
        call crash('d18O_inverse_CO2 not implemented yet!')
      case ('d18O_inverse_dT_glob')
        call crash('must only be called with the correct forcing method, check your code!')
    end select
    call sync

    ! If CO2 ~= warm snap -> weight is 1. If ~= cold snap -> weight is 0.
    ! Otherwise interpolate. Berends et al., 2018 - Eq. 1
    w_CO2 = MAX( -w_cutoff, MIN( 1._dp + w_cutoff, (CO2 - C%climate_matrix_low_CO2_level) / &
                               (C%climate_matrix_high_CO2_level - C%climate_matrix_low_CO2_level) ))

    ! Find the interpolation weights based on absorbed insolation
    ! ===========================================================

    ! Calculate modelled absorbed insolation
    self%I_abs( self%mesh%vi1:self%mesh%vi2) = 0._dp
    call sync
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12
        ! Calculate modelled absorbed insolation. Berends et al., 2018 - Eq. 2
        self%I_abs( vi) = self%I_abs( vi) + self%Q_TOA( vi,m) * (1._dp - SMB%Albedo( vi, m))
      end do
    end do
    call sync

    call self%weighting_fields_matrix_temperature(w_CO2, w_tot)

    !! ==============================================================================================================
    !! In UFE1.x here are two more options, glacial matrix and glacial index
    !! lines 1050 - 1080 in climate_module.f90
    !! ==============================================================================================================

    ! Interpolate between the GCM snapshots
    ! =====================================

    do vi = self%mesh%vi1, self%mesh%vi2

      ! Find matrix-interpolated orography, lapse rate, and temperature
      Hs_GCM( vi     ) = (w_tot( vi) * self%GCM_warm%Hs_baseline( vi    )) + &
                         ((1._dp - w_tot( vi)) * self%GCM_cold%Hs_baseline( vi    ))  ! Berends et al., 2018 - Eq. 8
      lambda_GCM( vi ) = (w_tot( vi) * self%lambda( vi)) + &
                         ((1._dp - w_tot( vi)) * self%GCM_cold%lambda( vi))  ! Not listed in the article, shame on me!
      T_ref_GCM( vi,:) = (w_tot( vi) * self%GCM_warm%T2m_baseline( vi,: )) + &
                         ((1._dp - w_tot( vi)) * self%GCM_cold%T2m_baseline( vi,: ))  ! Berends et al., 2018 - Eq. 6

      ! Adapt temperature to model orography using matrix-derived lapse-rate
      do m = 1, 12
        self%T2m( vi,m) = T_ref_GCM( vi, m) - lambda_GCM( vi) * (geom%Hs( vi) - Hs_GCM( vi))  ! Berends et al., 2018 - Eq. 11
      end do

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine run_climate_model_matrix_temperature
  
  subroutine run_climate_model_matrix_precipitation( self, geom, forcing)
    ! The (CO2 + ice geometry)-based matrix interpolation for precipitation, from Berends et al. (2018)
    ! For NAM and EAS, this is based on local ice geometry and uses the Roe&Lindzen precipitation model for downscaling.
    ! For GRL and ANT, this is based on total ice volume,  and uses the simple CC   precipitation model for downscaling.
    ! The rationale for this difference is that glacial-interglacial differences in ice geometry are much more
    ! dramatic in NAM and EAS than they are in GRL and ANT.

    ! In/output variables:
    class(type_climate_model_matrix),     intent(inout) :: self
    class(atype_ice_geometry_model_data), intent(in   ) :: geom
    type(type_global_forcing),            intent(in)    :: forcing

    ! Local variables:
    character(len=256), parameter                      :: routine_name = 'run_climate_model_matrix_precipitation'
    integer                                            :: vi, m
    real(dp), dimension(:), allocatable                :: w_warm,  w_cold
    real(dp)                                           :: w_tot
    real(dp), dimension(:,:), allocatable              :: T_ref_GCM, P_ref_GCM
    real(dp), dimension(:),   allocatable              :: Hs_GCM

    real(dp), parameter                                :: w_cutoff = 0.25_dp        ! Crop weights to [-w_cutoff, 1 + w_cutoff]

    ! Add routine to path
    call init_routine( routine_name)

    ! Allocate shared memory
    allocate( w_warm(    self%mesh%vi1:self%mesh%vi2))
    allocate( w_cold(    self%mesh%vi1:self%mesh%vi2))
    allocate( T_ref_GCM( self%mesh%vi1:self%mesh%vi2, 12))
    allocate( P_ref_GCM( self%mesh%vi1:self%mesh%vi2, 12))
    allocate( Hs_GCM(    self%mesh%vi1:self%mesh%vi2))

    !IF (par%primary)  WRITE(*,"(A)") '   Running climate matrix precipitation model...'

    ! Calculate interpolation weights based on ice geometry
    ! =====================================================
    ! First calculate the total ice volume term (second term in the equation)
    w_tot = MAX(-w_cutoff, MIN(1._dp + w_cutoff, &
      (SUM( geom%Hs( self%mesh%vi1:self%mesh%vi2)) - SUM( self%GCM_warm%Hs_baseline( self%mesh%vi1:self%mesh%vi2))) / &
      (SUM( self%GCM_cold%Hs_baseline( self%mesh%vi1:self%mesh%vi2)) - SUM( self%GCM_warm%Hs_baseline( self%mesh%vi1:self%mesh%vi2))) ))

    call self%weighting_fields_matrix_precipitation( geom, forcing, w_tot, w_warm, w_cold)

    ! Interpolate the GCM snapshots
    ! =============================

    do vi = self%mesh%vi1, self%mesh%vi2

      T_ref_GCM( vi,:) =      (w_warm( vi) *     self%GCM_warm%T2m_baseline(    vi,: )) + &
                              (w_cold( vi) *     self%GCM_cold%T2m_baseline(    vi,: ))   ! Berends et al., 2018 - Eq. 6

      P_ref_GCM( vi,:) = EXP( (w_warm( vi) * LOG(self%GCM_warm%Precip_baseline( vi,:))) + &
                              (w_cold( vi) * LOG(self%GCM_cold%Precip_baseline( vi,:)))) ! Berends et al., 2018 - Eq. 7

      Hs_GCM(    vi  ) =      (w_warm( vi) *     self%GCM_warm%Hs_baseline(     vi   )) + &
                              (w_cold( vi) *     self%GCM_cold%Hs_baseline(     vi   ))   ! Berends et al., 2018 - Eq. 8
    end do

    ! Downscale precipitation from the coarse-resolution reference
    ! GCM orography to the fine-resolution ice-model orography
    ! ========================================================

    if (self%region_name() == 'NAM' .OR. self%region_name() == 'EAS') then
      ! Use the Roe&Lindzen precipitation model to do this; Berends et al., 2018, Eqs. A3-A7
      call adapt_precip_Roe( self%mesh, Hs_GCM,   T_ref_GCM  , self%PD_obs%Wind_LR, self%PD_obs%Wind_DU, P_ref_GCM, &
                                   geom%Hs( self%mesh%vi1:self%mesh%vi2), self%T2m, self%PD_obs%Wind_LR, self%PD_obs%Wind_DU, self%Precip)
    elseif (self%region_name() == 'GRL' .OR. self%region_name() == 'ANT') then
      ! Use a simpler temperature-based correction; Berends et al., 2018, Eq. 14
      call adapt_precip_CC( self%mesh, geom%Hs( self%mesh%vi1:self%mesh%vi2), Hs_GCM, T_ref_GCM, P_ref_GCM, self%Precip, self%region_name)
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine run_climate_model_matrix_precipitation

  subroutine weighting_fields_matrix_temperature( self, w_CO2, w_tot)
    ! In/output variables:
    class(type_climate_model_matrix),                 intent(inout) :: self
    real(dp),                                         intent(in)    :: w_CO2
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(out)   :: w_tot

    ! Local variables:
    character(LEN=256), parameter                      :: routine_name = 'weighting_fields_matrix_temperature'
    integer                                            :: vi ,m
    real(dp), DIMENSION(:    ), allocatable            :: w_ins,  w_ins_smooth,  w_ice
    real(dp)                                           :: w_ins_av, w_ins_denominator
    real(dp), parameter                                :: w_cutoff = 0.5_dp        ! Crop weights to [-w_cutoff, 1 + w_cutoff]

    ! Add routine to path
    call init_routine( routine_name)

    ! Allocate shared memory
    allocate( w_ins(        self%mesh%vi1:self%mesh%vi2))
    allocate( w_ins_smooth( self%mesh%vi1:self%mesh%vi2))
    allocate( w_ice(        self%mesh%vi1:self%mesh%vi2))

    ! Calculate "direct" weighting field
    ! Berends et al., 2018 - Eq. 3

    do vi = self%mesh%vi1, self%mesh%vi2
      ! If absorbed insolation ~= warm snap -> weight is 1.
      ! If ~= cold snap -> weight is 0. Otherwise interpolate
      w_ins_denominator = self%GCM_warm%I_abs( vi) - self%GCM_cold%I_abs( vi)
      if (abs(w_ins_denominator) > 1.0e-10_dp) then
        w_ins( vi) = MAX( -w_cutoff, MIN( 1._dp + w_cutoff, &
                        ( self%I_abs( vi) - self%GCM_cold%I_abs( vi)) / &
                        ( self%GCM_warm%I_abs( vi) - self%GCM_cold%I_abs( vi)) ))
      else
      ! If all the inputs are working, this should not be triggered
        call crash('absorbed insolation in warm and cold snap are equal - causing a division by zero')
      end if

    end do
    call sync

    w_ins_av      = MAX( -w_cutoff, MIN( 1._dp + w_cutoff, (SUM( self%I_abs         )      - SUM( self%GCM_cold%I_abs)     ) / &
                                                           (SUM( self%GCM_warm%I_abs)      - SUM( self%GCM_cold%I_abs)     ) ))
    ! Smooth the weighting field
    w_ins_smooth( self%mesh%vi1:self%mesh%vi2) = w_ins( self%mesh%vi1:self%mesh%vi2)

    call smooth_Gaussian( self%mesh, self%grid, C%output_dir, w_ins_smooth, 200000._dp)

    ! Combine unsmoothed, smoothed, and regional average weighting fields (Berends et al., 2018, Eq. 4)
    if (self%region_name() == 'NAM' .OR. self%region_name() == 'EAS') then
      w_ice( self%mesh%vi1:self%mesh%vi2) = (1._dp * w_ins(        self%mesh%vi1:self%mesh%vi2) + &
                                   3._dp * w_ins_smooth( self%mesh%vi1:self%mesh%vi2) + &
                                   3._dp * w_ins_av) / 7._dp
    elseif (self%region_name() == 'GRL' .OR. self%region_name() == 'ANT') then
      ! Use only the regional (averaged) and smoothed weights
      w_ice( self%mesh%vi1:self%mesh%vi2) = (1._dp * w_ins_smooth( self%mesh%vi1:self%mesh%vi2) + &
                                   6._dp * w_ins_av) / 7._dp
    end if

    ! Combine interpolation weights from absorbed insolation and CO2 into the final weights fields
    ! Berends et al., 2018 - Eqs. 5, 9 with weights 0.5 for NAM & EAS, and 0.75 for ANT
    ! Generalised: "switch" between matrix method and glacial index method by altering C%climate_matrix_CO2vsice_<region>
    if         (self%region_name() == 'NAM') then
      w_tot( self%mesh%vi1:self%mesh%vi2) = (C%climate_matrix_CO2vsice_NAM * w_CO2) + ((1._dp - C%climate_matrix_CO2vsice_NAM) * w_ice( self%mesh%vi1:self%mesh%vi2))
    elseif     (self%region_name() == 'EAS') then
      w_tot( self%mesh%vi1:self%mesh%vi2) = (C%climate_matrix_CO2vsice_EAS * w_CO2) + ((1._dp - C%climate_matrix_CO2vsice_EAS) * w_ice( self%mesh%vi1:self%mesh%vi2))
    elseif     (self%region_name() == 'GRL') then
      w_tot( self%mesh%vi1:self%mesh%vi2) = (C%climate_matrix_CO2vsice_GRL * w_CO2) + ((1._dp - C%climate_matrix_CO2vsice_GRL) * w_ice( self%mesh%vi1:self%mesh%vi2))
    elseif     (self%region_name() == 'ANT') then
      w_tot( self%mesh%vi1:self%mesh%vi2) = (C%climate_matrix_CO2vsice_ANT * w_CO2) + ((1._dp - C%climate_matrix_CO2vsice_ANT) * w_ice( self%mesh%vi1:self%mesh%vi2))
    end if

    ! If a glacial index is used, weight will depend only on CO2
    !IF (C%climate_matrix_switch_glacial_index) THEN
    !  w_tot = w_CO2
    !END IF

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine weighting_fields_matrix_temperature

  subroutine weighting_fields_matrix_precipitation( self, geom, forcing, w_tot, w_warm, w_cold)
    ! In/output variables
    class(type_climate_model_matrix),        intent(inout) :: self
    class(atype_ice_geometry_model_data),    intent(in   ) :: geom
    type(type_global_forcing),               intent(in)    :: forcing
    real(dp),                                intent(inout) :: w_tot
    real(dp), dimension(mesh%vi1:mesh%vi2),  intent(out)   :: w_warm, w_cold

    ! Local variables:
    character(LEN=256), parameter                          :: routine_name = 'weighting_fields_matrix_precipitation'
    integer                                                :: vi, m
    real(dp), parameter                                    :: w_cutoff = 0.25_dp        ! Crop weights to [-w_cutoff, 1 + w_cutoff]

    ! Add routine to path
    call init_routine( routine_name)

    select case (self%region_name())

    case ('NAM' , 'EAS')
      ! Combine total + local ice thicness; Berends et al., 2018, Eq. 12

      ! Then the local ice thickness term
      do vi = self%mesh%vi1, self%mesh%vi2

        if (self%GCM_warm%Hs_baseline( vi) < self%GCM_PI%Hs_baseline( vi) + 50._dp) then
          if (self%GCM_cold%Hs_baseline( vi) < self%GCM_PI%Hs_baseline( vi) + 50._dp) then
            ! No ice in any GCM state. Use only total ice volume.
            w_cold( vi) = MAX(-w_cutoff, MIN(1._dp + w_cutoff, w_tot ))
            w_warm( vi) = 1._dp - w_cold( vi)
          else
            ! No ice in warm climate, ice in cold climate. Linear inter- / extrapolation.
            w_cold( vi) = MAX(-w_cutoff, MIN(1._dp + w_cutoff, ((geom%Hs( vi) - self%GCM_PI%Hs_baseline( vi)) / (self%GCM_cold%Hs_baseline( vi) - self%GCM_PI%Hs_baseline( vi))) * w_tot ))
            w_warm( vi)  = 1._dp - w_cold( vi)
          end if
        else
          ! Ice in both GCM states.  Linear inter- / extrapolation
          w_cold( vi) = MAX(-w_cutoff, MIN(1._dp + w_cutoff, ((geom%Hs( vi) - self%GCM_PI%Hs_baseline( vi)) / (self%GCM_cold%Hs_baseline( vi) - self%GCM_PI%Hs_baseline( vi))) * w_tot ))
          w_warm( vi)  = 1._dp - w_cold( vi)
        end if

      end do

      w_cold( self%mesh%vi1:self%mesh%vi2) = w_cold( self%mesh%vi1:self%mesh%vi2) * w_tot

      ! Smooth the weighting field
      call smooth_Gaussian( self%mesh, self%grid, C%output_dir, w_cold, 200000._dp)

      w_warm( self%mesh%vi1:self%mesh%vi2) = 1._dp - w_cold( self%mesh%vi1:self%mesh%vi2)

    case ('GRL' , 'ANT')
      ! Use only total ice volume and CO2; Berends et al., 2018, Eq. 13

      w_cold( self%mesh%vi1:self%mesh%vi2) = w_tot
      w_warm( self%mesh%vi1:self%mesh%vi2) = 1._dp - w_cold( self%mesh%vi1:self%mesh%vi2)

    end select

    if (C%climate_matrix_switch_glacial_index_precip) then ! If a glacial index is used for the precipitation forcing, it will only depend on CO2
      w_tot = 1._dp - (MAX( -w_cutoff, MIN( 1._dp + w_cutoff, (forcing%CO2_obs - C%climate_matrix_low_CO2_level) &
              / (C%climate_matrix_high_CO2_level - C%climate_matrix_low_CO2_level) )) )
      w_cold( self%mesh%vi1:self%mesh%vi2) = w_tot
      w_warm( self%mesh%vi1:self%mesh%vi2) = 1._dp - w_cold( self%mesh%vi1:self%mesh%vi2)
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine weighting_fields_matrix_precipitation


  subroutine initialise_matrix_calc_GCM_bias( self)
    ! Calculate the GCM bias in temperature and precipitation
    !
    ! Account for the fact that the GCM PI snapshot has a lower resolution, and therefore
    ! a different surface elevation than the PD observed climatology!

    ! In/output variables:
    class(type_climate_model_matrix),      intent(inout) :: self

    ! Local variables:
    character(LEN=256), parameter                             :: routine_name = 'initialise_matrix_calc_GCM_bias'
    integer                                                   :: vi,m
    real(dp)                                                  :: T2m_SL_GCM, T2m_SL_obs

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate bias
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12

        ! Scale modelled and observed temperature to sea level using a constant lapse rate
        T2m_SL_GCM = self%GCM_PI%T2m_baseline( vi,m) + self%GCM_PI%Hs_baseline( vi) * C%climate_matrix_constant_lapserate
        T2m_SL_obs = self%PD_obs%T2m_baseline( vi,m) + self%PD_obs%Hs_baseline( vi) * C%climate_matrix_constant_lapserate

        ! Calculate bias
        self%GCM_bias_T2m(    vi,m) = T2m_SL_GCM                 - T2m_SL_obs
        self%GCM_bias_Precip( vi,m) = self%GCM_PI%Precip_baseline( vi,m) / self%PD_obs%Precip_baseline( vi,m)

      end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_matrix_calc_GCM_bias
  
  subroutine initialise_matrix_apply_bias_correction( mesh, snapshot, bias_T2m, bias_Precip)
    ! Apply a bias correction to this (GCM) snapshot

    ! In/output variables:
    type(type_mesh),                            intent(in)    :: mesh
    class(type_climate_model_snapshot),         intent(inout) :: snapshot
    real(dp), dimension(mesh%vi1:mesh%vi2, 12), intent(in)    :: bias_T2m
    real(dp), dimension(mesh%vi1:mesh%vi2, 12), intent(in)    :: bias_Precip

    ! Local variables:
    character(LEN=256), parameter                       :: routine_name = 'initialise_matrix_apply_bias_correction'
    integer                                             :: vi,m

    ! Add routine to path
    call init_routine( routine_name)

    ! Apply bias correction
    do vi = mesh%vi1, mesh%vi2
      do m = 1, 12
        snapshot%T2m_baseline(    vi,m) = snapshot%T2m_baseline(    vi,m) - bias_T2m(    vi,m)
        snapshot%Precip_baseline( vi,m) = snapshot%Precip_baseline( vi,m) / bias_Precip( vi,m)
      end do
    end do
    call sync

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_matrix_apply_bias_correction
  
  subroutine initialise_matrix_calc_spatially_variable_lapserate( self)
    ! Calculate the spatially variable lapse-rate (for non-PI GCM climates; see Berends et al., 2018)
    ! Only meaningful for climates where there is ice (LGM, M2_Medium, M2_Large),
    ! and only intended for North America and Eurasia

    ! In/output variables:
    class(type_climate_model_matrix),      intent(inout) :: self

    ! Local variables:
    character(LEN=256), parameter                       :: routine_name = 'initialise_matrix_calc_spatially_variable_lapserate'
    integer                                             :: vi,m
    integer,  DIMENSION(:    ), allocatable             :: mask_calc_lambda
    real(dp)                                            :: dT_mean_nonice
    real(dp)                                            :: lambda_mean_ice

    ! Add routine to path
    call init_routine( routine_name)

    ! Allocate shared memory
    allocate( mask_calc_lambda( self%mesh%vi1:self%mesh%vi2))

    ! Determine where the variable lapse rate should be calculated
    ! (i.e. where has the surface elevation increased substantially)
    ! ==============================================================

    do vi = self%mesh%vi1, self%mesh%vi2

      if (self%Hs( vi) > self%GCM_PI%Hs_baseline( vi) + 100._dp) then
        mask_calc_lambda( vi) = 1
      else
        mask_calc_lambda( vi) = 0
      end if

    end do

    ! Calculate the regional average temperature change outside of the ice sheet
    call self%calc_regional_avrg_temperature_outside_icesheet(mask_calc_lambda, dT_mean_nonice)
    ! Calculate the lapse rate over the ice itself
    call self%calc_lapse_rate_over_ice(dT_mean_nonice, mask_calc_lambda, lambda_mean_ice)

    ! Apply mean lapse-rate over ice to the rest of the region
    ! ========================================================

    do vi = self%mesh%vi1, self%mesh%vi2
      if (mask_calc_lambda( vi) == 0) self%lambda( vi) = lambda_mean_ice
    end do

    ! Smooth the lapse rate field with a 160 km Gaussian filter
    call smooth_Gaussian( self%mesh, self%grid_smooth, C%output_dir, self%lambda, 160000._dp) ! TODO: grid or grid_smooth?

    ! Normalise the entire region to a mean lapse rate of 8 K /km
    self%lambda( self%mesh%vi1:self%mesh%vi2) = self%lambda( self%mesh%vi1:self%mesh%vi2) * (C%climate_matrix_constant_lapserate / lambda_mean_ice)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_matrix_calc_spatially_variable_lapserate

  subroutine calc_regional_avrg_temperature_outside_icesheet(self, mask_calc_lambda, dT_mean_nonice)
    ! In/output variables:
    class(type_climate_model_matrix),                intent(inout) :: self
    integer, dimension(self%mesh%vi1:self%mesh%vi2), intent(in)    :: mask_calc_lambda
    real(dp),                                        intent(out)   :: dT_mean_nonice

    ! Local variables:
    character(LEN=256), parameter                        :: routine_name = 'calc_regional_avrg_temperature_outside_icesheet'
    integer                                              :: vi,m
    integer                                              :: n_nonice
    integer                                              :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate the regional average temperature change outside of the ice sheet
    dT_mean_nonice = 0._dp
    n_nonice       = 0
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12
        if (mask_calc_lambda( vi) == 0) then
          dT_mean_nonice = dT_mean_nonice + self%T2m( vi,m) - self%GCM_PI%T2m_baseline( vi,m)
          n_nonice = n_nonice + 1
        end if
      end do
    end do

    call MPI_ALLREDUCE( MPI_IN_PLACE, dT_mean_nonice, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( MPI_IN_PLACE, n_nonice,       1, MPI_INTEGER,          MPI_SUM, MPI_COMM_WORLD, ierr)

    dT_mean_nonice = dT_mean_nonice / real(n_nonice,dp)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_regional_avrg_temperature_outside_icesheet
  
  subroutine calc_lapse_rate_over_ice(self, dT_mean_nonice, mask_calc_lambda, lambda_mean_ice)
    ! In/output variables:
    class(type_climate_model_matrix),                intent(inout) :: self
    real(dp),                                        intent(in)    :: dT_mean_nonice
    integer, dimension(self%mesh%vi1:self%mesh%vi2), intent(in)    :: mask_calc_lambda
    real(dp),                                        intent(out)   :: lambda_mean_ice

    ! Local variables:
    character(LEN=256), parameter                        :: routine_name = 'calc_lapse_rate_over_ice'
    integer                                              :: vi,m
    integer                                              :: n_ice
    integer                                              :: ierr
    real(dp), parameter                                  :: lambda_min = 0.002_dp
    real(dp), parameter                                  :: lambda_max = 0.05_dp

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate the lapse rate over the ice itself

    lambda_mean_ice = 0._dp
    n_ice           = 0

    do vi = self%mesh%vi1, self%mesh%vi2

      if (mask_calc_lambda( vi) == 1) then

        do m = 1, 12
          ! Berends et al., 2018 - Eq. 10
          self%lambda( vi) = self%lambda( vi) + 1/12._dp * MAX(lambda_min, MIN(lambda_max, &
            -(self%T2m( vi,m) - (self%GCM_PI%T2m_baseline( vi,m) + dT_mean_nonice)) / (self%Hs( vi) - self%GCM_PI%Hs_baseline( vi))))
        end do

        lambda_mean_ice = lambda_mean_ice + self%lambda( vi)
        n_ice = n_ice + 1

      end if

    end do

    call MPI_ALLREDUCE( MPI_IN_PLACE, lambda_mean_ice, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( MPI_IN_PLACE, n_ice,           1, MPI_INTEGER,          MPI_SUM, MPI_COMM_WORLD, ierr)

    lambda_mean_ice = lambda_mean_ice / n_ice

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_lapse_rate_over_ice

  subroutine initialise_matrix_calc_absorbed_insolation( self, snapshot, ice, geom)
    ! Calculate the yearly absorbed insolation for this (regional) GCM snapshot, to be used in the matrix interpolation

    ! In/output variables:
    class(type_climate_model_matrix),     intent(inout) :: self
    class(type_climate_model_snapshot),   intent(inout) :: snapshot
    class(atype_ice_model_data),          intent(in)    :: ice
    class(atype_ice_geometry_model_data), intent(in   ) :: geom

    ! Local variables:
    character(LEN=256), parameter         :: routine_name = 'initialise_matrix_calc_absorbed_insolation'
    integer                               :: vi,m,i
    class(atype_ice_model_data),   target :: ice_dummy
    class(type_climate_model_snapshot), target :: climate_dummy
    type(type_reference_geometry), target :: refgeo_init_dummy, refgeo_PD_dummy
    type(type_xy_grid)        ,    target :: grid_dummy
    class(atype_SMB_model)                :: SMB_dummy
    character(LEN=256)                    :: choice_SMB_IMAUITM_init_firn_dummy

    ! Add routine to path
    call init_routine( routine_name)
    

    ! Create temporary "dummy" climate, ice & SMB data structures,
    ! so we can run the SMB model and determine the reference albedo field
    ! ====================================================================

    ! Climate
    ! =======

    ! Allocate shared memory
    allocate( climate_dummy%T2m(    mesh%vi1:mesh%vi2, 12))
    allocate( climate_dummy%Precip( mesh%vi1:mesh%vi2, 12))
    allocate( climate_dummy%Q_TOA(  mesh%vi1:mesh%vi2, 12))

    ! Copy climate fields
    climate_dummy%T2m(    mesh%vi1:mesh%vi2,:) = snapshot%T2m(    mesh%vi1:mesh%vi2,:)
    climate_dummy%Precip( mesh%vi1:mesh%vi2,:) = snapshot%Precip( mesh%vi1:mesh%vi2,:)
    ! is needed to allocate it as climate%snapshot_deprecated because is used in that way later on SMB-ITM
    climate_dummy%Q_TOA(  mesh%vi1:mesh%vi2,:) = snapshot%Q_TOA(  mesh%vi1:mesh%vi2,:)

    ! Ice
    ! ===

    allocate( ice_dummy%geom)
    call ice_dummy%geom%allocate( region_name, mesh)
    allocate( ice_dummy%mask_noice(        mesh%vi1:mesh%vi2))

    ! Fill in masks for the SMB model
    do vi = self%mesh%vi1, self%mesh%vi2
      ! In IMAU-ICE SMB it uses region%mask_noice in UFE2 is ice%mask_noice, I will keep the masks from above for ice_dummy
      ! and make ice_dummy%mask_noice = ice%mask_noice to run the SMB using the dummy, following IMAU-ICE code..
      ice_dummy%mask_noice( vi) = ice%mask_noice( vi)
      ice_dummy%geom%Hi( vi) = geom%Hi( vi)
      ice_dummy%geom%Hb( vi) = geom%Hb( vi)

      if (snapshot%Hs_baseline( vi) == MINVAL(snapshot%Hs_baseline)) then
        ice_dummy%geom%mask_icefree_ocean( vi) = .true.
      else
        ice_dummy%geom%mask_icefree_ocean( vi) = .false.
      end if

      ! this IF is like (climate%Mask_ice( vi) > .3_dp) in Ufe1.x
      if (snapshot%Hs_baseline( vi) > 100._dp .AND. SUM(snapshot%T2m_baseline( vi,:)) / 12._dp < 0._dp) then
        ice_dummy%geom%mask_grounded_ice(   vi) = .true.
      else
        ice_dummy%geom%mask_grounded_ice(   vi) = .false.
      end if

      ! mask_shelf is used in the SMB model only to find open ocean; since mask_ocean
      ! in this case already marks only open ocean, no need to look for shelves
      ice_dummy%geom%mask_floating_ice( vi) = .false.

    end do

    ! SMB
    ! ===
    call SMB_dummy%allocate( region_name, mesh)
    call SMB_dummy%initialise( ice_dummy%geom, refgeo_init_dummy, refgeo_PD_dummy)

    ! Initialisation choice
    ! TODO: does it make sense to keep this?
    if     (region_name == 'NAM') then
      choice_SMB_IMAUITM_init_firn_dummy = C%choice_SMB_IMAUITM_init_firn_NAM
    elseif (region_name == 'EAS') then
      choice_SMB_IMAUITM_init_firn_dummy = C%choice_SMB_IMAUITM_init_firn_EAS
    elseif (region_name == 'GRL') then
      choice_SMB_IMAUITM_init_firn_dummy = C%choice_SMB_IMAUITM_init_firn_GRL
    elseif (region_name == 'ANT') then
      choice_SMB_IMAUITM_init_firn_dummy = C%choice_SMB_IMAUITM_init_firn_ANT
    end if

    if     (choice_SMB_IMAUITM_init_firn_dummy == 'uniform') then
      ! do nothing
    else
      call crash('climate matrix only implemented with uniform init firn"' // TRIM( choice_SMB_IMAUITM_init_firn_dummy) // '"!')
    end if

    ! Run the SMB model for 10 years for this particular climate
    ! (experimentally determined to be long enough to converge)
    do i = 1, 10
      call SMB_dummy%run( C%start_time_of_run, ice_dummy, ice_dummy%geom, climate_dummy, grid_dummy)
    end do

    ! Calculate yearly total absorbed insolation
    snapshot%I_abs( self%mesh%vi1:self%mesh%vi2) = 0._dp
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12
        snapshot%I_abs( vi) = snapshot%I_abs( vi) + snapshot%Q_TOA( vi,m) * (1._dp - SMB_dummy%Albedo( vi,m))
      end do
    end do

    ! Clean up after yourself
    call ice_dummy%geom%deallocate()
    call SMB_dummy%deallocate()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_matrix_calc_absorbed_insolation


  ! ==================================================
  ! Insolation
  ! ==================================================
  subroutine initialise_insolation_forcing(self)
    ! initialise the insolation series in the forcing structure

    ! In/output variables:
    class(type_climate_model_matrix),     intent(inout) :: self

    ! Local variables:
    character(len=256), parameter                    :: routine_name = 'initialise_insolation_forcing'
    character(len=256)                               :: str
    integer                                          :: ncid
    real(dp)                                         :: closest_t0

    ! Add routine to path
    call init_routine( routine_name)

    if     (C%choice_insolation_forcing == 'none') then
      ! No insolation included, likely because we're running an idealised-geometry experiment
    elseif (C%choice_insolation_forcing == 'static' .or. &
            C%choice_insolation_forcing == 'realistic') then

      ! Initialise insolation
      ! The times at which we have insolation fields from Laskar, between which we'll interpolate
      ! to find the insolation at model time (assuming that t0 <= model_time <= t1)
      if (par%primary)   write(0,*) ' initialising insolation data from ', trim(C%filename_insolation), '...'

      ! Memory allocation
      allocate(self%ins_t0)
      allocate(self%ins_t1)
      allocate(self%ins_ti0)
      allocate(self%ins_ti1)
      allocate(self%ins_nlat)
      allocate(self%ins_nlon)
      allocate(self%Albedo    (self%mesh%vi1:self%mesh%vi2,12)) ! TODO: do we need to allocate this here?
      allocate(self%I_abs     (self%mesh%vi1:self%mesh%vi2))    ! TODO: do we need to allocate this here?
      allocate(self%ins_lat   (self%ins_nlat))
      self%ins_t0     = C%start_time_of_run
      self%ins_t1     = C%start_time_of_run
      self%ins_nlat   = 181
      self%ins_nlon   = 360
      self%ins_lat    = 0._dp
      self%ins_Q_TOA0 = 0._dp
      self%ins_Q_TOA1 = 0._dp
      self%Q_TOA      = 0._dp

      ! find the closest timeframe to the start of the run
      call read_field_from_file_0D( C%filename_insolation, field_name_options_time, closest_t0, time_to_read = C%start_time_of_run)

      if (C%start_time_of_run >= closest_t0) then
        if (par%primary) WRITE(0,*) '     start time is after ins_t0, reading one step further for ins_t1...'
        self%ins_t0 = closest_t0
        call read_field_from_file_0D( C%filename_insolation, field_name_options_time, self%ins_t1, time_to_read = C%start_time_of_run+1000._dp)
      else
        ! otherwise we read one record before for t1
        if (par%primary) WRITE(0,*) '     start time is before closest ins_t0, reading one step earlier for t0, and using that one for t1...'
        call read_field_from_file_0D( C%filename_insolation, field_name_options_time, self%ins_t0, time_to_read = C%start_time_of_run-1000._dp)
        self%ins_t1 = closest_t0
      end if

      ! Read the fields at ins_t0
      call read_field_from_file_2D_monthly( C%filename_insolation, field_name_options_insolation, self%mesh, C%output_dir, self%ins_Q_TOA0, time_to_read = self%ins_t0)
      ! Read the fields at ins_t1
      call read_field_from_file_2D_monthly( C%filename_insolation, field_name_options_insolation, self%mesh, C%output_dir, self%ins_Q_TOA1, time_to_read = self%ins_t1)

    else
      call crash('unknown choice_insolation_forcing "' // TRIM( C%choice_insolation_forcing) // '"!')
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_insolation_forcing

  subroutine get_insolation_at_time(self, time)
    ! Get monthly insolation at time t on the regional grid

    ! In/output variables:
    class(type_climate_model_matrix), intent(inout) :: self
    real(dp),                         intent(in)    :: time

    ! Local variables:
    character(len=256), parameter                    :: routine_name = 'get_insolation_at_time'
    real(dp)                                         :: time_applied
    integer                                          :: vi,m
    real(dp)                                         :: wt0, wt1

    ! Add routine to path
    call init_routine( routine_name)

    time_applied = 0._dp

    ! Safety
    if     (C%choice_insolation_forcing == 'none') then
      call crash('insolation should not be used when choice_insolation_forcing = "none"!')
    elseif (C%choice_insolation_forcing == 'static') then
      time_applied = C%static_insolation_time
    elseif (C%choice_insolation_forcing == 'realistic') then
      time_applied = time
    else
      call crash('unknown choice_insolation_forcing "' // trim( C%choice_insolation_forcing) // '"!')
    end if

    ! Check if the requested time is enveloped by the two timeframes;
    ! if not, read the two relevant timeframes from the NetCDF file
    if (time_applied < self%ins_t0 .or. time_applied > self%ins_t1) then
      if (par%primary)  write(0,*) '   Model time is out of the current insolation timeframes. Updating timeframes...'
      call self%update_insolation_timeframes_from_file(time_applied)
    end if

    ! Calculate timeframe interpolation weights (plus safety checks for when the extend beyond the record)
    if (self%ins_t1 == self%ins_t0) then
      wt0 = 0._dp
      wt1 = 1._dp
    else
      if (time_applied > self%ins_t1) then
        wt0 = 0._dp
      elseif (time_applied < self%ins_t0) then
        wt0 = 1._dp
      else
        wt0 = (self%ins_t1 - time_applied) / (self%ins_t1 - self%ins_t0)
      end if
      wt1 = 1._dp - wt0
    end if

    ! Interpolate the two timeframes
    do vi = self%mesh%vi1, self%mesh%vi2
      do m = 1, 12
        self%Q_TOA(vi, m) = wt0 * self%ins_Q_TOA0(vi, m) + wt1 * self%ins_Q_TOA1(vi, m)
      end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine get_insolation_at_time

  subroutine update_insolation_timeframes_from_file(self,time)
    ! Read the NetCDF file containing the insolation forcing data. Only read the time frames enveloping the current
    ! coupling timestep to save on memory usage. Only done by master.

    ! NOTE: assumes time in forcing file is in kyr
    class(type_climate_model_matrix), intent(inout) :: self
    real(dp),                         intent(in)    :: time

    ! Local variables:
    character(len=256), parameter                      :: routine_name = 'update_insolation_timeframes_from_file'
    integer                                            :: ti0, ti1, ncid
    character(len=256)                                 :: str

    ! Add routine to path
    call init_routine( routine_name)

    if     (C%choice_insolation_forcing == 'none') then
      call crash('insolation should not be used when choice_insolation_forcing = "none"!')
    elseif (C%choice_insolation_forcing == 'static' .or. &
            C%choice_insolation_forcing == 'realistic') then

      ! Update insolation
      call read_field_from_file_0D( C%filename_insolation, field_name_options_time, self%ins_t0, time_to_read = time)

      if (time >= self%ins_t0) then
        call read_field_from_file_0D( C%filename_insolation, field_name_options_time, self%ins_t1, time_to_read = time+1000._dp)
      else
        call read_field_from_file_0D( C%filename_insolation, field_name_options_time, self%ins_t1, time_to_read = time)
        call read_field_from_file_0D( C%filename_insolation, field_name_options_time, self%ins_t0, time_to_read = time-1000._dp)
      end if

      call read_field_from_file_2D_monthly( C%filename_insolation, field_name_options_insolation, self%mesh, C%output_dir, self%ins_Q_TOA0, time_to_read = self%ins_t0)
      call read_field_from_file_2D_monthly( C%filename_insolation, field_name_options_insolation, self%mesh, C%output_dir, self%ins_Q_TOA1, time_to_read = self%ins_t1)

      !call warning('insolation timeframes at t = {dp_01} are ins_t0={dp_02} and ins_t1={dp_03}', dp_01 =  time, dp_02 = self%ins_t0, dp_03 = self%%ins_t1)

    else
      call crash('unknown choice_insolation_forcing "' // trim( C%choice_insolation_forcing) // '"!')
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine update_insolation_timeframes_from_file

  function get_climate_model_name( self) result( climate_model_name)
    class(type_climate_model_matrix), intent(in) :: self
    character(len=:), allocatable :: climate_model_name
    climate_model_name = 'type_climate_model_matrix'
  end function get_climate_model_name

end module climate_matrix