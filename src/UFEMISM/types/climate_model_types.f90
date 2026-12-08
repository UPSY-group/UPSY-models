MODULE climate_model_types

  ! The different data types used in the climate modules

! ===== Preamble =====
! ====================

  USE precisions                                             , ONLY: dp
  use ISMIP7_climate, only: type_climate_model_ISMIP7
  use TIPMIP_climate, only: type_climate_model_TIPMIP
  use climate_snapshot_lapse, only: type_climate_model_snapshot_lapse
  use climate_snapshot, only: type_climate_model_snapshot
  use climate_snapshot_plus_uniform_deltaT, only: type_climate_model_snapshot_plus_uniform_deltaT
  use climate_snapshot_plus_transient_deltaT, only: type_climate_model_snapshot_plus_transient_deltaT
  use climate_snapshot_plus_anomalies,        only: type_climate_model_snapshot_plus_anomalies
  use climate_matrix,                         only: type_climate_model_matrix
  IMPLICIT NONE

! ===== Types =====
! =================
  TYPE type_climate_model_snapshot_deprecated
    ! A single climate snapshot

    CHARACTER(LEN=256)                      :: name                          ! 'ERA40', 'HadCM3_PI', etc.

    ! Metadata
    REAL(dp),                   ALLOCATABLE     :: CO2
    REAL(dp),                   ALLOCATABLE     :: orbit_time                    ! The time (in ky ago) for the orbital forcing (Q_TOA can then be read from Laskar data)
    REAL(dp),                   ALLOCATABLE     :: orbit_ecc                     ! Orbital parameters
    REAL(dp),                   ALLOCATABLE     :: orbit_obl
    REAL(dp),                   ALLOCATABLE     :: orbit_pre
    REAL(dp),                   ALLOCATABLE     :: sealevel
    !INTEGER :: wCO2, worbit_time, worbit_ecc, worbit_obl, worbit_pre, wsealevel

    ! Climate data
    REAL(dp), DIMENSION(:  ), ALLOCATABLE     :: Hs                            ! Orography (m w.r.t. PD sea level)
    INTEGER, DIMENSION(:   ), ALLOCATABLE     :: mask_ice                      ! Climate snapshot ice (1) no_ice (1) mask
    INTEGER, DIMENSION(:   ), ALLOCATABLE     :: mask_ocean                    ! Climate snapshot ocean (1) land (0) mask
    INTEGER, DIMENSION(:   ), ALLOCATABLE     :: mask_shelf                    ! Climate snapshot shelf (1) no shelf (0) mask
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: T2m                           ! Monthly mean 2m air temperature (K)
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Precip                        ! Monthly mean precipitation (m)
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Wind_WE                       ! Monthly mean west-east   wind speed (m/s)
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Wind_SN                       ! Monthly mean south-north wind speed (m/s)
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Wind_LR                       ! Monthly mean wind speed in the x-direction (m/s)
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Wind_DU                       ! Monthly mean wind speed in the y-direction (m/s)
    !INTEGER :: wHs, wmask_ice, wmask_ocean, wmask_shelf, wT2m, wPrecip, wHs_ref, wWind_WE, wWind_SN, wWind_LR, wWind_DU

    ! lapse-rate correction variables for GCM snapshots
    REAL(dp), DIMENSION(:  ), ALLOCATABLE     :: lambda ! Spatially variable (see Berends et al., 2018)
    LOGICAL                                   :: do_lapse_rates     ! whether or not to apply the lapse rates below
    REAL(dp)                                  :: lapse_rate_precip  ! single-value per region (precipitation)
    REAL(dp)                                  :: lapse_rate_temp    ! single-value per region (precipitation)
    REAL(dp)                                  :: precip_CC_correction

    ! Insolation variables
    LOGICAL                                     :: has_insolation          ! whether or not this instance of the climate model needs insolation data
    INTEGER,                    ALLOCATABLE     :: ins_nyears
    INTEGER,                    ALLOCATABLE     :: ins_nlat,ins_nlon
    REAL(dp), DIMENSION(:    ), ALLOCATABLE     :: ins_time
    REAL(dp), DIMENSION(:    ), ALLOCATABLE     :: ins_lat
    REAL(dp),                   ALLOCATABLE     :: ins_t0, ins_t1
    INTEGER,                    ALLOCATABLE     :: ins_ti0,ins_ti1
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE     :: ins_Q_TOA0, ins_Q_TOA1

    ! Reference absorbed insolation (for GCM snapshots), or insolation at model time for the applied climate
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Q_TOA                         ! Monthly mean insolation at the top of the atmosphere (W/m2) (taken from the prescribed insolation solution at orbit_time)
    REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Albedo                        ! Monthly mean surface albedo (calculated using our own SMB scheme for consistency)
    REAL(dp), DIMENSION(:  ), ALLOCATABLE     :: I_abs                         ! Total yearly absorbed insolation, used in the climate matrix for interpolation

  END TYPE type_climate_model_snapshot_deprecated

  ! TYPE type_climate_model_snapshot_plus_unif_dT

  !   TYPE(type_climate_model_snapshot_deprecated)         :: snapshot

  !   ! deltaT
  !   REAL(dp)                                  :: deltaT


  ! END TYPE type_climate_model_snapshot_plus_unif_dT

  ! TYPE type_climate_model_snapshot_plus_transient_dT

  !   TYPE(type_climate_model_snapshot_deprecated)         :: snapshot

  !   ! deltaT
  !   REAL(dp), DIMENSION(:    ), ALLOCATABLE   :: dT_series_time
  !   REAL(dp), DIMENSION(:    ), ALLOCATABLE   :: dT_series
  !   REAL(dp)                                  :: dT_t0, dT_t1, dT_at_t0, dT_at_t1
  !   REAL(dp)                                  :: deltaT

  ! END TYPE type_climate_model_snapshot_plus_transient_dT

  ! TYPE type_climate_model_snapshot_plus_anomalies

  !   TYPE(type_climate_model_snapshot_deprecated)         :: snapshot_baseline
  !   character(len=1024)                       :: filename_climate_anomalies

  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: T2m                             ! Monthly mean 2m air temperature anomaly (K)
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE   :: Precip                          ! Monthly mean precipitation anomaly (m)

  !   ! anomalies
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: T2m_anomaly                   ! Monthly mean 2m air temperature anomaly (K)
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Precip_anomaly                ! Monthly mean precipitation anomaly (m)

  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: T2m_anomaly_0                 ! Prev. timeframe of monthly mean 2m air temperature anomaly (K)
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Precip_anomaly_0              ! Prev. timeframe of monthly mean precipitation anomaly (m)

  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: T2m_anomaly_1                 ! Next timeframe of monthly mean 2m air temperature anomaly (K)
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: Precip_anomaly_1              ! Next timeframe of monthly mean precipitation anomaly (m)

  !   REAL(dp)                                  :: anomaly_t0, anomaly_t1        ! times of each timeframe

  ! END TYPE type_climate_model_snapshot_plus_anomalies

  ! TYPE type_climate_model_matrix
  !   ! The "matrix" climate model option: three GCM snapshots (warm, cold, and PI), and a PD reanalysis snapshot to use for bias correction

  !   ! The three GCM snapshots
  !   TYPE(type_climate_model_snapshot_deprecated)             :: GCM_PI
  !   TYPE(type_climate_model_snapshot_deprecated)             :: GCM_warm
  !   TYPE(type_climate_model_snapshot_deprecated)             :: GCM_cold

  !   ! The present-day climate
  !   TYPE(type_climate_model_snapshot_deprecated)             :: PD_obs

  !   ! GCM bias
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: GCM_bias_T2m
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: GCM_bias_Precip
  !   REAL(dp), DIMENSION(:  ), ALLOCATABLE     :: GCM_bias_Hs
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: GCM_bias_Wind_LR
  !   REAL(dp), DIMENSION(:,:), ALLOCATABLE     :: GCM_bias_Wind_DU
  !   !    INTEGER :: wGCM_bias_T2m, wGCM_bias_Precip, wGCM_bias_Hs, wGCM_bias_Wind_LR, wGCM_bias_Wind_DU

  !  ! Total yearly absorbed insolation, used in the climate matrix for interpolation
  !   REAL(dp), DIMENSION(:  ), ALLOCATABLE     :: I_abs

  ! END TYPE type_climate_model_matrix

  type type_climate_retreat_mask
    ! Prescribed ice-shelf retreat mask (see climate_retreat_mask.f90)

    logical                                 :: loaded = .false.                    !       Whether the cached frames are valid on the current mesh
    real(dp)                                :: t0 = 0._dp                          ! [yr]  Time of cached frame 0
    real(dp)                                :: t1 = 0._dp                          ! [yr]  Time of cached frame 1
    real(dp), dimension(:), allocatable     :: times                               ! [yr]  Time axis of the mask file
    real(dp), dimension(:), allocatable     :: mask0                               ! [-]   Cached frame 0 on the model mesh
    real(dp), dimension(:), allocatable     :: mask1                               ! [-]   Cached frame 1 on the model mesh
    real(dp), dimension(:), allocatable     :: mask                                ! [-]   Retreat mask at the current climate time
    logical,  dimension(:), allocatable     :: open_ocean                          !       Ice-free ocean in the reference geometry
    character(len=1024)                     :: open_ocean_reference_filename = ''  !       File containing the open-ocean reference
    character(len=3)                        :: region_name = ''                    !       Model region that the reference belongs to

  end type type_climate_retreat_mask

  TYPE type_climate_model
    ! The climate model data structure.

    ! Main data fields
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE :: T2m                     ! [K]      Monthly 2-m air temperature
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE :: Precip                  ! [m.w.e.] Monthly precipitation
    REAL(dp), DIMENSION(:    ), ALLOCATABLE :: Hs                      ! [m] orography
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE :: Wind_LR                 ! [m/s]    Monthly mean wind speed in the x-direction
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE :: Wind_DU                 ! [m/s]    Monthly mean wind speed in the y-direction

    ! lapse rates for GCM snapshots
    REAL(dp), DIMENSION(:  ), ALLOCATABLE     :: lambda ! Spatially variable (see Berends et al., 2018)
    LOGICAL                                   :: do_lapse_rates     ! whether or not to apply the lapse rates below
    REAL(dp)                                  :: lapse_rate_precip  ! single-value per region (precipitation)
    REAL(dp)                                  :: lapse_rate_temp    ! single-value per region (precipitation)

    ! Reference absorbed insolation (for GCM snapshots), or insolation at model time for the applied climate
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE :: Q_TOA                   ! [W/m2] Monthly mean insolation at the top of the atmosphere (taken from the prescribed insolation solution at orbit_time)
    REAL(dp), DIMENSION(:,:  ), ALLOCATABLE :: Albedo                  ! Monthly mean surface albedo (calculated using our own SMB scheme for consistency)
    REAL(dp), DIMENSION(:    ), ALLOCATABLE :: I_abs                   ! Total yearly absorbed insolation, used in the climate matrix for interpolation

    ! Metadata
    CHARACTER(LEN=256)                      :: restart_filename        ! Name for generated restart file

    ! Timestepping
    REAL(dp)                                :: t_next

    ! Add different climate model options
    TYPE(type_climate_model_snapshot_deprecated)            :: snapshot_deprecated
    TYPE(type_climate_model_snapshot)                       :: snapshot
    TYPE(type_climate_model_snapshot_plus_uniform_deltaT)   :: snapshot_unif_dT
    TYPE(type_climate_model_snapshot_plus_transient_deltaT) :: snapshot_trans_dT
    TYPE(type_climate_model_snapshot_plus_anomalies)        :: snapshot_p_anml
    TYPE(type_climate_model_matrix)                         :: matrix             ! The "matrix"          climate model option: three GCM snapshots (warm, cold, and PI), and a PD reanalysis snapshot to use for bias correction
    type(type_climate_model_ISMIP7)                         :: ISMIP7
    type(type_climate_model_snapshot_lapse)                 :: snapshot_lapse
    type(type_climate_model_TIPMIP)                         :: TIPMIP
    !type(type_climate_retreat_mask)                     :: retreat            ! Prescribed ice-shelf retreat mask


  END TYPE type_climate_model


CONTAINS

END MODULE climate_model_types
