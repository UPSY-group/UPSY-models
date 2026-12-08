module projection_oblique_stereographic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use projections_basic, only: atype_projection
  use parameters, only: pi, earth_radius

  implicit none

  private

  public :: &
    type_projection_oblique_stereographic_NorthAmerica, &
    type_projection_oblique_stereographic_Eurasia, &
    type_projection_oblique_stereographic_Greenland, &
    type_projection_oblique_stereographic_Antarctica

  type, extends(atype_projection) :: type_projection_oblique_stereographic_NorthAmerica
      real(dp), private :: lambda_M_deg    = 265._dp     ! [degrees east]  Longitude of the pole for the North America projection
      real(dp), private :: phi_M_deg       =  62._dp     ! [degrees north] Latitude  of the pole for the North America projection
      real(dp), private :: beta_stereo_deg =  71._dp     ! [degrees]       Standard parallel     for the North America projection
    contains
      procedure, public :: lon  => lon_NAM
      procedure, public :: lat  => lat_NAM
      procedure, public :: x    => x_NAM
      procedure, public :: y    => y_NAM
      procedure, public :: name => name_NAM
  end type type_projection_oblique_stereographic_NorthAmerica

  type, extends(atype_projection) :: type_projection_oblique_stereographic_Eurasia
      real(dp), private :: lambda_M_deg    = 40._dp      ! [degrees east]  Longitude of the pole for the Eurasia projection
      real(dp), private :: phi_M_deg       = 70._dp      ! [degrees north] Latitude  of the pole for the Eurasia projection
      real(dp), private :: beta_stereo_deg = 71._dp      ! [degrees]       Standard parallel     for the Eurasia projection
    contains
      procedure, public :: lon  => lon_EAS
      procedure, public :: lat  => lat_EAS
      procedure, public :: x    => x_EAS
      procedure, public :: y    => y_EAS
      procedure, public :: name => name_EAS
  end type type_projection_oblique_stereographic_Eurasia

  type, extends(atype_projection) :: type_projection_oblique_stereographic_Greenland
      real(dp), private :: lambda_M_deg    = -45._dp     ! [degrees east]  Longitude of the pole for the Greenland projection
      real(dp), private :: phi_M_deg       = 90._dp      ! [degrees north] Latitude  of the pole for the Greenland projection
      real(dp), private :: beta_stereo_deg = 70._dp      ! [degrees]       Standard parallel     for the Greenland projection
    contains
      procedure, public :: lon  => lon_GRL
      procedure, public :: lat  => lat_GRL
      procedure, public :: x    => x_GRL
      procedure, public :: y    => y_GRL
      procedure, public :: name => name_GRL
  end type type_projection_oblique_stereographic_Greenland

  type, extends(atype_projection) :: type_projection_oblique_stereographic_Antarctica
      real(dp), private :: lambda_M_deg    = 0._dp       ! [degrees east]  Longitude of the pole for the Antarctica projection
      real(dp), private :: phi_M_deg       = -90._dp     ! [degrees north] Latitude  of the pole for the Antarctica projection
      real(dp), private :: beta_stereo_deg = 71._dp      ! [degrees]       Standard parallel     for the Antarctica projection
    contains
      procedure, public :: lon  => lon_ANT
      procedure, public :: lat  => lat_ANT
      procedure, public :: x    => x_ANT
      procedure, public :: y    => y_ANT
      procedure, public :: name => name_ANT
  end type type_projection_oblique_stereographic_Antarctica

contains

  ! Math functions for the oblique stereographic projection

  pure function lon_obl_sg( x, y, lambda_M_deg, phi_M_deg, beta_stereo_deg) result( lon_deg)

    ! In/output variables:
    real(dp), intent(in) :: x               ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y               ! [m]             Projected y-coordinate
    real(dp), intent(in) :: lambda_M_deg    ! [degrees east]  Longitude of the pole
    real(dp), intent(in) :: phi_M_deg       ! [degrees north] Latitude  of the pole
    real(dp), intent(in) :: beta_stereo_deg ! [degrees]       Standard parallel
    real(dp)             :: lon_deg         ! [degrees east]  Longitude

    ! Local variables:
    real(dp) :: x_3D_P, y_3D_P, z_3D_P

    call inverse_obl_sg_shared( x, y, lambda_M_deg, phi_M_deg, beta_stereo_deg, x_3D_P, y_3D_P, z_3D_P)

    ! See equation (2.7) or equation (B.24) in Reerink et al. (2010):
    if     (x_3D_P <  0._dp                      ) then
      lon_deg = 180._dp + (180._dp / pi) * atan( y_3D_P / x_3D_P)
    elseif (x_3D_P >  0._dp .and. y_3D_P >= 0._dp) then
      lon_deg =           (180._dp / pi) * atan( y_3D_P / x_3D_P)
    elseif (x_3D_P >  0._dp .and. y_3D_P <  0._dp) then
      lon_deg = 360._dp + (180._dp / pi) * atan( y_3D_P / x_3D_P)
    elseif (x_3D_P == 0._dp .and. y_3D_P >  0._dp) then
      lon_deg =  90._dp
    elseif (x_3D_P == 0._dp .and. y_3D_P <  0._dp) then
      lon_deg = 270._dp
    elseif (x_3D_P == 0._dp .and. y_3D_P == 0._dp) then
      lon_deg =   0._dp
    end if

  end function lon_obl_sg

  pure function lat_obl_sg( x, y, lambda_M_deg, phi_M_deg, beta_stereo_deg) result( lat_deg)

    ! In/output variables:
    real(dp), intent(in) :: x               ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y               ! [m]             Projected y-coordinate
    real(dp), intent(in) :: lambda_M_deg    ! [degrees east]  Longitude of the pole
    real(dp), intent(in) :: phi_M_deg       ! [degrees north] Latitude  of the pole
    real(dp), intent(in) :: beta_stereo_deg ! [degrees]       Standard parallel
    real(dp)             :: lat_deg         ! [degrees north] Latitude

    ! Local variables:
    real(dp) :: x_3D_P, y_3D_P, z_3D_P

    call inverse_obl_sg_shared( x, y, lambda_M_deg, phi_M_deg, beta_stereo_deg, x_3D_P, y_3D_P, z_3D_P)

    ! See equation (2.8) or equation (B.25) in Reerink et al. (2010):
    if     (x_3D_P /= 0._dp .or. y_3D_P /= 0._dp) then
      lat_deg = (180._dp / pi) * atan( z_3D_P / hypot( x_3D_P, y_3D_P))
    elseif (z_3D_P >  0._dp) then
      lat_deg =   90._dp
    elseif (z_3D_P <  0._dp) then
      lat_deg =  -90._dp
    end if

  end function lat_obl_sg

  pure subroutine inverse_obl_sg_shared( x, y, lambda_M_deg, phi_M_deg, beta_stereo_deg, x_3D_P, y_3D_P, z_3D_P)

    ! In/output variables:
    real(dp), intent(in   ) :: x               ! [m]             Projected x-coordinate
    real(dp), intent(in   ) :: y               ! [m]             Projected y-coordinate
    real(dp), intent(in   ) :: lambda_M_deg    ! [degrees east]  Longitude of the pole
    real(dp), intent(in   ) :: phi_M_deg       ! [degrees north] Latitude  of the pole
    real(dp), intent(in   ) :: beta_stereo_deg ! [degrees]       Standard parallel
    real(dp), intent(  out) :: x_3D_P
    real(dp), intent(  out) :: y_3D_P
    real(dp), intent(  out) :: z_3D_P

    ! Local variables:
    real(dp) :: alpha_deg, lambda_M, phi_M, alpha
    real(dp) :: x_3D_P_prime, y_3D_P_prime, z_3D_P_prime, a, t_P

    ! Convert beta to alpha
    alpha_deg = 90._dp - beta_stereo_deg

    ! Convert projection parameters to radians:
    lambda_M = (pi / 180._dp) * lambda_M_deg
    phi_M    = (pi / 180._dp) * phi_M_deg
    alpha    = (pi / 180._dp) * alpha_deg

    ! See equations (2.14-2.16) or equations (B.21-B.23) in Reerink et al. (2010):
    x_3D_P_prime = earth_radius * cos( alpha) * cos( lambda_M) * cos( phi_M) - sin( lambda_M) * x - cos( lambda_M) * sin( phi_M) * y
    y_3D_P_prime = earth_radius * cos( alpha) * sin( lambda_M) * cos( phi_M) + cos( lambda_M) * x - sin( lambda_M) * sin( phi_M) * y
    z_3D_P_prime = earth_radius * cos( alpha) *                  sin( phi_M)                      +                  cos( phi_M) * y

    ! See equation (2.13) or equation (B.20) in Reerink et al. (2010):
    a = cos( lambda_M) * cos( phi_M) * x_3D_P_prime + sin( lambda_M) * cos( phi_M) * y_3D_P_prime + sin( phi_M) * z_3D_P_prime

    ! See equation (2.12) or equation (B.19) in Reerink et al. (2010):
    t_P = (2._dp * earth_radius**2 + 2._dp * earth_radius * a) / (earth_radius**2 + 2._dp * earth_radius * a + x_3D_P_prime**2 + y_3D_P_prime**2 + z_3D_P_prime**2)

    ! See equations (2.9-2.11) or equations (B.16-B.18) in Reerink et al. (2010):
    x_3D_P = earth_radius * cos( lambda_M) * cos( phi_M) * (t_P - 1._dp) + x_3D_P_prime * t_P
    y_3D_P = earth_radius * sin( lambda_M) * cos( phi_M) * (t_P - 1._dp) + y_3D_P_prime * t_P
    z_3D_P = earth_radius *                  sin( phi_M) * (t_P - 1._dp) + z_3D_P_prime * t_P

  end subroutine inverse_obl_sg_shared

  pure function x_obl_sg( lon_deg, lat_deg, lambda_M_deg, phi_M_deg, beta_stereo_deg) result( x)

    ! In/output variables:
    real(dp), intent(in) :: lon_deg         ! [degrees east]  Longitude
    real(dp), intent(in) :: lat_deg         ! [degrees north] Latitude
    real(dp), intent(in) :: lambda_M_deg    ! [degrees east]  Longitude of the pole
    real(dp), intent(in) :: phi_M_deg       ! [degrees north] Latitude  of the pole
    real(dp), intent(in) :: beta_stereo_deg ! [degrees]       Standard parallel
    real(dp)             :: x               ! [m]             Projected x-coordinate

    ! Local variables:
    real(dp) :: phi_P, lambda_P, t_P_prime, lambda_M, phi_M

    call obl_sg_shared( lon_deg, lat_deg, lambda_M_deg, phi_M_deg, beta_stereo_deg, lambda_P, phi_P, lambda_M, phi_M, t_P_prime)

    ! See equations (2.4-2.5) or equations (A.54-A.55) in Reerink et al. (2010):
    x = earth_radius * (cos( phi_P) * sin( lambda_P - lambda_M)) * t_P_prime

  end function x_obl_sg

  pure function y_obl_sg( lon_deg, lat_deg, lambda_M_deg, phi_M_deg, beta_stereo_deg) result( y)

    ! In/output variables:
    real(dp), intent(in) :: lon_deg         ! [degrees east]  Longitude
    real(dp), intent(in) :: lat_deg         ! [degrees north] Latitude
    real(dp), intent(in) :: lambda_M_deg    ! [degrees east]  Longitude of the pole
    real(dp), intent(in) :: phi_M_deg       ! [degrees north] Latitude  of the pole
    real(dp), intent(in) :: beta_stereo_deg ! [degrees]       Standard parallel
    real(dp)             :: y               ! [m]             Projected y-coordinate

    ! Local variables:
    real(dp) :: phi_P, lambda_P, t_P_prime, lambda_M, phi_M

    call obl_sg_shared( lon_deg, lat_deg, lambda_M_deg, phi_M_deg, beta_stereo_deg, lambda_P, phi_P, lambda_M, phi_M, t_P_prime)

    ! See equations (2.4-2.5) or equations (A.54-A.55) in Reerink et al. (2010):
    y = earth_radius * (sin( phi_P) * cos( phi_M) - (cos( phi_P) * sin( phi_M)) * cos( lambda_P - lambda_M)) * t_P_prime

  end function y_obl_sg

  pure subroutine obl_sg_shared( lon_deg, lat_deg, lambda_M_deg, phi_M_deg, beta_stereo_deg, lambda_P, phi_P, lambda_M, phi_M, t_P_prime)

    ! In/output variables:
    real(dp), intent(in   ) :: lon_deg         ! [degrees east]  Longitude
    real(dp), intent(in   ) :: lat_deg         ! [degrees north] Latitude
    real(dp), intent(in   ) :: lambda_M_deg    ! [degrees east]  Longitude of the pole
    real(dp), intent(in   ) :: phi_M_deg       ! [degrees north] Latitude  of the pole
    real(dp), intent(in   ) :: beta_stereo_deg ! [degrees]       Standard parallel
    real(dp), intent(  out) :: lambda_P
    real(dp), intent(  out) :: phi_P
    real(dp), intent(  out) :: lambda_M
    real(dp), intent(  out) :: phi_M
    real(dp), intent(  out) :: t_P_prime

    ! Local variables:
    real(dp) :: alpha_deg, alpha

    ! Convert beta to alpha
    alpha_deg = 90._dp - beta_stereo_deg

    ! Convert longitude-latitude coordinates to radians:
    phi_P    = (pi / 180._dp) * lat_deg
    lambda_P = (pi / 180._dp) * lon_deg

    ! Convert projection parameters to radians:
    lambda_M = (pi / 180._dp) * lambda_M_deg
    phi_M    = (pi / 180._dp) * phi_M_deg
    alpha    = (pi / 180._dp) * alpha_deg

    ! See equation (2.6) or equation (A.56) in Reerink et al. (2010):
    t_P_prime = (1._dp + cos( alpha)) / &
      (1._dp + cos( phi_P) * cos( phi_M) * cos( lambda_P - lambda_M) + sin( phi_P) * sin( phi_M))

  end subroutine obl_sg_shared

  ! Wrappers for the specific implementations
  ! =========================================

  ! North America
  pure function lon_NAM( self, x,y) result( lon_deg)
    class(type_projection_oblique_stereographic_NorthAmerica), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lon_deg ! [degrees east]  Longitude
    lon_deg = lon_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lon_NAM

  pure function lat_NAM( self, x,y) result( lat_deg)
    class(type_projection_oblique_stereographic_NorthAmerica), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lat_deg ! [degrees north] Latitude
    lat_deg = lat_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lat_NAM

  pure function x_NAM( self, lon_deg, lat_deg) result( x)
    class(type_projection_oblique_stereographic_NorthAmerica), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees east]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: x       ! [m]             Projected x-coordinate
    x = x_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function x_NAM

  pure function y_NAM( self, lon_deg, lat_deg) result( y)
    class(type_projection_oblique_stereographic_NorthAmerica), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees east]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: y       ! [m]             Projected y-coordinate
    y = y_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function y_NAM

  pure function name_NAM( self) result( projection_name)
    class(type_projection_oblique_stereographic_NorthAmerica), intent(in) :: self
    character(len=:), allocatable :: projection_name
    projection_name = 'oblique_stereographic_NorthAmerica'
  end function name_NAM

  ! Eurasia
  pure function lon_EAS( self, x,y) result( lon_deg)
    class(type_projection_oblique_stereographic_Eurasia), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lon_deg ! [degrees east]  Longitude
    lon_deg = lon_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lon_EAS

  pure function lat_EAS( self, x,y) result( lat_deg)
    class(type_projection_oblique_stereographic_Eurasia), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lat_deg ! [degrees north] Latitude
    lat_deg = lat_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lat_EAS

  pure function x_EAS( self, lon_deg, lat_deg) result( x)
    class(type_projection_oblique_stereographic_Eurasia), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees east]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: x       ! [m]             Projected x-coordinate
    x = x_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function x_EAS

  pure function y_EAS( self, lon_deg, lat_deg) result( y)
    class(type_projection_oblique_stereographic_Eurasia), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees east]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: y       ! [m]             Projected y-coordinate
    y = y_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function y_EAS

  pure function name_EAS( self) result( projection_name)
    class(type_projection_oblique_stereographic_Eurasia), intent(in) :: self
    character(len=:), allocatable :: projection_name
    projection_name = 'oblique_stereographic_Eurasia'
  end function name_EAS

  ! Greenland
  pure function lon_GRL( self, x,y) result( lon_deg)
    class(type_projection_oblique_stereographic_Greenland), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lon_deg ! [degrees GRLt]  Longitude
    lon_deg = lon_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lon_GRL

  pure function lat_GRL( self, x,y) result( lat_deg)
    class(type_projection_oblique_stereographic_Greenland), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lat_deg ! [degrees north] Latitude
    lat_deg = lat_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lat_GRL

  pure function x_GRL( self, lon_deg, lat_deg) result( x)
    class(type_projection_oblique_stereographic_Greenland), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees GRLt]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: x       ! [m]             Projected x-coordinate
    x = x_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function x_GRL

  pure function y_GRL( self, lon_deg, lat_deg) result( y)
    class(type_projection_oblique_stereographic_Greenland), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees GRLt]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: y       ! [m]             Projected y-coordinate
    y = y_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function y_GRL

  pure function name_GRL( self) result( projection_name)
    class(type_projection_oblique_stereographic_Greenland), intent(in) :: self
    character(len=:), allocatable :: projection_name
    projection_name = 'oblique_stereographic_Greenland'
  end function name_GRL

  ! Antarctica
  pure function lon_ANT( self, x,y) result( lon_deg)
    class(type_projection_oblique_stereographic_Antarctica), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lon_deg ! [degrees ANTt]  Longitude
    lon_deg = lon_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lon_ANT

  pure function lat_ANT( self, x,y) result( lat_deg)
    class(type_projection_oblique_stereographic_Antarctica), intent(in) :: self
    real(dp), intent(in) :: x       ! [m]             Projected x-coordinate
    real(dp), intent(in) :: y       ! [m]             Projected y-coordinate
    real(dp)             :: lat_deg ! [degrees north] Latitude
    lat_deg = lat_obl_sg( x, y, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function lat_ANT

  pure function x_ANT( self, lon_deg, lat_deg) result( x)
    class(type_projection_oblique_stereographic_Antarctica), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees ANTt]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: x       ! [m]             Projected x-coordinate
    x = x_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function x_ANT

  pure function y_ANT( self, lon_deg, lat_deg) result( y)
    class(type_projection_oblique_stereographic_Antarctica), intent(in) :: self
    real(dp), intent(in) :: lon_deg ! [degrees ANTt]  Longitude
    real(dp), intent(in) :: lat_deg ! [degrees north] Latitude
    real(dp)             :: y       ! [m]             Projected y-coordinate
    y = y_obl_sg( lon_deg, lat_deg, self%lambda_M_deg, self%phi_M_deg, self%beta_stereo_deg)
  end function y_ANT

  pure function name_ANT( self) result( projection_name)
    class(type_projection_oblique_stereographic_Antarctica), intent(in) :: self
    character(len=:), allocatable :: projection_name
    projection_name = 'oblique_stereographic_Antarctica'
  end function name_ANT

end module projection_oblique_stereographic
