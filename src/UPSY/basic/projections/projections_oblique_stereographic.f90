module projections_oblique_stereographic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use projections_basic, only: atype_projection
  use parameters, only: pi

  implicit none

  private

  public :: type_projection_oblique_stereographic

  type, extends(atype_projection) :: type_projection_oblique_stereographic
      real(dp), private  :: lambda_M_deg       ! [degrees east]  Longitude of the pole of the oblique stereographic projection
      real(dp), private  :: phi_M_deg          ! [degrees north] Latitude  of the pole of the oblique stereographic projection
      real(dp), private  :: beta_stereo_deg    ! [degrees]       Standard parallel     of the oblique stereographic projection
      real(dp), private  :: earth_radius       ! [m]             Mean radius of the Earth
    contains
      procedure, public  :: create => create_oblique_stereographic_projection
      procedure, public  :: lon => calc_lon
      procedure, public  :: lat => calc_lat
      procedure, private :: inverse_obl_sg_shared
      procedure, public  :: x   => calc_x
      procedure, public  :: y   => calc_y
      procedure, private :: obl_sg_shared
  end type type_projection_oblique_stereographic

contains

  subroutine create_oblique_stereographic_projection( self, lambda_M_deg, phi_M_deg, beta_stereo_deg, earth_radius)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(inout) :: self
    real(dp),                                     intent(in   ) :: lambda_M_deg
    real(dp),                                     intent(in   ) :: phi_M_deg
    real(dp),                                     intent(in   ) :: beta_stereo_deg
    real(dp),                                     intent(in   ) :: earth_radius

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_oblique_stereographic_projection'

    ! Add routine to path
    call init_routine( routine_name)

    self%lambda_M_deg     = lambda_M_deg
    self%phi_M_deg        = phi_M_deg
    self%beta_stereo_deg  = beta_stereo_deg
    self%earth_radius     = earth_radius

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine create_oblique_stereographic_projection

  pure function calc_lon( self, x, y) result( lon_deg)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: x        ! [m]             Projected x-coordinate
    real(dp),                                     intent(in) :: y        ! [m]             Projected y-coordinate
    real(dp)                                                 :: lon_deg  ! [degrees east]  Longitude

    ! Local variables:
    real(dp) :: x_3D_P, y_3D_P, z_3D_P

    call self%inverse_obl_sg_shared( x, y, x_3D_P, y_3D_P, z_3D_P)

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

  end function calc_lon

  pure function calc_lat( self, x, y) result( lat_deg)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: x        ! [m]             Projected x-coordinate
    real(dp),                                     intent(in) :: y        ! [m]             Projected y-coordinate
    real(dp)                                                 :: lat_deg  ! [degrees north] Latitude

    ! Local variables:
    real(dp) :: x_3D_P, y_3D_P, z_3D_P

    call self%inverse_obl_sg_shared( x, y, x_3D_P, y_3D_P, z_3D_P)

    ! See equation (2.8) or equation (B.25) in Reerink et al. (2010):
    if     (x_3D_P /= 0._dp .or. y_3D_P /= 0._dp) then
      lat_deg = (180._dp / pi) * atan( z_3D_P / hypot( x_3D_P, y_3D_P))
    elseif (z_3D_P >  0._dp) then
      lat_deg =   90._dp
    elseif (z_3D_P <  0._dp) then
      lat_deg =  -90._dp
    end if

  end function calc_lat

  pure subroutine inverse_obl_sg_shared( self, x, y, x_3D_P, y_3D_P, z_3D_P)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in   ) :: self
    real(dp),                                     intent(in   ) :: x        ! [m]             Projected x-coordinate
    real(dp),                                     intent(in   ) :: y        ! [m]             Projected y-coordinate
    real(dp),                                     intent(  out) :: x_3D_P
    real(dp),                                     intent(  out) :: y_3D_P
    real(dp),                                     intent(  out) :: z_3D_P

    ! Local variables:
    real(dp) :: alpha_deg, lambda_M, phi_M, alpha
    real(dp) :: x_3D_P_prime, y_3D_P_prime, z_3D_P_prime, a, t_P

    ! Convert beta to alpha
    alpha_deg = 90._dp - self%beta_stereo_deg

    ! Convert projection parameters to radians:
    lambda_M = (pi / 180._dp) * self%lambda_M_deg
    phi_M    = (pi / 180._dp) * self%phi_M_deg
    alpha    = (pi / 180._dp) * alpha_deg

    ! See equations (2.14-2.16) or equations (B.21-B.23) in Reerink et al. (2010):
    x_3D_P_prime = self%earth_radius * cos( alpha) * cos( lambda_M) * cos( phi_M) - sin( lambda_M) * x - cos( lambda_M) * sin( phi_M) * y
    y_3D_P_prime = self%earth_radius * cos( alpha) * sin( lambda_M) * cos( phi_M) + cos( lambda_M) * x - sin( lambda_M) * sin( phi_M) * y
    z_3D_P_prime = self%earth_radius * cos( alpha) *                  sin( phi_M)                      +                  cos( phi_M) * y

    ! See equation (2.13) or equation (B.20) in Reerink et al. (2010):
    a = cos( lambda_M) * cos( phi_M) * x_3D_P_prime + sin( lambda_M) * cos( phi_M) * y_3D_P_prime + sin( phi_M) * z_3D_P_prime

    ! See equation (2.12) or equation (B.19) in Reerink et al. (2010):
    t_P = (2._dp * self%earth_radius**2 + 2._dp * self%earth_radius * a) / (self%earth_radius**2 + 2._dp * self%earth_radius * a + x_3D_P_prime**2 + y_3D_P_prime**2 + z_3D_P_prime**2)

    ! See equations (2.9-2.11) or equations (B.16-B.18) in Reerink et al. (2010):
    x_3D_P = self%earth_radius * cos( lambda_M) * cos( phi_M) * (t_P - 1._dp) + x_3D_P_prime * t_P
    y_3D_P = self%earth_radius * sin( lambda_M) * cos( phi_M) * (t_P - 1._dp) + y_3D_P_prime * t_P
    z_3D_P = self%earth_radius *                  sin( phi_M) * (t_P - 1._dp) + z_3D_P_prime * t_P

  end subroutine inverse_obl_sg_shared

  pure function calc_x( self, lon_deg, lat_deg) result( x)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: lon_deg  ! [degrees east]  Longitude
    real(dp),                                     intent(in) :: lat_deg  ! [degrees north] Latitude
    real(dp)                                                 :: x        ! [m]             Projected x-coordinate

    ! Local variables:
    real(dp) :: phi_P, lambda_P, t_P_prime, lambda_M, phi_M

    call self%obl_sg_shared( lon_deg, lat_deg, lambda_P, phi_P, lambda_M, phi_M, t_P_prime)

    ! See equations (2.4-2.5) or equations (A.54-A.55) in Reerink et al. (2010):
    x = self%earth_radius * (cos( phi_P) * sin( lambda_P - lambda_M)) * t_P_prime

  end function calc_x

  pure function calc_y( self, lon_deg, lat_deg) result( y)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: lon_deg  ! [degrees east]  Longitude
    real(dp),                                     intent(in) :: lat_deg  ! [degrees north] Latitude
    real(dp)                                                 :: y        ! [m]             Projected y-coordinate

    ! Local variables:
    real(dp) :: phi_P, lambda_P, t_P_prime, lambda_M, phi_M

    call self%obl_sg_shared( lon_deg, lat_deg, lambda_P, phi_P, lambda_M, phi_M, t_P_prime)

    ! See equations (2.4-2.5) or equations (A.54-A.55) in Reerink et al. (2010):
    y = self%earth_radius * (sin( phi_P) * cos( phi_M) - (cos( phi_P) * sin( phi_M)) * cos( lambda_P - lambda_M)) * t_P_prime

  end function calc_y

  pure subroutine obl_sg_shared( self, lon_deg, lat_deg, lambda_P, phi_P, lambda_M, phi_M, t_P_prime)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in   ) :: self
    real(dp),                                     intent(in   ) :: lon_deg  ! [degrees east]  Longitude
    real(dp),                                     intent(in   ) :: lat_deg  ! [degrees north] Latitude
    real(dp),                                     intent(  out) :: lambda_P
    real(dp),                                     intent(  out) :: phi_P
    real(dp),                                     intent(  out) :: lambda_M
    real(dp),                                     intent(  out) :: phi_M
    real(dp),                                     intent(  out) :: t_P_prime

    ! Local variables:
    real(dp) :: alpha_deg, alpha

    ! Convert beta to alpha
    alpha_deg = 90._dp - self%beta_stereo_deg

    ! Convert longitude-latitude coordinates to radians:
    phi_P    = (pi / 180._dp) * lat_deg
    lambda_P = (pi / 180._dp) * lon_deg

    ! Convert projection parameters to radians:
    lambda_M = (pi / 180._dp) * self%lambda_M_deg
    phi_M    = (pi / 180._dp) * self%phi_M_deg
    alpha    = (pi / 180._dp) * alpha_deg

    ! See equation (2.6) or equation (A.56) in Reerink et al. (2010):
    t_P_prime = (1._dp + cos( alpha)) / &
      (1._dp + cos( phi_P) * cos( phi_M) * cos( lambda_P - lambda_M) + sin( phi_P) * sin( phi_M))

  end subroutine obl_sg_shared

end module projections_oblique_stereographic
