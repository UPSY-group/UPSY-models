module projections_oblique_stereographic

  use precisions, only: dp
  use projections_basic, only: atype_projection
  use parameters, only: earth_radius, pi

  implicit none

  private

  public :: type_projection_oblique_stereographic

  type, extends(atype_projection) :: type_projection_oblique_stereographic
    contains
      procedure, public :: lon => calc_lon
      procedure, public :: lat => calc_lat
      procedure, public :: x   => calc_x
      procedure, public :: y   => calc_y
  end type type_projection_oblique_stereographic

contains

  pure function calc_lon( self, x, y) result( lon)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: x, y
    real(dp)                                                 :: lon

    ! FIXME

  end function calc_lon

  pure function calc_lat( self, x, y) result( lat)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: x, y
    real(dp)                                                 :: lat

    ! FIXME

  end function calc_lat

  pure function calc_x( self, lon, lat) result( x)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: lon, lat
    real(dp)                                                 :: x

    ! FIXME

  end function calc_x

  pure function calc_y( self, lon, lat) result( y)

    ! In/output variables:
    class(type_projection_oblique_stereographic), intent(in) :: self
    real(dp),                                     intent(in) :: lon, lat
    real(dp)                                                 :: y

    ! FIXME

  end function calc_y

end module projections_oblique_stereographic
