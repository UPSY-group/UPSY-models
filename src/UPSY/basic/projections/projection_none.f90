module projection_none

  use precisions, only: dp
  use projections_basic, only: atype_projection
  use parameters, only: NaN

  implicit none

  private

  public :: type_projection_none

  type, extends(atype_projection) :: type_projection_none
    contains
      procedure, public  :: lon => calc_lon
      procedure, public  :: lat => calc_lat
      procedure, public  :: x   => calc_x
      procedure, public  :: y   => calc_y
      procedure, public  :: name
  end type type_projection_none

contains

  pure function calc_lon( self, x, y) result( lon_deg)
    class(type_projection_none), intent(in) :: self
    real(dp),                    intent(in) :: x        ! [m]             Projected x-coordinate
    real(dp),                    intent(in) :: y        ! [m]             Projected y-coordinate
    real(dp)                                :: lon_deg  ! [degrees east]  Longitude
    lon_deg = NaN
  end function calc_lon

  pure function calc_lat( self, x, y) result( lat_deg)
    class(type_projection_none), intent(in) :: self
    real(dp),                    intent(in) :: x        ! [m]             Projected x-coordinate
    real(dp),                    intent(in) :: y        ! [m]             Projected y-coordinate
    real(dp)                                :: lat_deg  ! [degrees north] Latitude
    lat_deg = NaN
  end function calc_lat

  pure function calc_x( self, lon_deg, lat_deg) result( x)
    class(type_projection_none), intent(in) :: self
    real(dp),                    intent(in) :: lon_deg  ! [degrees east]  Longitude
    real(dp),                    intent(in) :: lat_deg  ! [degrees north] Latitude
    real(dp)                                :: x        ! [m]             Projected x-coordinate
    x = NaN
  end function calc_x

  pure function calc_y( self, lon_deg, lat_deg) result( y)
    class(type_projection_none), intent(in) :: self
    real(dp),                    intent(in) :: lon_deg  ! [degrees east]  Longitude
    real(dp),                    intent(in) :: lat_deg  ! [degrees north] Latitude
    real(dp)                                :: y        ! [m]             Projected y-coordinate
    y = NaN
  end function calc_y

  pure function name( self) result( projection_name)
    class(type_projection_none), intent(in) :: self
    character(len=:), allocatable           :: projection_name
    projection_name = 'none'
  end function name

end module projection_none
