module projections_basic

  use precisions, only: dp

  implicit none

  private

  public :: atype_projection

  type, abstract :: atype_projection
    contains
      procedure(lon_ifc),  deferred :: lon
      procedure(lat_ifc),  deferred :: lat
      procedure(x_ifc),    deferred :: x
      procedure(y_ifc),    deferred :: y
      procedure(name_ifc), deferred :: name
  end type atype_projection

  ! Abstract interfaces for deferred procedures
  abstract interface

    pure function lon_ifc( self, x, y) result( lon_deg)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: x        ! [m]             Projected x-coordinate
      real(dp),                intent(in) :: y        ! [m]             Projected y-coordinate
      real(dp)                            :: lon_deg  ! [degrees east]  Longitude
    end function lon_ifc

    pure function lat_ifc( self, x, y) result( lat_deg)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: x        ! [m]             Projected x-coordinate
      real(dp),                intent(in) :: y        ! [m]             Projected y-coordinate
      real(dp)                            :: lat_deg  ! [degrees north] Latitude
    end function lat_ifc

    pure function x_ifc( self, lon_deg, lat_deg) result( x)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: lon_deg  ! [degrees east]  Longitude
      real(dp),                intent(in) :: lat_deg  ! [degrees north] Latitude
      real(dp)                            :: x        ! [m]             Projected x-coordinate
    end function x_ifc

    pure function y_ifc( self, lon_deg, lat_deg) result( y)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: lon_deg  ! [degrees east]  Longitude
      real(dp),                intent(in) :: lat_deg  ! [degrees north] Latitude
      real(dp)                            :: y        ! [m]             Projected y-coordinate
    end function y_ifc

    pure function name_ifc( self) result( projection_name)
      import atype_projection
      class(atype_projection), intent(in) :: self
      character(len=:), allocatable       :: projection_name
    end function name_ifc

  end interface

contains

end module projections_basic
