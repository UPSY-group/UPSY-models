module projections_basic

  use precisions, only: dp

  implicit none

  private

  public :: atype_projection

  type, abstract :: atype_projection
    contains
      procedure(lon_ifc), deferred :: lon
      procedure(lat_ifc), deferred :: lat
      procedure(x_ifc),   deferred :: x
      procedure(y_ifc),   deferred :: y
  end type atype_projection

  ! Abstract interfaces for deferred procedures
  abstract interface

    pure function lon_ifc( self, x, y) result( lon)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: x, y
      real(dp)                            :: lon
    end function lon_ifc

    pure function lat_ifc( self, x, y) result( lat)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: x, y
      real(dp)                            :: lat
    end function lat_ifc

    pure function x_ifc( self, lon, lat) result( x)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: lon, lat
      real(dp)                            :: x
    end function x_ifc

    pure function y_ifc( self, lon, lat) result( y)
      import atype_projection, dp
      class(atype_projection), intent(in) :: self
      real(dp),                intent(in) :: lon, lat
      real(dp)                            :: y
    end function y_ifc

  end interface

contains

end module projections_basic
