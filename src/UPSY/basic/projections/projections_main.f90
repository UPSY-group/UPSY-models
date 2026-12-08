module projections_main

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use parameters, only: earth_radius
  use projections_basic, only: atype_projection
  use projection_none, only: type_projection_none
  use projection_oblique_stereographic, only: type_projection_oblique_stereographic

  implicit none

  private

  public :: atype_projection, projection_choice, create_projection, type_projections

  type type_projection_choice_factory
    contains
      procedure :: create_from_string => create_projection_choice_from_string
      procedure :: none                               => projection_choice_factory_none
      procedure :: oblique_stereographic_NorthAmerica => projection_choice_factory_oblique_stereographic_NorthAmerica
      procedure :: oblique_stereographic_Eurasia      => projection_choice_factory_oblique_stereographic_Eurasia
      procedure :: oblique_stereographic_Greenland    => projection_choice_factory_oblique_stereographic_Greenland
      procedure :: oblique_stereographic_Antarctica   => projection_choice_factory_oblique_stereographic_Antarctica
  end type type_projection_choice_factory

  type type_projection_choice
      integer, private :: g
    contains
      procedure, private :: eq => test_projection_choice_equality
      generic :: operator(==) => eq
      procedure, public :: str => projection_choice_str
  end type type_projection_choice

  type :: type_projections
      type(type_projection_choice_factory) :: projection_choice
    contains
      procedure, nopass, public :: create_projection
  end type type_projections

  type(type_projection_choice_factory) :: projection_choice

contains

  subroutine create_projection( projection, choice_projection)

    ! In/output variables:
    class(atype_projection), allocatable, intent(inout) :: projection
    type(type_projection_choice),         intent(in   ) :: choice_projection

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_projection'

    real(dp), parameter :: oblique_stereographic_lambda_M_deg_NAM    = 265._dp     ! [degrees east]  Longitude of the pole of the oblique stereographic projection for the North America domain
    real(dp), parameter :: oblique_stereographic_phi_M_deg_NAM       =  62._dp     ! [degrees north] Latitude  of the pole of the oblique stereographic projection for the North America domain
    real(dp), parameter :: oblique_stereographic_beta_stereo_deg_NAM =  71._dp     ! [degrees]       Standard parallel     of the oblique stereographic projection for the North America domain

    real(dp), parameter :: oblique_stereographic_lambda_M_deg_EAS    = 40._dp      ! [degrees east]  Longitude of the pole of the oblique stereographic projection for the Eurasia domain
    real(dp), parameter :: oblique_stereographic_phi_M_deg_EAS       = 70._dp      ! [degrees north] Latitude  of the pole of the oblique stereographic projection for the Eurasia domain
    real(dp), parameter :: oblique_stereographic_beta_stereo_deg_EAS = 71._dp      ! [degrees]       Standard parallel     of the oblique stereographic projection for the Eurasia domain

    real(dp), parameter :: oblique_stereographic_lambda_M_deg_GRL    = -45._dp     ! [degrees east]  Longitude of the pole of the oblique stereographic projection for the Greenland domain
    real(dp), parameter :: oblique_stereographic_phi_M_deg_GRL       = 90._dp      ! [degrees north] Latitude  of the pole of the oblique stereographic projection for the Greenland domain
    real(dp), parameter :: oblique_stereographic_beta_stereo_deg_GRL = 70._dp      ! [degrees]       Standard parallel     of the oblique stereographic projection for the Greenland domain

    real(dp), parameter :: oblique_stereographic_lambda_M_deg_ANT    = 0._dp       ! [degrees east]  Longitude of the pole of the oblique stereographic projection for the Antarctica domain
    real(dp), parameter :: oblique_stereographic_phi_M_deg_ANT       = -90._dp     ! [degrees north] Latitude  of the pole of the oblique stereographic projection for the Antarctica domain
    real(dp), parameter :: oblique_stereographic_beta_stereo_deg_ANT = 71._dp      ! [degrees]       Standard parallel     of the oblique stereographic projection for the Antarctica domain

    ! Add routine to call stack
    call init_routine( routine_name)

    if (choice_projection == projection_choice%none()) then
      allocate( type_projection_none :: projection)

    elseif (choice_projection == projection_choice%oblique_stereographic_NorthAmerica()) then

      allocate( type_projection_oblique_stereographic :: projection)
      select type(proj => projection)
      class is (type_projection_oblique_stereographic)
        call proj%create( &
          oblique_stereographic_lambda_M_deg_NAM, &
          oblique_stereographic_phi_M_deg_NAM, &
          oblique_stereographic_beta_stereo_deg_NAM, &
          earth_radius)
      end select

    elseif (choice_projection == projection_choice%oblique_stereographic_Eurasia()) then

      allocate( type_projection_oblique_stereographic :: projection)
      select type(proj => projection)
      class is (type_projection_oblique_stereographic)
        call proj%create( &
          oblique_stereographic_lambda_M_deg_EAS, &
          oblique_stereographic_phi_M_deg_EAS, &
          oblique_stereographic_beta_stereo_deg_EAS, &
          earth_radius)
      end select

    elseif (choice_projection == projection_choice%oblique_stereographic_Greenland()) then

      allocate( type_projection_oblique_stereographic :: projection)
      select type(proj => projection)
      class is (type_projection_oblique_stereographic)
        call proj%create( &
          oblique_stereographic_lambda_M_deg_GRL, &
          oblique_stereographic_phi_M_deg_GRL, &
          oblique_stereographic_beta_stereo_deg_GRL, &
          earth_radius)
      end select

    elseif (choice_projection == projection_choice%oblique_stereographic_Antarctica()) then

      allocate( type_projection_oblique_stereographic :: projection)
      select type(proj => projection)
      class is (type_projection_oblique_stereographic)
        call proj%create( &
          oblique_stereographic_lambda_M_deg_ANT, &
          oblique_stereographic_phi_M_deg_ANT, &
          oblique_stereographic_beta_stereo_deg_ANT, &
          earth_radius)
      end select

    else
      call crash('invalid choice_projection "' // trim( choice_projection%str()) // '"')
    end if

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine create_projection

  function create_projection_choice_from_string( self, str) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    character(len=*),                      intent(in) :: str
    type(type_projection_choice)                      :: res
    select case (str)
    case default
      call crash("invalid projection choice '" // trim( str) // "'")
    case ('none')
      res = self%none()
    case ('oblique_stereographic_NorthAmerica')
      res = self%oblique_stereographic_NorthAmerica()
    case ('oblique_stereographic_Eurasia')
      res = self%oblique_stereographic_Eurasia()
    case ('oblique_stereographic_Greenland')
      res = self%oblique_stereographic_Greenland()
    case ('oblique_stereographic_Antarctica')
      res = self%oblique_stereographic_Antarctica()
    end select
  end function create_projection_choice_from_string

  function projection_choice_factory_none( self) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    type(type_projection_choice)                      :: res
    res%g = 0
  end function projection_choice_factory_none

  function projection_choice_factory_oblique_stereographic_NorthAmerica( self) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    type(type_projection_choice)                      :: res
    res%g = 1
  end function projection_choice_factory_oblique_stereographic_NorthAmerica

  function projection_choice_factory_oblique_stereographic_Eurasia( self) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    type(type_projection_choice)                      :: res
    res%g = 2
  end function projection_choice_factory_oblique_stereographic_Eurasia

  function projection_choice_factory_oblique_stereographic_Greenland( self) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    type(type_projection_choice)                      :: res
    res%g = 3
  end function projection_choice_factory_oblique_stereographic_Greenland

  function projection_choice_factory_oblique_stereographic_Antarctica( self) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    type(type_projection_choice)                      :: res
    res%g = 4
  end function projection_choice_factory_oblique_stereographic_Antarctica

  pure function test_projection_choice_equality( self, other) result( res)
    class(type_projection_choice), intent(in) :: self
    class(type_projection_choice), intent(in) :: other
    logical                                   :: res
    res = self%g == other%g
  end function test_projection_choice_equality

  function projection_choice_str( self) result( str)
    class(type_projection_choice), intent(in) :: self
    character(len=:), allocatable             :: str
    if (self == projection_choice%none()) then
      str = 'none'
    elseif (self == projection_choice%oblique_stereographic_NorthAmerica()) then
      str = 'oblique_stereographic_NorthAmerica'
    elseif (self == projection_choice%oblique_stereographic_Eurasia()) then
      str = 'oblique_stereographic_Eurasia'
    elseif (self == projection_choice%oblique_stereographic_Greenland()) then
      str = 'oblique_stereographic_Greenland'
    elseif (self == projection_choice%oblique_stereographic_Antarctica()) then
      str = 'oblique_stereographic_Antarctica'
    else
      call crash('invalid projection choice in projection_choice_str')
    end if
  end function projection_choice_str

end module projections_main
