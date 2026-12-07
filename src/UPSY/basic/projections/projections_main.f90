module projections_main

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use projections_basic, only: atype_projection
  use projections_oblique_stereographic, only: type_projection_oblique_stereographic

  implicit none

  private

  public :: atype_projection, projection_choice, create_projection, type_projections

  type type_projection_choice_factory
    contains
      procedure :: create_from_string => create_projection_choice_from_string
      procedure :: oblique_stereographic => projection_choice_factory_oblique_stereographic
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

  subroutine create_projection( projection, choice_projection, &
    earth_radius, &
    oblique_stereographic_lambda_M_deg, &
    oblique_stereographic_phi_M_deg, &
    oblique_stereographic_beta_stereo_deg)

    ! In/output variables:
    class(atype_projection), allocatable, intent(inout) :: projection
    type(type_projection_choice),         intent(in   ) :: choice_projection
    real(dp),                             intent(in   ) :: earth_radius
    real(dp), optional,                   intent(in   ) :: oblique_stereographic_lambda_M_deg
    real(dp), optional,                   intent(in   ) :: oblique_stereographic_phi_M_deg
    real(dp), optional,                   intent(in   ) :: oblique_stereographic_beta_stereo_deg

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_projection'

    ! Add routine to call stack
    call init_routine( routine_name)

    if (choice_projection == projection_choice%oblique_stereographic()) then
      allocate( type_projection_oblique_stereographic :: projection)
      select type(proj => projection)
      class is (type_projection_oblique_stereographic)
        call proj%create( &
          oblique_stereographic_lambda_M_deg, &
          oblique_stereographic_phi_M_deg, &
          oblique_stereographic_beta_stereo_deg, &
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
    case ('oblique_stereographic')
      res = self%oblique_stereographic()
    end select
  end function create_projection_choice_from_string

  function projection_choice_factory_oblique_stereographic( self) result( res)
    class(type_projection_choice_factory), intent(in) :: self
    type(type_projection_choice)                      :: res
    res%g = 1
  end function projection_choice_factory_oblique_stereographic

  pure function test_projection_choice_equality( self, other) result( res)
    class(type_projection_choice), intent(in) :: self
    class(type_projection_choice), intent(in) :: other
    logical                                   :: res
    res = self%g == other%g
  end function test_projection_choice_equality

  function projection_choice_str( self) result( str)
    class(type_projection_choice), intent(in) :: self
    character(len=:), allocatable             :: str
    if (self == projection_choice%oblique_stereographic()) then
      str = 'oblique_stereographic'
    else
      call crash('invalid projection choice in projection_choice_str')
    end if
  end function projection_choice_str

end module projections_main
