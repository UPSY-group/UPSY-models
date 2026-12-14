module sliding_law_choices

  use call_stack_and_comp_time_tracking, only: crash

  implicit none

  private

  public :: sliding_law_choice, type_sliding_law_choice, type_sliding_law_choice_factory

  type type_sliding_law_choice_factory
  contains
    procedure :: create_from_string => create_sliding_law_choice_from_string
    procedure :: no_sliding         => sliding_law_choice_factory_no_sliding
    procedure :: idealised          => sliding_law_choice_factory_idealised
    procedure :: Weertman           => sliding_law_choice_factory_Weertman
    procedure :: Coulomb            => sliding_law_choice_factory_Coulomb
    procedure :: Budd               => sliding_law_choice_factory_Budd
    procedure :: Tsai2015           => sliding_law_choice_factory_Tsai2015
    procedure :: Schoof2005         => sliding_law_choice_factory_Schoof2005
    procedure :: Zoet_Iverson       => sliding_law_choice_factory_Zoet_Iverson
  end type type_sliding_law_choice_factory

  type type_sliding_law_choice
    integer, private :: g
  contains
    procedure, private :: eq => test_sliding_law_choice_equality
    generic :: operator(==) => eq
    procedure, public :: str => sliding_law_choice_str
  end type type_sliding_law_choice

  type(type_sliding_law_choice_factory) :: sliding_law_choice

contains

  function create_sliding_law_choice_from_string( self, str) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    character(len=*),                     intent(in) :: str
    type(type_sliding_law_choice) :: res
    select case (str)
    case default
      call crash("invalid sliding law '" // trim( str) // "'")
    case ('no_sliding')
      res = self%no_sliding()
    case ('idealised')
      res = self%idealised()
    case ('Weertman')
      res = self%Weertman()
    case ('Coulomb')
      res = self%Coulomb()
    case ('Budd')
      res = self%Budd()
    case ('Tsai2015')
      res = self%Tsai2015()
    case ('Schoof2005')
      res = self%Schoof2005()
    case ('Zoet-Iverson','Zoet_Iverson')
      res = self%Zoet_Iverson()
    end select

  end function create_sliding_law_choice_from_string

  function sliding_law_choice_factory_no_sliding( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 0
  end function sliding_law_choice_factory_no_sliding

  function sliding_law_choice_factory_idealised( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 1
  end function sliding_law_choice_factory_idealised

  function sliding_law_choice_factory_Weertman( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 2
  end function sliding_law_choice_factory_Weertman

  function sliding_law_choice_factory_Coulomb( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 3
  end function sliding_law_choice_factory_Coulomb

  function sliding_law_choice_factory_Budd( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 4
  end function sliding_law_choice_factory_Budd

  function sliding_law_choice_factory_Tsai2015( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 5
  end function sliding_law_choice_factory_Tsai2015

  function sliding_law_choice_factory_Schoof2005( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 6
  end function sliding_law_choice_factory_Schoof2005

  function sliding_law_choice_factory_Zoet_Iverson( self) result( res)
    class(type_sliding_law_choice_factory), intent(in) :: self
    type(type_sliding_law_choice) :: res
    res%g = 7
  end function sliding_law_choice_factory_Zoet_Iverson

  pure function test_sliding_law_choice_equality( self, other) result( res)
    class(type_sliding_law_choice), intent(in) :: self
    class(type_sliding_law_choice), intent(in) :: other
    logical                              :: res
    res = self%g == other%g
  end function test_sliding_law_choice_equality

  function sliding_law_choice_str( self) result( str)
    class(type_sliding_law_choice), intent(in) :: self
    character(len=:), allocatable :: str
    if     (self == sliding_law_choice%no_sliding()) then
      str = 'no_sliding'
    elseif (self == sliding_law_choice%idealised()) then
      str = 'idealised'
    elseif (self == sliding_law_choice%Weertman()) then
      str = 'Weertman'
    elseif (self == sliding_law_choice%Coulomb()) then
      str = 'Coulomb'
    elseif (self == sliding_law_choice%Budd()) then
      str = 'Budd'
    elseif (self == sliding_law_choice%Tsai2015()) then
      str = 'Tsai2015'
    elseif (self == sliding_law_choice%Schoof2005()) then
      str = 'Schoof2005'
    elseif (self == sliding_law_choice%Zoet_Iverson()) then
      str = 'Zoet_Iverson'
    else
      call crash('invalid sliding law in sliding_law_choice_str')
    end if
  end function sliding_law_choice_str

end module sliding_law_choices