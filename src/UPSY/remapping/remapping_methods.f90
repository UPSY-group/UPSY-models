module remapping_methods

  use call_stack_and_comp_time_tracking, only: crash

  implicit none

  private

  public :: remapping_method, type_remapping_method, type_remapping_method_factory

  type type_remapping_method_factory
  contains
    procedure :: create_from_string        => create_remapping_method_from_string
    procedure :: reallocate                => remapping_method_factory_reallocate
    procedure :: nearest_neighbour         => remapping_method_factory_nearest_neighbour
    procedure :: first_order_conservative  => remapping_method_factory_first_order_conservative
    procedure :: second_order_conservative => remapping_method_factory_second_order_conservative
    procedure :: minval_over_cell          => remapping_method_factory_minval_over_cell
    procedure :: maxval_over_cell          => remapping_method_factory_maxval_over_cell
    procedure :: cdf_over_cell             => remapping_method_factory_cdf_over_cell
  end type type_remapping_method_factory

  type type_remapping_method
    integer, private :: g
  contains
    procedure, private :: eq => test_remapping_method_equality
    generic :: operator(==) => eq
    procedure, public :: str => remapping_method_str
  end type type_remapping_method

  type(type_remapping_method_factory) :: remapping_method

contains

  function create_remapping_method_from_string( self, str) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    character(len=*),                     intent(in) :: str
    type(type_remapping_method) :: res
    select case (str)
    case default
      call crash("invalid remapping method '" // trim( str) // "'")
    case ('reallocate')
      res = self%reallocate()
    case ('nearest_neighbour')
      res = self%nearest_neighbour()
    case ('1st_order_conservative','first_order_conservative')
      res = self%first_order_conservative()
    case ('2nd_order_conservative','second_order_conservative')
      res = self%second_order_conservative()
    case ('minval_over_cell')
      res = self%minval_over_cell()
    case ('maxval_over_cell')
      res = self%maxval_over_cell()
    case ('cdf_over_cell')
      res = self%cdf_over_cell()
    end select
  end function create_remapping_method_from_string

  function remapping_method_factory_reallocate( self) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 0
  end function remapping_method_factory_reallocate

  function remapping_method_factory_nearest_neighbour( self) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 1
  end function remapping_method_factory_nearest_neighbour

  function remapping_method_factory_first_order_conservative( self) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 2
  end function remapping_method_factory_first_order_conservative

  function remapping_method_factory_second_order_conservative( self) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 3
  end function remapping_method_factory_second_order_conservative

  function remapping_method_factory_minval_over_cell( self) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 4
  end function remapping_method_factory_minval_over_cell

  function remapping_method_factory_maxval_over_cell( self) result( res)
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 5
  end function remapping_method_factory_maxval_over_cell

  function remapping_method_factory_cdf_over_cell( self) result( res)
    !< Cumulative density function of the source values over each destination cell.
    !< Turns a 2-D field d(n_src) into a 3-D field d(n_dst,nbins); nbins is taken from
    !< the destination array, so the same map serves any number of bins.
    class(type_remapping_method_factory), intent(in) :: self
    type(type_remapping_method) :: res
    res%g = 6
  end function remapping_method_factory_cdf_over_cell

  pure function test_remapping_method_equality( self, other) result( res)
    class(type_remapping_method), intent(in) :: self
    class(type_remapping_method), intent(in) :: other
    logical                              :: res
    res = self%g == other%g
  end function test_remapping_method_equality

  function remapping_method_str( self) result( str)
    class(type_remapping_method), intent(in) :: self
    character(len=:), allocatable :: str
    if     (self == remapping_method%reallocate()) then
      str = 'reallocate'
    elseif (self == remapping_method%nearest_neighbour()) then
      str = 'nearest_neighbour'
    elseif (self == remapping_method%first_order_conservative()) then
      str = 'first_order_conservative'
    elseif (self == remapping_method%second_order_conservative()) then
      str = 'second_order_conservative'
    elseif (self == remapping_method%minval_over_cell()) then
      str = 'minval_over_cell'
    elseif (self == remapping_method%maxval_over_cell()) then
      str = 'maxval_over_cell'
    elseif (self == remapping_method%cdf_over_cell()) then
      str = 'cdf_over_cell'
    else
      call crash('invalid remapping method in remapping_method_str')
    end if
  end function remapping_method_str

end module remapping_methods