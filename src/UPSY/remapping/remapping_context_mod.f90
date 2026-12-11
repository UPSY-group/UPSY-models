module remapping_context_mod

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use basic_grid_mod, only: atype_grid
  use Arakawa_grid_mod, only: type_Arakawa_grid, Arakawa_grid
  use remapping_methods, only: type_remapping_method, remapping_method
  use parallel_array_info_type, only: type_par_arr_info
  use xy_grid_basic, only: type_xy_grid
  use lonlat_grid_basic, only: type_lonlat_grid
  use mesh_basic, only: type_mesh
  use projections_main, only: projections, atype_projection

  implicit none

  private

  public :: type_remapping_context

  type :: type_remapping_context

      ! NOTE: grid_src and grid_dst are only valid while the map is being created; after
      ! that, they are nullified (the grids may go out of scope while the map stays in the
      ! Atlas). Maps are identified by the grid names, which are stored by value.
      class(atype_grid), pointer           :: grid_src          ! Source      grid (x/y-grid, lon/lat-grid, or mesh)
      character(len=1024)                  :: name_src          ! Source      grid name
      type(type_Arakawa_grid)              :: Arakawa_grid_src  ! Source      Arakawa grid
      type(type_par_arr_info)              :: pai_src           ! Source      grid data parallelisation info
      class(atype_grid), pointer           :: grid_dst          ! Destination grid
      character(len=1024)                  :: name_dst          ! Destination grid name
      type(type_Arakawa_grid)              :: Arakawa_grid_dst  ! Destination Arakawa grid
      type(type_par_arr_info)              :: pai_dst           ! Destination grid data parallelisation info
      type(type_remapping_method)          :: method            ! Remapping method (nearest-neighbour, linear, 1st order cons., 2nd order cons.)
      class(atype_projection), allocatable :: projection        ! The projection (none, oblique_stereographic_Antarctica, etc.)
      real(dp)                             :: xmin              ! The bounding box of the domain
      real(dp)                             :: xmax
      real(dp)                             :: ymin
      real(dp)                             :: ymax

    contains

      procedure, public  :: create           => create_remapping_context
      procedure, private :: set_projection   => set_remapping_context_projection
      procedure, private :: set_bounding_box => set_remapping_context_bounding_box
      procedure, public  :: eq               => test_remapping_context_equality
      generic            :: operator(==) => eq

  end type type_remapping_context

contains

  subroutine create_remapping_context( self, grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method)

    ! In/output variables:
    class(type_remapping_context), intent(inout) :: self
    class(atype_grid), target,     intent(in   ) :: grid_src
    type(type_Arakawa_grid),       intent(in   ) :: Arakawa_grid_src
    class(atype_grid), target,     intent(in   ) :: grid_dst
    type(type_Arakawa_grid),       intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method),   intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter  :: routine_name = 'create_remapping_context'

    ! Add routine to path
    call init_routine( routine_name)

    self%grid_src          => grid_src
    self%name_src          =  grid_src%name
    self%Arakawa_grid_src  =  Arakawa_grid_src
    self%grid_dst          => grid_dst
    self%name_dst          =  grid_dst%name
    self%Arakawa_grid_dst  =  Arakawa_grid_dst
    self%method            =  method

    call self%set_projection()
    call self%set_bounding_box()

    call set_remapping_context_pai( grid_src, Arakawa_grid_src, self%pai_src)
    call set_remapping_context_pai( grid_dst, Arakawa_grid_dst, self%pai_dst)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine create_remapping_context

  subroutine set_remapping_context_projection( self)

    ! In/output variables:
    class(type_remapping_context), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'set_remapping_context_projection'
    character(len=:), allocatable :: choice_projection_src
    character(len=:), allocatable :: choice_projection_dst
    character(len=:), allocatable :: choice_projection

    ! Add routine to path
    call init_routine( routine_name)

    ! Determine projection of source grid
    select type (g => self%grid_src)
    class default
      call crash('unsupported grid type')
    class is (type_xy_grid)
      choice_projection_src = g%projection%name()
    class is (type_mesh)
      choice_projection_src = g%projection%name()
    class is (type_lonlat_grid)
    end select

    ! Determine projection of destination grid
    select type (g => self%grid_dst)
    class default
      call crash('unsupported grid type')
    class is (type_xy_grid)
      choice_projection_dst = g%projection%name()
    class is (type_mesh)
      choice_projection_dst = g%projection%name()
    class is (type_lonlat_grid)
    end select

    if (allocated( choice_projection_src) .xor. allocated( choice_projection_dst)) then
      ! Only one grid has a projection (the other is therefore a lon/lat-grid); use that one
      if (allocated( choice_projection_src)) choice_projection = choice_projection_src
      if (allocated( choice_projection_dst)) choice_projection = choice_projection_dst
    elseif (allocated( choice_projection_src) .and. allocated( choice_projection_dst)) then
      ! Both grids have a projection (so they are both x/y-grids or meshes); verify that they are identical
      if (choice_projection_src /= choice_projection_dst) call crash('grids do not have the same projection')
      choice_projection = choice_projection_src
    else
      ! Neither grid has a projection (so they are both lon/lat-grids); this option is not supported
      call crash('remapping between lon/lat-grids not supported')
    end if

    self%projection = projections%create_from_str( choice_projection)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine set_remapping_context_projection

  subroutine set_remapping_context_bounding_box( self)

    ! In/output variables:
    class(type_remapping_context), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'set_remapping_context_bounding_box'

    ! Add routine to path
    call init_routine( routine_name)

    select type (grid_dst => self%grid_dst)
    class default
      call crash('unsupported grid type')
    class is (type_xy_grid)
      ! Bounding box determined by destination grid (the outer edges of its cells,
      ! as in build_from_xy_grid; xmin etc. are the outermost cell centres)
      self%xmin = grid_dst%xmin - grid_dst%dx / 2._dp
      self%xmax = grid_dst%xmax + grid_dst%dx / 2._dp
      self%ymin = grid_dst%ymin - grid_dst%dx / 2._dp
      self%ymax = grid_dst%ymax + grid_dst%dx / 2._dp
    class is (type_mesh)
    ! Bounding box determined by destination grid
      self%xmin = grid_dst%xmin
      self%xmax = grid_dst%xmax
      self%ymin = grid_dst%ymin
      self%ymax = grid_dst%ymax
    class is (type_lonlat_grid)
    ! Bounding box determined by source grid

      select type (grid_src => self%grid_src)
      class default
        call crash('unsupported grid type')
      class is (type_xy_grid)
        ! (the outer edges of its cells, as in build_from_xy_grid; xmin etc. are the outermost cell centres)
        self%xmin = grid_src%xmin - grid_src%dx / 2._dp
        self%xmax = grid_src%xmax + grid_src%dx / 2._dp
        self%ymin = grid_src%ymin - grid_src%dx / 2._dp
        self%ymax = grid_src%ymax + grid_src%dx / 2._dp
      class is (type_mesh)
      ! Bounding box determined by destination grid
        self%xmin = grid_src%xmin
        self%xmax = grid_src%xmax
        self%ymin = grid_src%ymin
        self%ymax = grid_src%ymax
      class is (type_lonlat_grid)
        call crash('remapping between lon/lat-grids not supported')
      end select

    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine set_remapping_context_bounding_box

  subroutine set_remapping_context_pai( grid, grid_Arakawa_grid, pai)

    ! In/output variables:
    class(atype_grid),       intent(in   ) :: grid
    type(type_Arakawa_grid), intent(in   ) :: grid_Arakawa_grid
    type(type_par_arr_info), intent(  out) :: pai

    ! Local variables:
    character(len=*), parameter  :: routine_name = 'set_remapping_context_pai'

    ! Add routine to path
    call init_routine( routine_name)

    select type (g => grid)
    class default
      call crash('unsupported grid type')
    class is (type_xy_grid)

      if (grid_Arakawa_grid == Arakawa_grid%a()) then
        pai = g%pai
      else
        call crash('unsupported Arakawa grid')
      end if

    class is (type_lonlat_grid)

      if (grid_Arakawa_grid == Arakawa_grid%a()) then
        pai = g%pai
      else
        call crash('unsupported Arakawa grid')
      end if

    class is (type_mesh)

      if     (grid_Arakawa_grid == Arakawa_grid%a()) then
        pai = g%pai_V
      elseif (grid_Arakawa_grid == Arakawa_grid%b()) then
        pai = g%pai_Tri
      elseif (grid_Arakawa_grid == Arakawa_grid%c()) then
        pai = g%pai_E
      else
        call crash('unsupported Arakawa grid')
      end if

    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine set_remapping_context_pai

  pure function test_remapping_context_equality( self, other) result( res)
    class(type_remapping_context), intent(in) :: self
    class(type_remapping_context), intent(in) :: other
    logical                                   :: res
    res = &
      self%name_src         == other%name_src .and. &
      self%Arakawa_grid_src == other%Arakawa_grid_src .and. &
      self%name_dst         == other%name_dst .and. &
      self%Arakawa_grid_dst == other%Arakawa_grid_dst .and. &
      self%method           == other%method
  end function test_remapping_context_equality

end module remapping_context_mod