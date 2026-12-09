module projections_main

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use parameters, only: earth_radius
  use projections_basic, only: atype_projection
  use projection_none, only: type_projection_none
  use projection_oblique_stereographic, only: &
    type_projection_oblique_stereographic_NorthAmerica, &
    type_projection_oblique_stereographic_Eurasia, &
    type_projection_oblique_stereographic_Greenland, &
    type_projection_oblique_stereographic_Antarctica

  implicit none

  private

  public :: atype_projection, type_projections_factory, projections

  type type_projections_factory
    contains
      procedure, nopass, public :: create_from_str
      procedure, nopass, public :: none                               => projections_factory_none
      procedure, nopass, public :: oblique_stereographic_NorthAmerica => projections_factory_oblique_stereographic_NorthAmerica
      procedure, nopass, public :: oblique_stereographic_Eurasia      => projections_factory_oblique_stereographic_Eurasia
      procedure, nopass, public :: oblique_stereographic_Greenland    => projections_factory_oblique_stereographic_Greenland
      procedure, nopass, public :: oblique_stereographic_Antarctica   => projections_factory_oblique_stereographic_Antarctica
  end type type_projections_factory

  type(type_projections_factory) :: projections

contains

  function create_from_str( choice_projection) result( res)
    character(len=*),         intent(in) :: choice_projection
    class(atype_projection), allocatable :: res
    select case (choice_projection)
    case default
      call crash('invalid choice_projection "' // trim( choice_projection) // '"')
    case ('none')
      res = projections_factory_none()
    case ('oblique_stereographic_NorthAmerica')
      res = projections_factory_oblique_stereographic_NorthAmerica()
    case ('oblique_stereographic_Eurasia')
      res = projections_factory_oblique_stereographic_Eurasia()
    case ('oblique_stereographic_Greenland')
      res = projections_factory_oblique_stereographic_Greenland()
    case ('oblique_stereographic_Antarctica')
      res = projections_factory_oblique_stereographic_Antarctica()
    end select
  end function create_from_str

  function projections_factory_none() result( res)
    type(type_projection_none) :: res
  end function projections_factory_none

  function projections_factory_oblique_stereographic_NorthAmerica() result( res)
    type(type_projection_oblique_stereographic_NorthAmerica) :: res
  end function projections_factory_oblique_stereographic_NorthAmerica

  function projections_factory_oblique_stereographic_Eurasia() result( res)
    type(type_projection_oblique_stereographic_Eurasia) :: res
  end function projections_factory_oblique_stereographic_Eurasia

  function projections_factory_oblique_stereographic_Greenland() result( res)
    type(type_projection_oblique_stereographic_Greenland) :: res
  end function projections_factory_oblique_stereographic_Greenland

  function projections_factory_oblique_stereographic_Antarctica() result( res)
    type(type_projection_oblique_stereographic_Antarctica) :: res
  end function projections_factory_oblique_stereographic_Antarctica

end module projections_main
