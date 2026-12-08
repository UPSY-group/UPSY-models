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

  public :: atype_projection, create_projection

contains

  subroutine create_projection( projection, choice_projection)

    ! In/output variables:
    class(atype_projection), allocatable, intent(inout) :: projection
    character(len=*),                     intent(in   ) :: choice_projection

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_projection'

    ! Add routine to call stack
    call init_routine( routine_name)

    select case (choice_projection)
    case default
      call crash('invalid choice_projection "' // trim( choice_projection) // '"')
    case ('none')
      allocate( type_projection_none :: projection)
    case ('oblique_stereographic_NorthAmerica')
      allocate( type_projection_oblique_stereographic_NorthAmerica :: projection)
    case ('oblique_stereographic_Eurasia')
      allocate( type_projection_oblique_stereographic_Eurasia :: projection)
    case ('oblique_stereographic_Greenland')
      allocate( type_projection_oblique_stereographic_Greenland :: projection)
    case ('oblique_stereographic_Antarctica')
      allocate( type_projection_oblique_stereographic_Antarctica :: projection)
    end select

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine create_projection

end module projections_main
