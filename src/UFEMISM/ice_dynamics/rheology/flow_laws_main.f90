module flow_laws_main

  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use flow_laws_basic, only: atype_flow_law
  use flow_law_Glen, only: type_flow_law_Glen

  implicit none

  private

  public :: create_flow_law

contains

  subroutine create_flow_law( flow_law, choice_flow_law)
    !< Allocate a concrete implementation of a flow law

    ! In/output variables:
    class(atype_flow_law), allocatable, intent(inout) :: flow_law
    character(len=*),                   intent(in   ) :: choice_flow_law

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_flow_law'

    ! Add routine to call stack
    call init_routine( routine_name)

    select case (choice_flow_law)
    case default
      call crash('unknown choice_flow_law "' // trim( choice_flow_law) // '"')
    case ('Glen')
      allocate(type_flow_law_Glen :: flow_law)
    end select

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine create_flow_law

end module flow_laws_main
