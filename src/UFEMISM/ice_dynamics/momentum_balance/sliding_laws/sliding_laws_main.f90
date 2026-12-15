module sliding_laws_main

  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use sliding_laws_basic, only: atype_sliding_law
  use sliding_law_no_sliding, only: type_sliding_law_no_sliding
  use sliding_law_idealised, only: type_sliding_law_idealised
  use sliding_law_Weertman, only: type_sliding_law_Weertman
  use sliding_law_Coulomb, only: type_sliding_law_Coulomb
  use sliding_law_Budd, only: type_sliding_law_Budd
  use sliding_law_Tsai2015, only: type_sliding_law_Tsai2015
  use sliding_law_Schoof2005, only: type_sliding_law_Schoof2005
  use sliding_law_Zoet_Iverson, only: type_sliding_law_Zoet_Iverson

  implicit none

  private

  public :: create_sliding_law

contains

  subroutine create_sliding_law( sliding_law, choice_sliding_law)
    !< Allocate a concrete implementation of a sliding law

    ! In/output variables:
    class(atype_sliding_law), allocatable, intent(inout) :: sliding_law
    character(len=*),                      intent(in   ) :: choice_sliding_law

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_sliding_law'

    ! Add routine to call stack
    call init_routine( routine_name)

    select case (choice_sliding_law)
    case default
      call crash('unknown choice_sliding_law "' // trim( choice_sliding_law) // '"')
    case ('no_sliding')
      allocate(type_sliding_law_no_sliding :: sliding_law)
    case ('idealised')
      allocate(type_sliding_law_idealised :: sliding_law)
    case ('Weertman')
      allocate(type_sliding_law_Weertman :: sliding_law)
    case ('Coulomb')
      allocate(type_sliding_law_Coulomb :: sliding_law)
    case ('Budd')
      allocate(type_sliding_law_Budd :: sliding_law)
    case ('Tsai2015')
      allocate(type_sliding_law_Tsai2015 :: sliding_law)
    case ('Schoof2005')
      allocate(type_sliding_law_Schoof2005 :: sliding_law)
    case ('Zoet-Iverson')
      allocate(type_sliding_law_Zoet_Iverson :: sliding_law)
    end select

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine create_sliding_law

end module sliding_laws_main
