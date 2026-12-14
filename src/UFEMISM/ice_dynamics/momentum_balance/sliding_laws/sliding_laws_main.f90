module sliding_laws_main

  ! Contains all the different sliding laws.

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: crash, init_routine, finalise_routine
  use model_configuration, only: C
  use mesh_basic, only: type_mesh
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use mesh_disc_apply_operators, only: map_b_a_2D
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

  public :: create_sliding_law, calc_basal_friction_coefficient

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

  subroutine calc_basal_friction_coefficient( mesh, geom, bed_roughness, u_base_b, v_base_b, &
    effective_pressure, till_yield_stress, basal_friction_coefficient)
    ! Calculate the effective basal friction coefficient using the specified sliding law

    ! In/output variables:
    type(type_mesh), target,                intent(in   ) :: mesh
    class(atype_ice_geometry_model_data),   intent(in   ) :: geom
    type(type_bed_roughness_model),         intent(in   ) :: bed_roughness
    real(dp), dimension(mesh%ti1:mesh%ti2), intent(in   ) :: u_base_b, v_base_b
    real(dp), dimension(mesh%vi1:mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(mesh%vi1:mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(mesh%vi1:mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter            :: routine_name = 'calc_basal_friction_coefficient'
    real(dp), dimension(mesh%vi1:mesh%vi2) :: u_base_a, v_base_a
    class(atype_sliding_law), allocatable  :: sliding_law

    ! Add routine to path
    call init_routine( routine_name)

    ! Map velocities from the b-grid to the a-grid
    call map_b_a_2D( mesh, u_base_b, u_base_a)
    call map_b_a_2D( mesh, v_base_b, v_base_a)

    select case (C%choice_sliding_law)
    case default
      call crash('unknown choice_sliding_law "' // trim( C%choice_sliding_law) // '"')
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

    sliding_law%mesh => mesh
    call sliding_law%calc_basal_friction_coefficient_vel_on_a( geom, bed_roughness, &
      u_base_a, u_base_b, effective_pressure, till_yield_stress, basal_friction_coefficient)

    ! Limit basal friction coefficient to improve stability
    basal_friction_coefficient = min( C%slid_beta_max, basal_friction_coefficient)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

end module sliding_laws_main
