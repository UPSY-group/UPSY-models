module sliding_laws_basic

#include <petsc/finclude/petscsys.h>

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use models_basic, only: atype_model
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use bed_roughness_model_types, only: type_bed_roughness_model
  use ice_model_data, only: atype_ice_model_data
  use model_configuration, only: C
  use mpi_distributed_memory, only: gather_to_all
  use mpi_distributed_shared_memory, only: gather_dist_shared_to_all
  use parameters, only: grav, ice_density
  use mesh_disc_apply_operators, only: map_b_a_2D
  use petsc, only: PetscErrorF, tMat, tVec, MatDestroy, VecDestroy
  use petsc_basic, only: vec_double2petsc, mat_CSR2petsc, combine_diag_scaled

  implicit none

  private

  public :: atype_sliding_law

  type, abstract, extends(atype_model) :: atype_sliding_law

    contains

      procedure, public :: calc_basal_friction_coefficient
      procedure(calc_basal_friction_coefficient_vel_on_a_ifc), deferred, public :: &
        calc_basal_friction_coefficient_vel_on_a

      procedure, public :: calc_dbeta_a_duv_base_b
      procedure(calc_dbeta_a_duv_base_a_ifc), deferred, public :: &
        calc_dbeta_a_duv_base_a

      procedure, public :: calc_uabs_base_a_regularised
      procedure, public :: apply_grounded_fractions_to_bed_roughness
      procedure, public :: extend_till_yield_stress_to_neighbours

      procedure, public                             :: get_model_name
      procedure(get_sliding_law_name_ifc), deferred :: get_sliding_law_name

  end type atype_sliding_law

  ! Abstract interfaces for deferred procedures
  ! ===========================================

  abstract interface

    subroutine calc_basal_friction_coefficient_vel_on_a_ifc( self, geom, bed_roughness, &
      uabs_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)
      import atype_sliding_law, atype_ice_geometry_model_data, type_bed_roughness_model, dp
      class(atype_sliding_law),                         intent(in   ) :: self
      class(atype_ice_geometry_model_data),             intent(in   ) :: geom
      type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: uabs_base_a
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient
    end subroutine calc_basal_friction_coefficient_vel_on_a_ifc

    subroutine calc_dbeta_a_duv_base_a_ifc( self, ice, u_base_b, v_base_b, dbeta_a_du_a, dbeta_a_dv_a)
      import atype_sliding_law, atype_ice_model_data, dp
      class(atype_sliding_law),                         intent(in   ) :: self
      class(atype_ice_model_data),                      intent(in   ) :: ice
      real(dp), dimension(:),                           intent(in   ) :: u_base_b, v_base_b
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: dbeta_a_du_a, dbeta_a_dv_a  ! Diagonals of the (nV x nV) matrices
    end subroutine calc_dbeta_a_duv_base_a_ifc

    function get_sliding_law_name_ifc( self) result( sliding_law_name)
      import atype_sliding_law
      class(atype_sliding_law), intent(in) :: self
      character(len=:), allocatable :: sliding_law_name
    end function get_sliding_law_name_ifc

  end interface

contains

  subroutine calc_basal_friction_coefficient( self, geom, bed_roughness, u_base_b, v_base_b, &
    effective_pressure, till_yield_stress, basal_friction_coefficient)

    ! In/output variables:
    class(atype_sliding_law),                         intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    type(type_bed_roughness_model),                   intent(in   ) :: bed_roughness
    real(dp), dimension(:),                           intent(in   ) :: u_base_b, v_base_b
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: effective_pressure
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: till_yield_stress
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: basal_friction_coefficient

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_basal_friction_coefficient'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: uabs_base_a
    class(atype_sliding_law), allocatable            :: sliding_law

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate regularised absolute basal velocity
    call self%calc_uabs_base_a_regularised( u_base_b, v_base_b, uabs_base_a)

    ! Calculate basal friction coefficient from the velocities on the vertices
    call self%calc_basal_friction_coefficient_vel_on_a( geom, bed_roughness, &
      uabs_base_a, effective_pressure, till_yield_stress, basal_friction_coefficient)

    ! Limit basal friction coefficient to improve stability
    basal_friction_coefficient = min( C%slid_beta_max, basal_friction_coefficient)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_basal_friction_coefficient

  subroutine calc_dbeta_a_duv_base_b( self, ice, u_base_b, v_base_b, dbeta_a_du_b, dbeta_a_dv_b)
    !< Calculate the Jacobian of the basal friction coefficient on the a-grid
    !< with respect to the basal velocities on the b-grid:
    !<   dbeta_a/du_b = diag( dbeta_a/du_a) * M_map_b_a   (and likewise for v)

    ! In/output variables:
    class(atype_sliding_law),    intent(in   ) :: self
    class(atype_ice_model_data), intent(in   ) :: ice
    real(dp), dimension(:),      intent(in   ) :: u_base_b, v_base_b
    type(tMat),                  intent(  out) :: dbeta_a_du_b, dbeta_a_dv_b  ! (nV x nTri)

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_dbeta_a_duv_base_b'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: dbeta_du_a, dbeta_dv_a
    type(tMat)                                       :: M_map_b_a
    type(tVec)                                       :: dbeta_du_a_vec, dbeta_dv_a_vec
    integer                                          :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    call self%calc_dbeta_a_duv_base_a( ice, u_base_b, v_base_b, dbeta_du_a, dbeta_dv_a)

    call vec_double2petsc( self%mesh%pai_V, dbeta_du_a, dbeta_du_a_vec)
    call vec_double2petsc( self%mesh%pai_V, dbeta_dv_a, dbeta_dv_a_vec)

    call mat_CSR2petsc( self%mesh%M_map_b_a, M_map_b_a)

    call combine_diag_scaled( M_map_b_a, dbeta_du_a_vec, 1._dp, dbeta_a_du_b)
    call combine_diag_scaled( M_map_b_a, dbeta_dv_a_vec, 1._dp, dbeta_a_dv_b)

    PetscCall( MatDestroy( M_map_b_a, ierr))
    PetscCall( VecDestroy( dbeta_du_a_vec, ierr))
    PetscCall( VecDestroy( dbeta_dv_a_vec, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_dbeta_a_duv_base_b

  subroutine calc_uabs_base_a_regularised( self, u_base_b, v_base_b, uabs_base_a)

    ! In/output variables:
    class(atype_sliding_law),                         intent(in   ) :: self
    real(dp), dimension(:),                           intent(in   ) :: u_base_b
    real(dp), dimension(:),                           intent(in   ) :: v_base_b
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: uabs_base_a

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_uabs_base_a_regularised'
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: u_base_a
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2) :: v_base_a
    integer                                          :: vi

    ! Add routine to path
    call init_routine( routine_name)

    ! Map velocities from the b-grid to the a-grid
    call map_b_a_2D( self%mesh, u_base_b, u_base_a)
    call map_b_a_2D( self%mesh, v_base_b, v_base_a)

    do vi = self%mesh%vi1, self%mesh%vi2
      ! Include a normalisation term following Bueler & Brown (2009) to prevent divide-by-zero errors.
      uabs_base_a( vi) = sqrt( C%slid_delta_v**2 + u_base_a( vi)**2 + v_base_a( vi)**2)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_uabs_base_a_regularised

  subroutine apply_grounded_fractions_to_bed_roughness( self, geom, bed_roughness, bed_roughness_applied)
    ! Scale the bed roughness with the grounded fractions

    ! In/output variables:
    class(atype_sliding_law),                         intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: bed_roughness
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: bed_roughness_applied

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_grounded_fractions_to_bed_roughness'
    integer                     :: vi
    real(dp)                    :: weight_gr, exponent_hi, exponent_hs, exponent_gr

    ! Add routine to path
    call init_routine( routine_name)

    ! Check if this is actually wanted
    if (.not. C%do_subgrid_friction_on_A_grid) then
      bed_roughness_applied( self%mesh%vi1:self%mesh%vi2) = bed_roughness( self%mesh%vi1:self%mesh%vi2)
      call finalise_routine( routine_name)
      return
    end if

    do vi = self%mesh%vi1, self%mesh%vi2

      ! Initialise grounded area fraction weight
      weight_gr = 1._dp

      ! Compute exponent for this vertex's weight based on ice thickness
      exponent_hi = log10( max( 1._dp, geom%Hi( vi)))
      ! Compute exponent for this vertex's weight based on surface gradients
      exponent_hs = geom%Hs_slope( vi) / 0.005_dp
      ! Compute final exponent for this vertex's weight
      exponent_gr = max( 0._dp, exponent_hi - exponent_hs)

      ! Compute a weight based on the grounded area fractions
      if (geom%mask_gl_gr( vi)) then
        weight_gr = geom%fraction_gr( vi)**exponent_gr

      elseif (geom%mask_cf_gr( vi)) then
        weight_gr = geom%fraction_gr( vi)**exponent_gr

      elseif (geom%mask_gl_fl( vi)) then
        weight_gr = geom%fraction_gr( vi)**exponent_gr

      elseif (geom%mask_grounded_ice( vi)) then
        weight_gr = 1._dp

      elseif (geom%mask_floating_ice( vi)) then
        weight_gr = 0._dp

      elseif (geom%mask_icefree_ocean( vi)) then
        weight_gr = 0._dp

      end if

      ! Just in case
      weight_gr = min( 1._dp, max( 0._dp, weight_gr))

      ! Compute till friction angle accounting for grounded area fractions
      bed_roughness_applied( vi) = bed_roughness(vi) * weight_gr

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_grounded_fractions_to_bed_roughness

  subroutine extend_till_yield_stress_to_neighbours( self, geom, till_yield_stress)
    ! Extend till yield stress over ice-free land neighbours

    ! In/output variables:
    class(atype_sliding_law),                         intent(in   ) :: self
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(inout) :: till_yield_stress

    ! Local variables:
    character(len=*), parameter       :: routine_name = 'extend_till_yield_stress_to_neighbours'
    integer                           :: vi, ci, vc
    real(dp)                          :: min_neighbour
    logical,  dimension(self%mesh%nV) :: mask_grounded_ice_tot
    real(dp), dimension(self%mesh%nV) :: till_yield_stress_tot
    logical                           :: found_grounded_neighbour

    ! Add routine to path
    call init_routine( routine_name)

    ! Gather data from all processes
    call gather_dist_shared_to_all( self%mesh%pai_V, geom%mask_grounded_ice, mask_grounded_ice_tot)
    call gather_to_all( till_yield_stress, till_yield_stress_tot)

    do vi = self%mesh%vi1, self%mesh%vi2

      ! Skip if not ice-free land
      if (.not. geom%mask_icefree_land( vi)) cycle

      ! Initialise
      found_grounded_neighbour = .false.

      ! Initialise with default values and assume a till yield
      ! stress equivalent to a column of ice of 1000 metres
      ! with no hydrology and maximum bed roughness.
      min_neighbour = 1000._dp * ice_density * grav

      ! Check grounded neighbours
      do ci = 1, self%mesh%nC( vi)
        vc = self%mesh%C( vi, ci)
        if (mask_grounded_ice_tot( vc)) then
          min_neighbour = min( min_neighbour, till_yield_stress_tot( vc))
          found_grounded_neighbour = .true.
        end if
      end do

      if (found_grounded_neighbour) then
        ! Use the minimum value among neighbours
        till_yield_stress( vi) = min_neighbour
      else
        ! Use a default minimum value to avoid 0 friction
        till_yield_stress( vi) = C%Hi_min * ice_density * grav
      end if

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine extend_till_yield_stress_to_neighbours

  function get_model_name( self) result( model_name)
    class(atype_sliding_law), intent(in) :: self
    character(len=:), allocatable :: model_name
    model_name = 'sliding_law_' // self%get_sliding_law_name()
  end function get_model_name

end module sliding_laws_basic