module flow_laws_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use models_basic, only: atype_model
  use mesh_basic, only: type_mesh
  use ice_model_data, only: atype_ice_model_data
  use ice_geometry_model_data, only: atype_ice_geometry_model_data

  implicit none

  private

  public :: atype_flow_law

  type, abstract, extends( atype_model) :: atype_flow_law

    contains

      ! Procedures for model memory management and operation
      procedure, public :: allocate   => flow_law_allocate
      procedure, public :: deallocate => flow_law_deallocate
      procedure, public :: remap      => flow_law_remap

      ! Deferred procedures that must be overridden by each individual flow law model implementation
      procedure(flow_law_allocate_ifc),   deferred :: allocate_flow_law
      procedure(flow_law_deallocate_ifc), deferred :: deallocate_flow_law
      procedure(flow_law_remap_ifc),      deferred :: remap_flow_law

      ! The actual physics of the flow law
      procedure(calc_flow_law_prefactors_ifc),       deferred, public :: calc_flow_law_prefactors
      procedure(calc_effective_viscosity_vav_a_ifc), deferred, public :: calc_effective_viscosity_vav_a
      procedure(calc_effective_viscosity_ak_ifc),    deferred, public :: calc_effective_viscosity_ak
      procedure(calc_effective_viscosity_bks_ifc),   deferred, public :: calc_effective_viscosity_bks

      ! Derivatives of the effective viscosity with respect to the effective strain rate
      ! squared (for the analytical Jacobian of the momentum balance)
      procedure(calc_deta_depsilon_sq_vav_a_ifc),    deferred, public :: calc_deta_depsilon_sq_vav_a

      ! Model name
      procedure, public                                  :: get_model_name
      procedure(get_flow_law_name_ifc), deferred, public :: get_flow_law_name

  end type atype_flow_law

  ! Abstract interfaces for deferred procedures
  ! ===========================================

  abstract interface

    subroutine flow_law_allocate_ifc( self)
      import atype_flow_law
      class(atype_flow_law), intent(inout) :: self
    end subroutine flow_law_allocate_ifc

    subroutine flow_law_deallocate_ifc( self)
      import atype_flow_law
      class(atype_flow_law), intent(inout) :: self
    end subroutine flow_law_deallocate_ifc

    subroutine flow_law_remap_ifc( self, mesh_new)
      import atype_flow_law, type_mesh
      class(atype_flow_law), intent(inout) :: self
      type(type_mesh), target,    intent(in   ) :: mesh_new
    end subroutine flow_law_remap_ifc

    subroutine calc_flow_law_prefactors_ifc( self, ice, geom)
      import atype_flow_law, type_mesh, atype_ice_model_data, atype_ice_geometry_model_data
      class(atype_flow_law),                intent(inout) :: self
      class(atype_ice_model_data),          intent(in   ) :: ice
      class(atype_ice_geometry_model_data), intent(in   ) :: geom
    end subroutine calc_flow_law_prefactors_ifc

    subroutine calc_effective_viscosity_vav_a_ifc( self, &
      epsilon_sq_vav_a, epsilon_sq_0, eta_vav_a)
      import atype_flow_law, dp
      class(atype_flow_law),                            intent(in   ) :: self
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: epsilon_sq_vav_a
      real(dp),                                         intent(in   ) :: epsilon_sq_0
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: eta_vav_a
    end subroutine calc_effective_viscosity_vav_a_ifc

    subroutine calc_effective_viscosity_ak_ifc( self, &
      epsilon_sq_ak, epsilon_sq_0, eta_ak)
      import atype_flow_law, dp
      class(atype_flow_law),                                           intent(in   ) :: self
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2,1:self%mesh%nz), intent(in   ) :: epsilon_sq_ak
      real(dp),                                                        intent(in   ) :: epsilon_sq_0
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2,1:self%mesh%nz), intent(  out) :: eta_ak
    end subroutine calc_effective_viscosity_ak_ifc

    subroutine calc_effective_viscosity_bks_ifc( self, &
      epsilon_sq_bks, epsilon_sq_0, eta_bks)
      import atype_flow_law, dp
      class(atype_flow_law),                                             intent(in   ) :: self
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2,1:self%mesh%nz-1), intent(in   ) :: epsilon_sq_bks
      real(dp),                                                          intent(in   ) :: epsilon_sq_0
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2,1:self%mesh%nz-1), intent(  out) :: eta_bks
    end subroutine calc_effective_viscosity_bks_ifc

    subroutine calc_deta_depsilon_sq_vav_a_ifc( self, &
      epsilon_sq_vav_a, epsilon_sq_0, deta_depsilon_sq_vav_a)
      !< Derivative of the vertically averaged effective viscosity (as calculated by
      !< calc_effective_viscosity_vav_a, including its limits) with respect to the
      !< effective strain rate squared, i.e. d eta_vav_a / d epsilon_sq_vav_a
      import atype_flow_law, dp
      class(atype_flow_law),                            intent(in   ) :: self
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(in   ) :: epsilon_sq_vav_a
      real(dp),                                         intent(in   ) :: epsilon_sq_0
      real(dp), dimension(self%mesh%vi1:self%mesh%vi2), intent(  out) :: deta_depsilon_sq_vav_a
    end subroutine calc_deta_depsilon_sq_vav_a_ifc

    function get_flow_law_name_ifc( self) result( flow_law_name)
      import atype_flow_law
      class(atype_flow_law), intent(in) :: self
      character(len=:), allocatable     :: flow_law_name
    end function get_flow_law_name_ifc

  end interface

contains

  subroutine flow_law_allocate( self, region_name, mesh)

    ! In/output variables:
    class(atype_flow_law),   intent(inout) :: self
    character(len=*),        intent(in   ) :: region_name
    type(type_mesh), target, intent(in   ) :: mesh

    ! Local variables:
    character(len=*), parameter :: routine_name = 'flow_law_allocate'

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Allocate all the stuff that is common to all models
    call self%allocate_model( region_name, mesh)

    ! Allocate all the stuff that is common to all flow laws

    ! Allocate stuff that is specific to each individual flow law implementation
    call self%allocate_flow_law()

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine flow_law_allocate

  subroutine flow_law_deallocate( self)

    ! In/output variables:
    class(atype_flow_law), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'flow_law_deallocate'

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Deallocate stuff that is common to all models
    call self%deallocate_model()

    ! Deallocate stuff that is common to all flow laws

    ! Deallocate stuff that is specific to each individual flow law implementation
    call self%deallocate_flow_law()

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine flow_law_deallocate

  subroutine flow_law_remap( self, mesh_new)

    ! In/output variables:
    class(atype_flow_law),   intent(inout) :: self
    type(type_mesh), target, intent(in   ) :: mesh_new

    ! Local variables:
    character(len=*), parameter :: routine_name = 'flow_law_remap'

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Remap stuff that is common to all models
    call self%remap_model( mesh_new)

    ! Remap stuff that is common to all flow laws

    ! Remap stuff that is specific to each individual flow law implementation
    call self%remap_flow_law( mesh_new)

    call self%checksum()

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine flow_law_remap

  function get_model_name( self) result( model_name)
    class(atype_flow_law), intent(in) :: self
    character(len=:), allocatable :: model_name
    model_name = 'flow_law' // self%get_flow_law_name()
  end function get_model_name

end module flow_laws_basic
