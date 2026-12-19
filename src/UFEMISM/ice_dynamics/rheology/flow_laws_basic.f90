module flow_laws_basic

  use precisions, only: dp
  use models_basic, only: atype_model
  use mesh_basic, only: type_mesh
  use ice_model_data, only: atype_ice_model_data
  use ice_geometry_model_data, only: atype_ice_geometry_model_data

  implicit none

  private

  public :: atype_flow_law

  type, abstract, extends( atype_model) :: atype_flow_law

    contains

      procedure(calc_flow_law_prefactors_ifc), deferred, public :: calc_flow_law_prefactors

      procedure(calc_effective_viscosity_vav_a_ifc), deferred, private :: calc_effective_viscosity_vav_a
      procedure(calc_effective_viscosity_ak_ifc),    deferred, private :: calc_effective_viscosity_ak
      procedure(calc_effective_viscosity_bks_ifc),   deferred, private :: calc_effective_viscosity_bks

      procedure, public                                  :: get_model_name
      procedure(get_flow_law_name_ifc), deferred, public :: get_flow_law_name

  end type atype_flow_law

  ! Abstract interfaces for deferred procedures
  ! ===========================================

  abstract interface

    subroutine calc_flow_law_prefactors_ifc( self, mesh, ice, geom)
      import atype_flow_law, type_mesh, atype_ice_model_data, atype_ice_geometry_model_data
      class(atype_flow_law),                intent(inout) :: self
      type(type_mesh),                      intent(in   ) :: mesh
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

    function get_flow_law_name_ifc( self) result( flow_law_name)
      import atype_flow_law
      class(atype_flow_law), intent(in) :: self
      character(len=:), allocatable     :: flow_law_name
    end function get_flow_law_name_ifc

  end interface

contains

  function get_model_name( self) result( model_name)
    class(atype_flow_law), intent(in) :: self
    character(len=:), allocatable :: model_name
    model_name = 'flow_law' // self%get_flow_law_name()
  end function get_model_name

end module flow_laws_basic
