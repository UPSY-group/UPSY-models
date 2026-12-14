module transects_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mpi_basic, only: par
  use mpi_distributed_memory, only: partition_list
  use string_module, only: stru
  use crash_mod, only: crash
  use mesh_basic, only: type_mesh
  use remapping_types, only: type_map
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use petsc_basic, only: mat_CSR2petsc
  use mesh_utilities, only: find_containing_triangle, find_containing_vertex
  use plane_geometry, only: triangle_area
  use apply_maps, only: Atlas
  use dist_to_hybrid_mod, only: hybrid_to_dist
  use petsc_basic, only: multiply_PETSc_matrix_with_vector_1D, multiply_PETSc_matrix_with_vector_2D

  implicit none

  private

  public :: atype_transect

  type, abstract :: atype_transect

      ! Transect geometry
      character(len=:), allocatable         :: name
      real(dp)                              :: dx
      integer                               :: nV, vi1, vi2, nV_loc
      real(dp), dimension(:,:), allocatable :: V

    contains

      procedure, public  :: parse_str  => parse_transect_str
      procedure, public  :: calc_vertices_from_waypoints => calc_transect_vertices_from_waypoints

      procedure, private :: parse_transect_str_dx
      procedure, private :: parse_transect_str_source

      procedure, public  :: map_from_mesh_vertices_to_transect_2D
      procedure, public  :: map_from_mesh_vertices_to_transect_3D
      procedure, public  :: map_from_mesh_triangles_to_transect_2D
      procedure, public  :: map_from_mesh_triangles_to_transect_3D

      procedure, private :: apply_map_mesh_vertices_to_transect_2D
      procedure, private :: apply_map_mesh_vertices_to_transect_3D
      procedure, private :: apply_map_mesh_triangles_to_transect_2D
      procedure, private :: apply_map_mesh_triangles_to_transect_3D

      procedure, private :: create_map_from_mesh_vertices_to_transect_trilin
      procedure, private :: create_map_from_mesh_vertices_to_transect_nearest_neighbour
      procedure, private :: create_map_from_mesh_triangles_to_transect

  end type atype_transect

  ! Interfaces for procedures defined in submodules
  interface

    module subroutine map_from_mesh_vertices_to_transect_2D( self, mesh, d_mesh, d_transect_partial, method)
      class(atype_transect),      intent(in   ) :: self
      type(type_mesh),            intent(in   ) :: mesh
      real(dp), dimension(:    ), intent(in   ) :: d_mesh
      real(dp), dimension(:    ), intent(  out) :: d_transect_partial
      character(len=*), optional, intent(in   ) :: method
    end subroutine map_from_mesh_vertices_to_transect_2D

    module subroutine map_from_mesh_vertices_to_transect_3D( self, mesh, d_mesh, d_transect_partial, method)
      class(atype_transect),      intent(in   ) :: self
      type(type_mesh),            intent(in   ) :: mesh
      real(dp), dimension(:,:  ), intent(in   ) :: d_mesh
      real(dp), dimension(:,:  ), intent(  out) :: d_transect_partial
      character(len=*), optional, intent(in   ) :: method
    end subroutine map_from_mesh_vertices_to_transect_3D

    module subroutine map_from_mesh_triangles_to_transect_2D( self, mesh, d_mesh, d_transect_partial, method)
      class(atype_transect),      intent(in   ) :: self
      type(type_mesh),            intent(in   ) :: mesh
      real(dp), dimension(:    ), intent(in   ) :: d_mesh
      real(dp), dimension(:    ), intent(  out) :: d_transect_partial
      character(len=*), optional, intent(in   ) :: method
    end subroutine map_from_mesh_triangles_to_transect_2D

    module subroutine map_from_mesh_triangles_to_transect_3D( self, mesh, d_mesh, d_transect_partial, method)
      class(atype_transect),      intent(in   ) :: self
      type(type_mesh),            intent(in   ) :: mesh
      real(dp), dimension(:,:  ), intent(in   ) :: d_mesh
      real(dp), dimension(:,:  ), intent(  out) :: d_transect_partial
      character(len=*), optional, intent(in   ) :: method
    end subroutine map_from_mesh_triangles_to_transect_3D

    module subroutine apply_map_mesh_vertices_to_transect_2D( self, mesh, map, d_mesh_partial, d_transect_partial)
      class(atype_transect),  intent(in)  :: self
      type(type_mesh),        intent(in)  :: mesh
      type(type_map),         intent(in)  :: map
      real(dp), dimension(:), intent(in)  :: d_mesh_partial
      real(dp), dimension(:), intent(out) :: d_transect_partial
    end subroutine apply_map_mesh_vertices_to_transect_2D

    module subroutine apply_map_mesh_vertices_to_transect_3D( self, mesh, map, d_mesh_partial, d_transect_partial)
      class(atype_transect),    intent(in)  :: self
      type(type_mesh),          intent(in)  :: mesh
      type(type_map),           intent(in)  :: map
      real(dp), dimension(:,:), intent(in)  :: d_mesh_partial
      real(dp), dimension(:,:), intent(out) :: d_transect_partial
    end subroutine apply_map_mesh_vertices_to_transect_3D

    module subroutine apply_map_mesh_triangles_to_transect_2D( self, mesh, map, d_mesh_partial, d_transect_partial)
      class(atype_transect),  intent(in)  :: self
      type(type_mesh),        intent(in)  :: mesh
      type(type_map),         intent(in)  :: map
      real(dp), dimension(:), intent(in)  :: d_mesh_partial
      real(dp), dimension(:), intent(out) :: d_transect_partial
    end subroutine apply_map_mesh_triangles_to_transect_2D

    module subroutine apply_map_mesh_triangles_to_transect_3D( self, mesh, map, d_mesh_partial, d_transect_partial)
      class(atype_transect),    intent(in)  :: self
      type(type_mesh),          intent(in)  :: mesh
      type(type_map),           intent(in)  :: map
      real(dp), dimension(:,:), intent(in)  :: d_mesh_partial
      real(dp), dimension(:,:), intent(out) :: d_transect_partial
    end subroutine apply_map_mesh_triangles_to_transect_3D

    module subroutine create_map_from_mesh_vertices_to_transect_trilin( self, mesh, map)
      class(atype_transect), intent(in   ) :: self
      type(type_mesh),       intent(in   ) :: mesh
      type(type_map),        intent(inout) :: map
    end subroutine create_map_from_mesh_vertices_to_transect_trilin

    module subroutine create_map_from_mesh_vertices_to_transect_nearest_neighbour( self, mesh, map)
      class(atype_transect), intent(in   ) :: self
      type(type_mesh),       intent(in   ) :: mesh
      type(type_map),        intent(inout) :: map
    end subroutine create_map_from_mesh_vertices_to_transect_nearest_neighbour

    module subroutine create_map_from_mesh_triangles_to_transect( self, mesh, map)
      class(atype_transect), intent(in   ) :: self
      type(type_mesh),       intent(in   ) :: mesh
      type(type_map),        intent(inout) :: map
    end subroutine create_map_from_mesh_triangles_to_transect

  end interface

contains

  subroutine parse_transect_str( self, str, source, filename)

    ! The transect should be specified by a name (either one of the hard-coded options,
    ! or a direction to an external file), and a resolution, e.g.:
    !
    !   transect_str = 'positiveyaxis,dx=5e3'
    !
    ! This indicates using the hard-coded option "positiveyaxis" with a resolution of 5 km
    !
    !   transect_str = 'file:transect_MISMIP+_crossshelf.cfg,dx=2e3'
    !
    ! This indicates using the external file "transect_MISMIP+_crossshelf.cfg, with a resolution of 2 km

    ! In/output variables:
    class(atype_transect), intent(inout) :: self
    character(len=*),      intent(in   ) :: str
    character(len=*),      intent(  out) :: source
    character(len=*),      intent(  out) :: filename

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'parse_transect_str'

    ! Add routine to path
    call init_routine( routine_name)

    call self%parse_transect_str_dx( str)
    call self%parse_transect_str_source( str, source, filename)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine parse_transect_str

  subroutine parse_transect_str_dx( self, str)

    ! In/output variables:
    class(atype_transect), intent(inout) :: self
    character(len=*),      intent(in   ) :: str

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'parse_transect_str'
    integer                       :: i

    ! Add routine to path
    call init_routine( routine_name)

    i = index( str,',dx=')
    if (i==0) call crash('invalid transect string "' // trim( str) // '" - could not find resolution specification!')
    read( str( i+4:len_trim(str)),*) self%dx

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine parse_transect_str_dx

  subroutine parse_transect_str_source( self, str, source, filename)

    ! In/output variables:
    class(atype_transect), intent(inout) :: self
    character(len=*),      intent(in   ) :: str
    character(len=*),      intent(  out) :: source
    character(len=*),      intent(  out) :: filename

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'parse_transect_str_source'
    integer                       :: i
    character(len=:), allocatable :: name_sans_dx

    ! Add routine to path
    call init_routine( routine_name)

    ! Separate source and name (and filename)
    i = index( str,',dx=')
    name_sans_dx = str( 1:i-1)
    if (stru%startswith( name_sans_dx,'file:')) then
      source = 'read_from_file'
      filename = name_sans_dx( 6:len_trim( name_sans_dx))
      i = index( filename,'/',back=.true.)
      self%name = filename(i+1:len_trim(filename)-4)
    else
      source    = 'hardcoded'
      filename  = ''
      self%name = name_sans_dx
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine parse_transect_str_source

  subroutine calc_transect_vertices_from_waypoints( self, waypoints, dx)
    !< Generate transect vertices spaced dx apart along waypoints

    ! In/output variables:
    class(atype_transect),    intent(inout) :: self
    real(dp), dimension(:,:), intent(in   ) :: waypoints
    real(dp),                 intent(in   ) :: dx

    ! Local variables:
    character(len=*), parameter            :: routine_name = 'calc_transect_vertices_from_waypoints'
    real(dp), dimension(size(waypoints,1)) :: wp_dist_along_transect
    integer                                :: i_wp, n_wp
    integer                                :: i
    real(dp)                               :: dist_along_transect, dist_between_waypoints, w

    ! Add routine to path
    call init_routine( routine_name)

    n_wp = size( waypoints,1)

    ! Calculate distance along transect for all the waypoints
    wp_dist_along_transect(1) = 0._dp
    do i_wp = 2, n_wp
      wp_dist_along_transect( i_wp) = wp_dist_along_transect( i_wp-1) + &
        norm2( waypoints( i_wp,:) - waypoints( i_wp-1,:))
    end do

    ! Calculate number of transect vertices
    self%nV = floor( wp_dist_along_transect( n_wp) / dx)
    allocate( self%V( self%nV,2))

    ! Create transect vertices
    do i = 1, self%nV

      dist_along_transect = real(i-1,dp) * dx
      i_wp = 2
      do while (wp_dist_along_transect( i_wp) < dist_along_transect)
        i_wp = i_wp + 1
      end do

      dist_between_waypoints = dist_along_transect - wp_dist_along_transect( i_wp-1)
      w = dist_between_waypoints / (wp_dist_along_transect( i_wp) - wp_dist_along_transect( i_wp-1))
      self%V( i,:) = (1._dp - w) * waypoints( i_wp-1,:) + w * waypoints( i_wp,:)

    end do

    ! Parallelisation
    call partition_list( self%nV, par%i, par%n, self%vi1, self%vi2)
    self%nV_loc = self%vi2 + 1 - self%vi1

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_transect_vertices_from_waypoints

end module transects_basic