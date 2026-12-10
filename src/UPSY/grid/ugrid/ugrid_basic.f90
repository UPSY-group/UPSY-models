module ugrid_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use ugrid_data, only: atype_ugrid_data
  use basic_grid_mod, only: atype_grid
  use Arakawa_grid_mod, only: type_Arakawa_grid, Arakawa_grid
  use mesh_basic, only: type_mesh
  use xy_grid_basic, only: type_xy_grid
  use lonlat_grid_basic, only: type_lonlat_grid
  use mpi_distributed_shared_memory, only: allocate_dist_shared, deallocate_dist_shared
  use mpi_basic, only: par, sync_node
  use plane_geometry, only: is_in_convex_polygon, convex_polygon_overlaps_box
  use floodfill_basics, only: type_floodfill
  use projections_main, only: projections, atype_projection

  implicit none

  private

  public :: type_ugrid

  type, extends(atype_ugrid_data) :: type_ugrid

      type(type_floodfill), private :: find_containing_face_floodfill

    contains

      procedure, public  :: build_from_grid
      procedure, public  :: deallocate => deallocate_ugrid
      procedure, public  :: find_containing_face
      procedure, public  :: is_in_face
      procedure, public  :: find_nearest_face_center
      procedure, public  :: get_face_as_polygon
      procedure, public  :: add_nonchecked_neighbours_to_map_and_stack

      final :: finalise

  end type type_ugrid

  ! Interfaces for procedures defined in submodules
  interface

    module subroutine build_from_mesh( ugrid, mesh, mesh_Arakawa_grid, &
      i_ugrid_to_i_grid, i_grid_to_i_ugrid)
      type(type_ugrid),                   intent(inout) :: ugrid
      type(type_mesh),                    intent(in   ) :: mesh
      type(type_Arakawa_grid),            intent(in   ) :: mesh_Arakawa_grid
      integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid
      integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid
    end subroutine build_from_mesh

    module subroutine build_from_xy_grid( ugrid, xy_grid, xy_grid_Arakawa_grid, &
      i_ugrid_to_i_grid, i_grid_to_i_ugrid)
      type(type_ugrid),                   intent(inout) :: ugrid
      type(type_xy_grid),                 intent(in   ) :: xy_grid
      type(type_Arakawa_grid),            intent(in   ) :: xy_grid_Arakawa_grid
      integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid
      integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid
    end subroutine build_from_xy_grid

    module subroutine build_from_lonlat_grid( ugrid, lonlat_grid, lonlat_grid_Arakawa_grid, &
      i_ugrid_to_i_grid, i_grid_to_i_ugrid, choice_projection, xmin, xmax, ymin, ymax)
      type(type_ugrid),                   intent(inout) :: ugrid
      type(type_lonlat_grid),             intent(in   ) :: lonlat_grid
      type(type_Arakawa_grid),            intent(in   ) :: lonlat_grid_Arakawa_grid
      integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid
      integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid
      character(len=*), optional,         intent(in   ) :: choice_projection
      real(dp),         optional,         intent(in   ) :: xmin, xmax, ymin, ymax
    end subroutine build_from_lonlat_grid

    module subroutine find_containing_face( self, p, face_index)
      class(type_ugrid),      intent(inout) :: self
      real(dp), dimension(2), intent(in   ) :: p
      integer,                intent(inout) :: face_index
    end subroutine find_containing_face

    module function is_in_face( self, face_index, p) result( isso)
      class(type_ugrid),      intent(in   ) :: self
      integer,                intent(in   ) :: face_index
      real(dp), dimension(2), intent(in   ) :: p
      logical                               :: isso
    end function is_in_face

    module subroutine find_nearest_face_center( self, p, face_index)
      class(type_ugrid),      intent(in   ) :: self
      real(dp), dimension(2), intent(in   ) :: p
      integer,                intent(inout) :: face_index
    end subroutine find_nearest_face_center

    module subroutine get_face_as_polygon( self, face_index, poly)
      class(type_ugrid),                     intent(in   ) :: self
      integer,                               intent(in   ) :: face_index
      real(dp), dimension(:,:), allocatable, intent(inout) :: poly
    end subroutine get_face_as_polygon

    module subroutine add_nonchecked_neighbours_to_map_and_stack( self, map, stack, stackN, face_index)
      class(type_ugrid),                intent(in   ) :: self
      integer,  dimension(self%nFaces), intent(inout) :: map, stack
      integer,                          intent(inout) :: stackN
      integer,                          intent(in   ) :: face_index
    end subroutine add_nonchecked_neighbours_to_map_and_stack

  end interface

contains

  subroutine build_from_grid( self, grid, grid_Arakawa_grid, &
    i_ugrid_to_i_grid, i_grid_to_i_ugrid, choice_projection, xmin, xmax, ymin, ymax)
    ! Build a ugrid object from an existing mesh, x/y-grid, or lon/lat-grid object

    ! In/output variables:
    class(type_ugrid),                  intent(inout) :: self
    class(atype_grid),                  intent(in   ) :: grid
    type(type_Arakawa_grid),            intent(in   ) :: grid_Arakawa_grid
    integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid
    integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid
    character(len=*),         optional, intent(in   ) :: choice_projection
    real(dp),                 optional, intent(in   ) :: xmin, xmax, ymin, ymax

    ! Local variables:
    character(len=*), parameter :: routine_name = 'build_from_grid'

    ! Add routine to path
    call init_routine( routine_name)

    select type (g => grid)
      class default
        call crash('unsupported grid type')
      class is (type_mesh)
        call build_from_mesh( self, g, grid_Arakawa_grid, &
          i_ugrid_to_i_grid, i_grid_to_i_ugrid)
      class is (type_xy_grid)
        call build_from_xy_grid( self, g, grid_Arakawa_grid, &
          i_ugrid_to_i_grid, i_grid_to_i_ugrid)
      class is (type_lonlat_grid)
        call build_from_lonlat_grid( self, g, grid_Arakawa_grid, &
          i_ugrid_to_i_grid, i_grid_to_i_ugrid, choice_projection, xmin, xmax, ymin, ymax)
    end select

    call self%find_containing_face_floodfill%create( &
      self%nFaces, self%face_face_connectivity_n, self%face_face_connectivity)

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = 6)

  end subroutine build_from_grid

  subroutine deallocate_ugrid( self)

    class(type_ugrid) :: self

    if (associated( self%node_coordinates        )) call deallocate_dist_shared( self%node_coordinates        , self%wnode_coordinates        )
    if (associated( self%face_coordinates        )) call deallocate_dist_shared( self%face_coordinates        , self%wface_coordinates        )
    if (associated( self%face_node_connectivity_n)) call deallocate_dist_shared( self%face_node_connectivity_n, self%wface_node_connectivity_n)
    if (associated( self%face_node_connectivity  )) call deallocate_dist_shared( self%face_node_connectivity  , self%wface_node_connectivity  )
    if (associated( self%face_face_connectivity_n)) call deallocate_dist_shared( self%face_face_connectivity_n, self%wface_face_connectivity_n)
    if (associated( self%face_face_connectivity  )) call deallocate_dist_shared( self%face_face_connectivity  , self%wface_face_connectivity  )

  end subroutine deallocate_ugrid

  subroutine finalise( ugrid)
    !< Deallocate hybrid distributed/shared components (as those are
    !< not captured by automatic finalisation)
    type(type_ugrid) :: ugrid
    call ugrid%deallocate()
  end subroutine finalise

end module ugrid_basic
