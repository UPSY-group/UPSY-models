module remapping_basic

#include <petsc/finclude/petscsys.h>

  use precisions, only: dp
  use parameters, only: NaN
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use basic_grid_mod, only: atype_grid
  use Arakawa_grid_mod, only: type_Arakawa_grid, Arakawa_grid
  use remapping_context_mod, only: type_remapping_context
  use remapping_methods, only: type_remapping_method, remapping_method, type_remapping_method_factory
  use ugrid_basic, only: type_ugrid
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use CSR_matrix_vector_multiplication, only: multiply_CSR_matrix_with_vector_1D_wrapper, &
    multiply_CSR_matrix_with_vector_2D_wrapper, CSR_matrix_vector_min_over_row, &
    CSR_matrix_vector_max_over_row, CSR_matrix_vector_CDF_over_row
  use netcdf_basic_wrappers, only: create_new_netcdf_file_for_writing, add_attribute_char, &
    close_netcdf_file
  use netcdf, only: NF90_GLOBAL
  use mesh_basic, only: type_mesh
  use xy_grid_basic, only: type_xy_grid
  use lonlat_grid_basic, only: type_lonlat_grid
  use mpi_basic, only: par
  use floodfill_basics, only: type_floodfill
  use petsc, only: PetscErrorF, tMat, MatDestroy, MatConvert, MATAIJ, MAT_INITIAL_MATRIX, &
    MatGetOwnershipRange, MatGetRow, MatRestoreRow, MatSetValues, INSERT_VALUES, &
    MatAssemblyBegin, MatAssemblyEnd, MAT_FINAL_ASSEMBLY, MatMatMult, PETSC_DEFAULT_REAL, &
    MatAXPY, DIFFERENT_NONZERO_PATTERN
  use petsc_basic, only: mat_CSR2petsc, mat_petsc2CSR
  use checksum_mod, only: checksum
  use mpi_distributed_shared_memory, only: allocate_dist_shared, reallocate_dist_shared, &
    deallocate_dist_shared
  use mpi_f08, only: MPI_WIN
  use halo_exchange_mod, only: basic_halo_exchange
  use mesh_utilities, only: calc_Voronoi_cell
  use remapping_utilities, only: allocate_remapping_CSR_matrix, calc_line_integral_matrices
  use projections_main, only: atype_projection
  use interpolation, only: remap_cons_2nd_order_1D

  implicit none

  private

  public :: type_remapping, type_map, remap_and_reallocate, remapping, &
    Atlas, find_in_or_add_map_to_Atlas, clear_all_maps_involving_this_mesh

  ! Type of a remapping object
  type :: type_map

      type(type_remapping_context) :: ct
      type(type_CSR_matrix_dp)     :: M

    contains

      procedure, public  :: create  => create_map

      procedure, private :: calc_CSR_remapping_operator_nearest_neighbour
      procedure, private :: calc_CSR_remapping_operator_first_order_conservative
      procedure, private :: calc_CSR_remapping_operator_second_order_conservative
      procedure, private :: calc_CSR_remapping_operator_overlap_pattern

      generic,   public :: apply => &
        apply_map_2D, &
        apply_map_3D, &
        apply_map_2D_to_3D
      procedure, public :: apply_map_2D
      procedure, public :: apply_map_3D
      procedure, public :: apply_map_2D_to_3D

      procedure, public :: save_as_netcdf => save_map_as_netcdf

  end type type_map

  type :: type_remapping
      type(type_remapping_method_factory) :: method
    contains

      generic,   public :: remap => &
        remap_2D, &
        remap_3D, &
        remap_2D_to_3D
      procedure, public, nopass :: remap_2D
      procedure, public, nopass :: remap_3D
      procedure, public, nopass :: remap_2D_to_3D

      procedure, public, nopass :: map_from_vertical_to_vertical_2D_ocean

      generic,   public :: remap_and_reallocate => &
        remap_and_reallocate_dist_2D, &
        remap_and_reallocate_dist_3D, &
        remap_and_reallocate_hybrid_2D, &
        remap_and_reallocate_hybrid_3D
      procedure, public, nopass :: remap_and_reallocate_dist_2D
      procedure, public, nopass :: remap_and_reallocate_dist_3D
      procedure, public, nopass :: remap_and_reallocate_hybrid_2D
      procedure, public, nopass :: remap_and_reallocate_hybrid_3D

  end type type_remapping

  ! Remapping object
  type(type_remapping) :: remapping

  ! Collection of all the maps that have already been calculated
  type(type_map), dimension(:), allocatable, target :: Atlas

  ! Interfaces for procedures defined in submodules
  interface

    module subroutine calc_CSR_remapping_operator_nearest_neighbour( self)
      class(type_map),  intent(inout) :: self
    end subroutine calc_CSR_remapping_operator_nearest_neighbour

    module subroutine calc_CSR_remapping_operator_first_order_conservative( self)
      class(type_map),  intent(inout) :: self
    end subroutine calc_CSR_remapping_operator_first_order_conservative

    module subroutine calc_CSR_remapping_operator_second_order_conservative( self)
      class(type_map),  intent(inout) :: self
    end subroutine calc_CSR_remapping_operator_second_order_conservative

    module subroutine calc_CSR_remapping_operator_overlap_pattern( self)
      class(type_map),  intent(inout) :: self
    end subroutine calc_CSR_remapping_operator_overlap_pattern

    module subroutine remap_and_reallocate_dist_2D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d)
      type(type_mesh), target,             intent(in   ) :: mesh_src
      type(type_Arakawa_grid),             intent(in   ) :: Arakawa_grid_src
      type(type_mesh), target,             intent(in   ) :: mesh_dst
      type(type_Arakawa_grid),             intent(in   ) :: Arakawa_grid_dst
      type(type_remapping_method),         intent(in   ) :: method
      real(dp), dimension(:), allocatable, intent(inout) :: d
    end subroutine remap_and_reallocate_dist_2D

    module subroutine remap_and_reallocate_dist_3D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d)
      type(type_mesh), target,               intent(in   ) :: mesh_src
      type(type_Arakawa_grid),               intent(in   ) :: Arakawa_grid_src
      type(type_mesh), target,               intent(in   ) :: mesh_dst
      type(type_Arakawa_grid),               intent(in   ) :: Arakawa_grid_dst
      type(type_remapping_method),           intent(in   ) :: method
      real(dp), dimension(:,:), allocatable, intent(inout) :: d
    end subroutine remap_and_reallocate_dist_3D

    module subroutine remap_and_reallocate_hybrid_2D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d, wd)
      type(type_mesh), target,                     intent(in   ) :: mesh_src
      type(type_Arakawa_grid),                     intent(in   ) :: Arakawa_grid_src
      type(type_mesh), target,                     intent(in   ) :: mesh_dst
      type(type_Arakawa_grid),                     intent(in   ) :: Arakawa_grid_dst
      type(type_remapping_method),                 intent(in   ) :: method
      real(dp), dimension(:), contiguous, pointer, intent(inout) :: d
      type(MPI_WIN),                               intent(inout) :: wd
    end subroutine remap_and_reallocate_hybrid_2D

    module subroutine remap_and_reallocate_hybrid_3D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d, wd)
      type(type_mesh), target,                       intent(in   ) :: mesh_src
      type(type_Arakawa_grid),                       intent(in   ) :: Arakawa_grid_src
      type(type_mesh), target,                       intent(in   ) :: mesh_dst
      type(type_Arakawa_grid),                       intent(in   ) :: Arakawa_grid_dst
      type(type_remapping_method),                   intent(in   ) :: method
      real(dp), dimension(:,:), contiguous, pointer, intent(inout) :: d
      type(MPI_WIN),                                 intent(inout) :: wd
    end subroutine remap_and_reallocate_hybrid_3D

    module subroutine apply_map_2D( self, d_src, d_dst)
      class(type_map),        intent(in   ) :: self
      real(dp), dimension(:), intent(in   ) :: d_src
      real(dp), dimension(:), intent(  out) :: d_dst
    end subroutine apply_map_2D

    module subroutine apply_map_3D( self, d_src, d_dst)
      class(type_map),          intent(in   ) :: self
      real(dp), dimension(:,:), intent(in   ) :: d_src
      real(dp), dimension(:,:), intent(  out) :: d_dst
    end subroutine apply_map_3D

    module subroutine apply_map_2D_to_3D( self, d_src, d_dst)
      class(type_map),          intent(in   ) :: self
      real(dp), dimension(:),   intent(in   ) :: d_src
      real(dp), dimension(:,:), intent(  out) :: d_dst
    end subroutine apply_map_2D_to_3D

    module subroutine map_from_vertical_to_vertical_2D_ocean( mesh, vert_src, vert_dst, d_src_partial, d_dst_partial)
      type(type_mesh),                                       intent(in   ) :: mesh
      real(dp), dimension(:),                                intent(in   ) :: vert_src
      real(dp), dimension(:),                                intent(in   ) :: vert_dst
      real(dp), dimension(mesh%vi1:mesh%vi2,size(vert_src)), intent(in   ) :: d_src_partial
      real(dp), dimension(mesh%vi1:mesh%vi2,size(vert_dst)), intent(  out) :: d_dst_partial
    end subroutine map_from_vertical_to_vertical_2D_ocean

  end interface

  ! Interface for remap_and_reallocate
  interface remap_and_reallocate
    procedure :: remap_and_reallocate_dist_2D
    procedure :: remap_and_reallocate_dist_3D
    procedure :: remap_and_reallocate_hybrid_2D
    procedure :: remap_and_reallocate_hybrid_3D
  end interface remap_and_reallocate

contains

  subroutine remap_2D( grid_src, Arakawa_grid_src, d_src, grid_dst, Arakawa_grid_dst, d_dst, method)

    ! In/output variables:
    class(atype_grid), target,   intent(in   ) :: grid_src
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_src
    real(dp), dimension(:),      intent(in   ) :: d_src
    class(atype_grid), target,   intent(in   ) :: grid_dst
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_dst
    real(dp), dimension(:),      intent(  out) :: d_dst
    type(type_remapping_method), intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter  :: routine_name = 'remap_2D'
    type(type_map), pointer      :: map

    ! Add routine to path
    call init_routine( routine_name)

    call find_in_or_add_map_to_Atlas( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_src, d_dst)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_2D

  subroutine remap_3D( grid_src, Arakawa_grid_src, d_src, grid_dst, Arakawa_grid_dst, d_dst, method)

    ! In/output variables:
    class(atype_grid), target,   intent(in   ) :: grid_src
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_src
    real(dp), dimension(:,:),    intent(in   ) :: d_src
    class(atype_grid), target,   intent(in   ) :: grid_dst
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_dst
    real(dp), dimension(:,:),    intent(  out) :: d_dst
    type(type_remapping_method), intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter  :: routine_name = 'remap_3D'
    type(type_map), pointer      :: map

    ! Add routine to path
    call init_routine( routine_name)

    call find_in_or_add_map_to_Atlas( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_src, d_dst)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_3D

  subroutine remap_2D_to_3D( grid_src, Arakawa_grid_src, d_src, grid_dst, Arakawa_grid_dst, d_dst, method)
    ! Remap a 2-D field to a 3-D field (currently only for method cdf_over_cell,
    ! which yields the cumulative density function of d_src over each destination
    ! cell, with size( d_dst,2) bins)

    ! In/output variables:
    class(atype_grid), target,   intent(in   ) :: grid_src
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_src
    real(dp), dimension(:),      intent(in   ) :: d_src
    class(atype_grid), target,   intent(in   ) :: grid_dst
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_dst
    real(dp), dimension(:,:),    intent(  out) :: d_dst
    type(type_remapping_method), intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter  :: routine_name = 'remap_2D_to_3D'
    type(type_map), pointer      :: map

    ! Add routine to path
    call init_routine( routine_name)

    call find_in_or_add_map_to_Atlas( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_src, d_dst)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_2D_to_3D

  subroutine find_in_or_add_map_to_Atlas( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method, map)
    ! Return a pointer to an existing or newly created mapping object in the Atlas

    ! In/output variables:
    class(atype_grid), target,   intent(in   ) :: grid_src
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_src
    class(atype_grid), target,   intent(in   ) :: grid_dst
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method), intent(in   ) :: method
    type(type_map), pointer,     intent(  out) :: map

    ! Local variables:
    character(len=*), parameter               :: routine_name = 'find_in_or_add_map_to_Atlas'
    type(type_remapping_context)              :: ct_desired
    integer                                   :: mi
    logical                                   :: found_it
    type(type_map), dimension(:), allocatable :: Atlas_old

    ! Add routine to path
    call init_routine( routine_name)

    ! Set up the desired remapping contect
    call ct_desired%create( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method)

    if (.not. allocated( Atlas)) then
      ! Allocate room for a single map in the Atlas, then create that map
      allocate( Atlas( 1))
      map => Atlas( 1)
      call map%create( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method)

    else

      ! See if the correct map already exists in the Atlas
      found_it = .false.
      do mi = 1, size( Atlas)
        if (Atlas(mi)%ct == ct_desired) then
          found_it = .true.
          map => Atlas( mi)
        end if
      end do

      ! If not, extend the Atlas and add a new mapping object to it
      if (.not. found_it) then
        ! Extend the Atlas by a single element
        allocate( Atlas_old( size( Atlas)), source = Atlas)
        deallocate( Atlas)
        allocate( Atlas( size( Atlas_old)+1))
        Atlas( 1: size( Atlas_old)) = Atlas_old
        deallocate( Atlas_old)
        ! Add a new mapping object
        map => Atlas( size( Atlas))
        call map%create( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method)
      end if

    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine find_in_or_add_map_to_Atlas

  subroutine create_map( self, grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method)
    ! Create a new mapping object matching the specified grids and remapping method

    ! In/output variables:
    class(type_map),             intent(inout) :: self
    class(atype_grid), target,   intent(in   ) :: grid_src
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_src
    class(atype_grid), target,   intent(in   ) :: grid_dst
    type(type_Arakawa_grid),     intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method), intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_map'

    ! Add routine to path
    call init_routine( routine_name)

    ! Set up the remapping context object
    call self%ct%create( grid_src, Arakawa_grid_src, grid_dst, Arakawa_grid_dst, method)

    if     (method == remapping_method%reallocate()) then
      ! No need to calculate an operator at all
    elseif (method == remapping_method%nearest_neighbour()) then
      call self%calc_CSR_remapping_operator_nearest_neighbour()
    elseif (method == remapping_method%first_order_conservative()) then
      call self%calc_CSR_remapping_operator_first_order_conservative()
    elseif (method == remapping_method%second_order_conservative()) then
      call self%calc_CSR_remapping_operator_second_order_conservative()
    elseif (method == remapping_method%minval_over_cell() .or. &
            method == remapping_method%maxval_over_cell() .or. &
            method == remapping_method%cdf_over_cell()) then
      call self%calc_CSR_remapping_operator_overlap_pattern()
    else
      call crash("unsupported remapping method '" // method%str() // "'")
    end if

    call checksum( self%M, 'self%M')

    ! The grids may go out of scope while this map stays in the Atlas,
    ! so don't keep pointers to them (see type_remapping_context)
    nullify( self%ct%grid_src)
    nullify( self%ct%grid_dst)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine create_map

  subroutine save_map_as_netcdf( self, filename)
    ! Save a remapping object as a NetCDF file

    ! In/output variables:
    class(type_map),  intent(in) :: self
    character(len=*), intent(in) :: filename

    ! Local variables:
    character(len=*), parameter :: routine_name = 'save_map_as_netcdf'
    integer                     :: ncid

    ! Add routine to path
    call init_routine( routine_name)

    call create_new_netcdf_file_for_writing( filename, ncid)

    call add_attribute_char( filename, ncid, NF90_GLOBAL, &
      'grid_src', trim( self%ct%name_src))
    call add_attribute_char( filename, ncid, NF90_GLOBAL, &
      'Arakawa_grid_src', trim( self%ct%Arakawa_grid_src%str()))
    call add_attribute_char( filename, ncid, NF90_GLOBAL, &
      'grid_dst', trim( self%ct%name_dst))
    call add_attribute_char( filename, ncid, NF90_GLOBAL, &
      'Arakawa_grid_dst', trim( self%ct%Arakawa_grid_dst%str()))
    call add_attribute_char( filename, ncid, NF90_GLOBAL, &
      'method', trim( self%ct%method%str()))

    call self%M%write_to_NetCDF( filename, ncid)

    call close_netcdf_file( ncid)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine save_map_as_netcdf

  subroutine clear_all_maps_involving_this_mesh( mesh)
    !< Clear all mapping objects involving a mesh by this name from the Atlas
    !< (used after a mesh update, as the mapping objects for the old mesh are useless anyway)

    ! In/output variables
    type(type_mesh), intent(in) :: mesh

    ! Local variables:
    character(len=*), parameter               :: routine_name = 'clear_all_maps_involving_this_mesh'
    integer                                   :: mi, n_keep, mi_old, mi_new
    type(type_map), dimension(:), allocatable :: Atlas_old

    ! Add routine to path
    call init_routine( routine_name)

    ! Count how many maps we want to keep
    n_keep = 0
    do mi = 1, size( Atlas,1)
      if (.not. (Atlas( mi)%ct%name_src == mesh%name .or. Atlas( mi)%ct%name_dst == mesh%name)) then
        ! This map does not involve the current mesh; it should be kept
        n_keep = n_keep + 1
      end if
    end do

    ! Save the current Atlas, and allocate a new one for just the maps not involving this mesh
    allocate( Atlas_old( size( Atlas)), source = Atlas)
    deallocate( Atlas)
    allocate( Atlas( n_keep))

    ! Copy the maps we want to keep to the new Atlas
    mi_new = 0
    do mi_old = 1, size( Atlas_old,1)
      if (.not. (Atlas_old( mi_old)%ct%name_src == mesh%name .or. Atlas_old( mi_old)%ct%name_dst == mesh%name)) then
        ! This map does not involve the current mesh; it should be kept
        mi_new = mi_new + 1
        Atlas( mi_new) = Atlas_old( mi_old)
      end if
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine clear_all_maps_involving_this_mesh

end module remapping_basic