submodule( remapping_basic) remap_and_reallocate

contains

  subroutine remap_and_reallocate_dist_2D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d)

    ! In/output variables:
    type(type_mesh), target,             intent(in   ) :: mesh_src
    type(type_Arakawa_grid),             intent(in   ) :: Arakawa_grid_src
    type(type_mesh), target,             intent(in   ) :: mesh_dst
    type(type_Arakawa_grid),             intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method),         intent(in   ) :: method
    real(dp), dimension(:), allocatable, intent(inout) :: d

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'remap_and_reallocate_dist_2D'
    type(type_map), pointer             :: map
    real(dp), dimension(:), allocatable :: d_temp

    ! Add routine to path
    call init_routine( routine_name)

    allocate( d_temp( size( d,1)), source = d)
    deallocate( d)

    ! Allocate new memory for remapped field
    if     (Arakawa_grid_dst == Arakawa_grid%a()) then
      allocate( d( mesh_dst%vi1:mesh_dst%vi2), source = NaN)
    elseif (Arakawa_grid_dst == Arakawa_grid%b()) then
      allocate( d( mesh_dst%ti1:mesh_dst%ti2), source = NaN)
    elseif (Arakawa_grid_dst == Arakawa_grid%c()) then
      allocate( d( mesh_dst%ei1:mesh_dst%ei2), source = NaN)
    else
      call crash('unsupported Arakawa grid')
    end if

    call find_in_or_add_map_to_Atlas( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_temp, d)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_and_reallocate_dist_2D

  subroutine remap_and_reallocate_dist_3D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d)

    ! In/output variables:
    type(type_mesh), target,               intent(in   ) :: mesh_src
    type(type_Arakawa_grid),               intent(in   ) :: Arakawa_grid_src
    type(type_mesh), target,               intent(in   ) :: mesh_dst
    type(type_Arakawa_grid),               intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method),           intent(in   ) :: method
    real(dp), dimension(:,:), allocatable, intent(inout) :: d

    ! Local variables:
    character(len=*), parameter           :: routine_name = 'remap_and_reallocate_dist_3D'
    type(type_map), pointer               :: map
    real(dp), dimension(:,:), allocatable :: d_temp

    ! Add routine to path
    call init_routine( routine_name)

    allocate( d_temp( size( d,1), size( d,2)), source = d)
    deallocate( d)

    ! Allocate new memory for remapped field
    if     (Arakawa_grid_dst == Arakawa_grid%a()) then
      allocate( d( mesh_dst%vi1:mesh_dst%vi2, size( d_temp,2)), source = NaN)
    elseif (Arakawa_grid_dst == Arakawa_grid%b()) then
      allocate( d( mesh_dst%ti1:mesh_dst%ti2, size( d_temp,2)), source = NaN)
    elseif (Arakawa_grid_dst == Arakawa_grid%c()) then
      allocate( d( mesh_dst%ei1:mesh_dst%ei2, size( d_temp,2)), source = NaN)
    else
      call crash('unsupported Arakawa grid')
    end if

    call find_in_or_add_map_to_Atlas( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_temp, d)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_and_reallocate_dist_3D

  subroutine remap_and_reallocate_hybrid_2D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d, wd)

    ! In/output variables:
    type(type_mesh), target,                     intent(in   ) :: mesh_src
    type(type_Arakawa_grid),                     intent(in   ) :: Arakawa_grid_src
    type(type_mesh), target,                     intent(in   ) :: mesh_dst
    type(type_Arakawa_grid),                     intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method),                 intent(in   ) :: method
    real(dp), dimension(:), contiguous, pointer, intent(inout) :: d
    type(MPI_WIN),                               intent(inout) :: wd

    ! Local variables:
    character(len=*), parameter                 :: routine_name = 'remap_and_reallocate_hybrid_2D'
    type(type_map), pointer                     :: map
    real(dp), dimension(:), contiguous, pointer :: d_temp => null()
    type(MPI_WIN)                               :: wd_temp

    ! Add routine to path
    call init_routine( routine_name)

    if     (Arakawa_grid_dst == Arakawa_grid%a()) then

      call allocate_dist_shared( d_temp, wd_temp, [mesh_src%pai_V%i1_nih, mesh_src%pai_V%i2_nih])
      d_temp( mesh_src%vi1:mesh_src%vi2) = d( mesh_src%vi1:mesh_src%vi2)
      call basic_halo_exchange( mesh_src%pai_V, d_temp)
      call reallocate_dist_shared( d, wd, [mesh_dst%pai_V%i1_nih, mesh_dst%pai_V%i2_nih])

    elseif (Arakawa_grid_dst == Arakawa_grid%b()) then

      call allocate_dist_shared( d_temp, wd_temp, [mesh_src%pai_Tri%i1_nih, mesh_src%pai_Tri%i2_nih])
      d_temp( mesh_src%ti1:mesh_src%ti2) = d( mesh_src%ti1:mesh_src%ti2)
      call basic_halo_exchange( mesh_src%pai_Tri, d_temp)
      call reallocate_dist_shared( d, wd, [mesh_dst%pai_Tri%i1_nih, mesh_dst%pai_Tri%i2_nih])

    elseif (Arakawa_grid_dst == Arakawa_grid%c()) then

      call allocate_dist_shared( d_temp, wd_temp, [mesh_src%pai_E%i1_nih, mesh_src%pai_E%i2_nih])
      d_temp( mesh_src%ei1:mesh_src%ei2) = d( mesh_src%ei1:mesh_src%ei2)
      call basic_halo_exchange( mesh_src%pai_E, d_temp)
      call reallocate_dist_shared( d, wd, [mesh_dst%pai_E%i1_nih, mesh_dst%pai_E%i2_nih])

    else
      call crash('unsupported Arakawa grid')
    end if

    call find_in_or_add_map_to_Atlas( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_temp, d)

    call deallocate_dist_shared( d_temp, wd_temp)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_and_reallocate_hybrid_2D

  subroutine remap_and_reallocate_hybrid_3D( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, d, wd)

    ! In/output variables:
    type(type_mesh), target,                       intent(in   ) :: mesh_src
    type(type_Arakawa_grid),                       intent(in   ) :: Arakawa_grid_src
    type(type_mesh), target,                       intent(in   ) :: mesh_dst
    type(type_Arakawa_grid),                       intent(in   ) :: Arakawa_grid_dst
    type(type_remapping_method),                   intent(in   ) :: method
    real(dp), dimension(:,:), contiguous, pointer, intent(inout) :: d
    type(MPI_WIN),                                 intent(inout) :: wd

    ! Local variables:
    character(len=*), parameter                   :: routine_name = 'remap_and_reallocate_hybrid_3D'
    type(type_map), pointer                       :: map
    real(dp), dimension(:,:), contiguous, pointer :: d_temp => null()
    type(MPI_WIN)                                 :: wd_temp
    integer                                       :: n2

    ! Add routine to path
    call init_routine( routine_name)

    n2 = size( d,2)

    if     (Arakawa_grid_dst == Arakawa_grid%a()) then

      call allocate_dist_shared( d_temp, wd_temp, [mesh_src%pai_V%i1_nih, mesh_src%pai_V%i2_nih], [1,n2])
      d_temp( mesh_src%vi1:mesh_src%vi2,:) = d( mesh_src%vi1:mesh_src%vi2,:)
      call basic_halo_exchange( mesh_src%pai_V, n2, d_temp)
      call reallocate_dist_shared( d, wd, [mesh_dst%pai_V%i1_nih, mesh_dst%pai_V%i2_nih], [1,n2])

    elseif (Arakawa_grid_dst == Arakawa_grid%b()) then

      call allocate_dist_shared( d_temp, wd_temp, [mesh_src%pai_Tri%i1_nih, mesh_src%pai_Tri%i2_nih], [1,n2])
      d_temp( mesh_src%ti1:mesh_src%ti2,:) = d( mesh_src%ti1:mesh_src%ti2,:)
      call basic_halo_exchange( mesh_src%pai_Tri, n2, d_temp)
      call reallocate_dist_shared( d, wd, [mesh_dst%pai_Tri%i1_nih, mesh_dst%pai_Tri%i2_nih], [1,n2])

    elseif (Arakawa_grid_dst == Arakawa_grid%c()) then

      call allocate_dist_shared( d_temp, wd_temp, [mesh_src%pai_E%i1_nih, mesh_src%pai_E%i2_nih], [1,n2])
      d_temp( mesh_src%ei1:mesh_src%ei2,:) = d( mesh_src%ei1:mesh_src%ei2,:)
      call basic_halo_exchange( mesh_src%pai_E, n2, d_temp)
      call reallocate_dist_shared( d, wd, [mesh_dst%pai_E%i1_nih, mesh_dst%pai_E%i2_nih], [1,n2])

    else
      call crash('unsupported Arakawa grid')
    end if

    call find_in_or_add_map_to_Atlas( mesh_src, Arakawa_grid_src, mesh_dst, Arakawa_grid_dst, method, map)
    call map%apply( d_temp, d)

    call deallocate_dist_shared( d_temp, wd_temp)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_and_reallocate_hybrid_3D

end submodule remap_and_reallocate