submodule(transects_basic) transects_apply_maps

contains

  subroutine apply_map_mesh_vertices_to_transect_2D( self, mesh, map, d_mesh_partial, d_transect_partial)

    ! In/output variables
    class(atype_transect),  intent(in)  :: self
    type(type_mesh),        intent(in)  :: mesh
    type(type_map),         intent(in)  :: map
    real(dp), dimension(:), intent(in)  :: d_mesh_partial
    real(dp), dimension(:), intent(out) :: d_transect_partial

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_mesh_vertices_to_transect_2D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the mapping operation as a matrix multiplication
    call multiply_PETSc_matrix_with_vector_1D( map%M, d_mesh_partial, d_transect_partial)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_mesh_vertices_to_transect_2D

  subroutine apply_map_mesh_vertices_to_transect_3D( self, mesh, map, d_mesh_partial, d_transect_partial)

    ! In/output variables
    class(atype_transect),    intent(in)  :: self
    type(type_mesh),          intent(in)  :: mesh
    type(type_map),           intent(in)  :: map
    real(dp), dimension(:,:), intent(in)  :: d_mesh_partial
    real(dp), dimension(:,:), intent(out) :: d_transect_partial

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_mesh_vertices_to_transect_3D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the mapping operation as a matrix multiplication
    call multiply_PETSc_matrix_with_vector_2D( map%M, d_mesh_partial, d_transect_partial)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_mesh_vertices_to_transect_3D

  subroutine apply_map_mesh_triangles_to_transect_2D( self, mesh, map, d_mesh_partial, d_transect_partial)

    ! In/output variables
    class(atype_transect),  intent(in)  :: self
    type(type_mesh),        intent(in)  :: mesh
    type(type_map),         intent(in)  :: map
    real(dp), dimension(:), intent(in)  :: d_mesh_partial
    real(dp), dimension(:), intent(out) :: d_transect_partial

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_mesh_triangles_to_transect_2D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the mapping operation as a matrix multiplication
    call multiply_PETSc_matrix_with_vector_1D( map%M, d_mesh_partial, d_transect_partial)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_mesh_triangles_to_transect_2D

  subroutine apply_map_mesh_triangles_to_transect_3D( self, mesh, map, d_mesh_partial, d_transect_partial)

    ! In/output variables
    class(atype_transect),    intent(in)  :: self
    type(type_mesh),          intent(in)  :: mesh
    type(type_map),           intent(in)  :: map
    real(dp), dimension(:,:), intent(in)  :: d_mesh_partial
    real(dp), dimension(:,:), intent(out) :: d_transect_partial

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_mesh_triangles_to_transect_3D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the mapping operation as a matrix multiplication
    call multiply_PETSc_matrix_with_vector_2D( map%M, d_mesh_partial, d_transect_partial)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_mesh_triangles_to_transect_3D

end submodule transects_apply_maps
