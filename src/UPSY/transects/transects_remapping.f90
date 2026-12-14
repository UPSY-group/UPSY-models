submodule(transects_basic) transects_remapping

contains

  subroutine map_from_mesh_vertices_to_transect_2D( self, mesh, d_mesh, d_transect, method)

    ! In/output variables
    class(atype_transect),  intent(in   ) :: self
    type(type_mesh),        intent(in   ) :: mesh
    real(dp), dimension(:), intent(in   ) :: d_mesh
    real(dp), dimension(:), intent(  out) :: d_transect
    character(len=*),       intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter :: routine_name = 'map_from_mesh_vertices_to_transect_2D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the actual remapping operation as a sparse matrix multiplication
    select case (method)
    case default
      call crash('unknown transect remapping method "' // trim( method) // '"')
    case ('trilin')
      call multiply_CSR_matrix_with_vector_1D_wrapper( self%M_vertices_linear, &
        mesh%pai_V, d_mesh, self%pai, d_transect)
    case ('nearest_neighbour')
      call multiply_CSR_matrix_with_vector_1D_wrapper( self%M_vertices_nearest_neighbour, &
        mesh%pai_V, d_mesh, self%pai, d_transect)
    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine map_from_mesh_vertices_to_transect_2D

  subroutine map_from_mesh_vertices_to_transect_3D( self, mesh, d_mesh, d_transect, method)

    ! In/output variables
    class(atype_transect),    intent(in   ) :: self
    type(type_mesh),          intent(in   ) :: mesh
    real(dp), dimension(:,:), intent(in   ) :: d_mesh
    real(dp), dimension(:,:), intent(  out) :: d_transect
    character(len=*),         intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter :: routine_name = 'map_from_mesh_vertices_to_transect_3D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the actual remapping operation as a sparse matrix multiplication
    select case (method)
    case default
      call crash('unknown transect remapping method "' // trim( method) // '"')
    case ('trilin')
      call multiply_CSR_matrix_with_vector_2D_wrapper( self%M_vertices_linear, &
        mesh%pai_V, d_mesh, self%pai, d_transect)
    case ('nearest_neighbour')
      call multiply_CSR_matrix_with_vector_2D_wrapper( self%M_vertices_nearest_neighbour, &
        mesh%pai_V, d_mesh, self%pai, d_transect)
    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine map_from_mesh_vertices_to_transect_3D

  subroutine map_from_mesh_triangles_to_transect_2D( self, mesh, d_mesh, d_transect, method)

    ! In/output variables
    class(atype_transect),  intent(in   ) :: self
    type(type_mesh),        intent(in   ) :: mesh
    real(dp), dimension(:), intent(in   ) :: d_mesh
    real(dp), dimension(:), intent(  out) :: d_transect
    character(len=*),       intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter :: routine_name = 'map_from_mesh_triangles_to_transect_2D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the actual remapping operation as a sparse matrix multiplication
    select case (method)
    case default
      call crash('unknown transect remapping method "' // trim( method) // '"')
    case ('linear')
      call multiply_CSR_matrix_with_vector_1D_wrapper( self%M_triangles_linear, &
        mesh%pai_Tri, d_mesh, self%pai, d_transect)
    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine map_from_mesh_triangles_to_transect_2D

  subroutine map_from_mesh_triangles_to_transect_3D( self, mesh, d_mesh, d_transect, method)

    ! In/output variables
    class(atype_transect),    intent(in   ) :: self
    type(type_mesh),          intent(in   ) :: mesh
    real(dp), dimension(:,:), intent(in   ) :: d_mesh
    real(dp), dimension(:,:), intent(  out) :: d_transect
    character(len=*),         intent(in   ) :: method

    ! Local variables:
    character(len=*), parameter :: routine_name = 'map_from_mesh_triangles_to_transect_3D'

    ! Add routine to path
    call init_routine( routine_name)

    ! Perform the actual remapping operation as a sparse matrix multiplication
    select case (method)
    case default
      call crash('unknown transect remapping method "' // trim( method) // '"')
    case ('linear')
      call multiply_CSR_matrix_with_vector_2D_wrapper( self%M_triangles_linear, &
        mesh%pai_Tri, d_mesh, self%pai, d_transect)
    end select

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine map_from_mesh_triangles_to_transect_3D

  subroutine create_map_from_mesh_vertices_to_transect_trilin( self, mesh, M_CSR)

    ! In/output variables
    class(atype_transect),    intent(in   ) :: self
    type(type_mesh),          intent(in   ) :: mesh
    type(type_CSR_matrix_dp), intent(  out) :: M_CSR

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_map_from_mesh_vertices_to_transect_trilin'
    integer                     :: ncols, nrows, nrows_loc, ncols_loc, nnz_per_row_max, nnz_est_proc
    integer                     :: i
    real(dp), dimension(2)      :: p
    integer                     :: ti, via, vib, vic
    real(dp), dimension(2)      :: pa, pb, pc
    real(dp)                    :: Atri_abp, Atri_bcp, Atri_cap, Atri_abc, wa, wb, wc
    integer                     :: cola, colb, colc

    ! Add routine to path
    call init_routine( routine_name)

    ! Matrix size
    nrows           = self%nV       ! to
    nrows_loc       = self%pai%n_loc
    ncols           = mesh%nV           ! from
    ncols_loc       = mesh%nV_loc
    nnz_per_row_max = 3
    nnz_est_proc    = nnz_per_row_max * nrows_loc

    call M_CSR%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc)

    ti = 1
    do i = self%pai%i1, self%pai%i2

      p = self%V( i,:)
      call find_containing_triangle( mesh, p, ti)

      ! Calculate the trilinear interpolation weights
      via = mesh%Tri( ti,1)
      vib = mesh%Tri( ti,2)
      vic = mesh%Tri( ti,3)

      pa  = mesh%V( via,:)
      pb  = mesh%V( vib,:)
      pc  = mesh%V( vic,:)

      Atri_abp = triangle_area( pa, pb, p)
      Atri_bcp = triangle_area( pb, pc, p)
      Atri_cap = triangle_area( pc, pa, p)
      Atri_abc = Atri_abp + Atri_bcp + Atri_cap

      wa = Atri_bcp / Atri_abc
      wb = Atri_cap / Atri_abc
      wc = Atri_abp / Atri_abc

      ! Matrix columns corresponding to these three vertices
      cola = mesh%vi2n( via)
      colb = mesh%vi2n( vib)
      colc = mesh%vi2n( vic)

      ! Add to the matrix
      call M_CSR%add_entry( i, cola, wa)
      call M_CSR%add_entry( i, colb, wb)
      call M_CSR%add_entry( i, colc, wc)

    end do

    call M_CSR%finalise

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine create_map_from_mesh_vertices_to_transect_trilin

  subroutine create_map_from_mesh_vertices_to_transect_nearest_neighbour( self, mesh, M_CSR)

    ! In/output variables
    class(atype_transect),    intent(in   ) :: self
    type(type_mesh),          intent(in   ) :: mesh
    type(type_CSR_matrix_dp), intent(  out) :: M_CSR

    ! Local variables:
    character(len=*), parameter :: routine_name = 'create_map_from_mesh_vertices_to_transect_nearest_neighbour'
    integer                     :: ncols, nrows, nrows_loc, ncols_loc, nnz_per_row_max, nnz_est_proc
    integer                     :: i
    real(dp), dimension(2)      :: p
    integer                     :: vi, col

    ! Add routine to path
    call init_routine( routine_name)

    ! Matrix size
    nrows           = self%nV       ! to
    nrows_loc       = self%pai%n_loc
    ncols           = mesh%nV           ! from
    ncols_loc       = mesh%nV_loc
    nnz_per_row_max = 3
    nnz_est_proc    = nnz_per_row_max * nrows_loc

    call M_CSR%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc)

    vi = 1
    do i = self%pai%i1, self%pai%i2

      p = self%V( i,:)
      call find_containing_vertex( mesh, p, vi)

      col = mesh%vi2n( vi)

      ! Add to the matrix
      call M_CSR%add_entry( i, col, 1._dp)

    end do

    call M_CSR%finalise

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine create_map_from_mesh_vertices_to_transect_nearest_neighbour

  subroutine create_map_from_mesh_triangles_to_transect( self, mesh, M_CSR)

    ! In/output variables
    class(atype_transect),    intent(in   ) :: self
    type(type_mesh),          intent(in   ) :: mesh
    type(type_CSR_matrix_dp), intent(  out) :: M_CSR

    ! Local variables:
    character(len=*), parameter      :: routine_name = 'create_map_from_mesh_triangles_to_transect'
    integer                          :: ncols, nrows, nrows_loc, ncols_loc, nnz_per_row_max, nnz_est_proc
    integer                          :: i
    real(dp), dimension(2)           :: p
    integer                          :: vi, iti, ti, iti_nearest
    real(dp), dimension(mesh%nC_mem) :: ww
    real(dp)                         :: dist, dist_min

    ! Add routine to path
    call init_routine( routine_name)

    ! Matrix size
    nrows           = self%nV       ! to
    nrows_loc       = self%pai%n_loc
    ncols           = mesh%nTri         ! from
    ncols_loc       = mesh%nTri_loc
    nnz_per_row_max = mesh%nC_mem
    nnz_est_proc    = nnz_per_row_max * nrows_loc

    call M_CSR%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc)

    ! For all mesh_dst vertices, find the mesh_src vertex containing them
    vi = 1
    do i = self%pai%i1, self%pai%i2

      p = self%V( i,:)
      call find_containing_vertex( mesh, p, vi)

      ww          = 0._dp
      dist_min    = huge( dist_min)
      iti_nearest = 0

      do iti = 1, mesh%niTri( vi)
        ti = mesh%iTri( vi,iti)

        dist = norm2( mesh%Tricc( ti,:) - p)
        ww( iti) = 1._dp / dist**2

        if (dist < dist_min) then
          dist_min    = dist
          iti_nearest = ti
        end if

      end do

      if (dist_min < mesh%tol_dist) then
        ! p lies on a triangle circumcentre
        ww = 0._dp
        ww( iti_nearest) = 1._dp
      else
        ww = ww / sum( ww)
      end if

      do iti = 1, mesh%niTri( vi)
        ti = mesh%iTri( vi,iti)
        call M_CSR%add_entry( i, ti, ww( iti))
      end do

    end do

    call M_CSR%finalise

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine create_map_from_mesh_triangles_to_transect

end submodule transects_remapping
