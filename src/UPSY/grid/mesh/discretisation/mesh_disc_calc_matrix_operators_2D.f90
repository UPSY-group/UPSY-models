module mesh_disc_calc_matrix_operators_2D

  ! Routines for calculating 2-D matrix operators on the mesh.

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine, crash
  use mesh_basic, only: type_mesh
  use mesh_utilities, only: extend_group_single_iteration_a, extend_group_single_iteration_b, &
    extend_group_single_iteration_c
  use shape_functions, only: calc_shape_functions_2D_reg_1st_order, &
    calc_shape_functions_2D_reg_2nd_order, calc_shape_functions_2D_stag_1st_order
  use mesh_translation_tables, only: calc_field_to_vector_form_translation_tables
  use mesh_zeta, only: calc_vertical_operators_reg_1D, calc_vertical_operators_stag_1D, &
    calc_zeta_operators_tridiagonal
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use petsc_basic, only: mat_CSR2petsc

  implicit none

  private

  public :: calc_all_matrix_operators_mesh, calc_matrix_operators_mesh_a_b

contains

subroutine calc_all_matrix_operators_mesh( mesh)
  !< Calculate mapping, d/dx, and d/dy matrix operators
  !< between the a- and b-grids on the mesh

  ! In/output variables:
  type(type_mesh), intent(inout) :: mesh

  ! Local variables:
  character(len=*), parameter :: routine_name = 'calc_all_matrix_operators_mesh'

  ! Add routine to path
  call init_routine( routine_name)

  ! Matrix operators
  call calc_field_to_vector_form_translation_tables( mesh)

  call calc_matrix_operators_mesh_a_a( mesh)
  call calc_matrix_operators_mesh_a_b( mesh)

  call calc_matrix_operators_mesh_b_a( mesh)
  call calc_matrix_operators_mesh_b_b( mesh)

  call calc_matrix_operators_mesh_b_b_2nd_order( mesh)

  ! Calculate the 1-D zeta operators (needed for thermodynamics)
  call calc_vertical_operators_reg_1D(  mesh)
  call calc_vertical_operators_stag_1D( mesh)

  ! Zeta operators in tridiagonal form for efficient use in thermodynamics
  call calc_zeta_operators_tridiagonal( mesh)

  ! Finalise routine path
  call finalise_routine( routine_name, n_extra_MPI_windows_expected = 36)

end subroutine calc_all_matrix_operators_mesh

subroutine calc_matrix_operators_mesh_a_a( mesh)
  !< Calculate d/dx, and d/dy matrix operators between
  !< the a-grid (vertices) and the a-grid (vertices)

  ! In/output variables:
  type(type_mesh), intent(inout) :: mesh

  ! Local variables:
  character(len=*), parameter         :: routine_name = 'calc_matrix_operators_mesh_a_a'
  integer                             :: ncols, nrows, ncols_loc, nrows_loc, nnz_per_row_est, nnz_est_proc
  integer                             :: vi
  real(dp)                            :: x, y
  integer                             :: vj
  integer, parameter                  :: n_neighbours_min = 2
  integer,  dimension(mesh%nV)        :: map, stack
  integer                             :: stackN
  integer                             :: i
  integer                             :: n_c
  integer,  dimension(mesh%nC_mem**2) :: i_c
  real(dp), dimension(mesh%nC_mem**2) :: x_c, y_c
  real(dp)                            :: Nfx_i, Nfy_i
  real(dp), dimension(mesh%nC_mem**2) :: Nfx_c, Nfy_c
  logical                             :: succeeded
  type(type_CSR_matrix_dp)            :: M_ddx_a_a
  type(type_CSR_matrix_dp)            :: M_ddy_a_a

  ! Add routine to path
  call init_routine( routine_name)

  ! == Initialise the matrices using the native UFEMISM CSR-matrix format
  ! =====================================================================

  ! Matrix size
  ncols           = mesh%nV      ! from
  ncols_loc       = mesh%nV_loc
  nrows           = mesh%nV      ! to
  nrows_loc       = mesh%nV_loc
  nnz_per_row_est = mesh%nC_mem+1
  nnz_est_proc    = nrows_loc * nnz_per_row_est

  call M_ddx_a_a%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, &
    pai_x = mesh%pai_V, pai_y = mesh%pai_V)
  call M_ddy_a_a%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, &
    pai_x = mesh%pai_V, pai_y = mesh%pai_V)

  ! Calculate shape functions and fill them into the matrices
  ! =========================================================

  map    = 0
  stack  = 0
  stackN = 0

  do vi = mesh%vi1, mesh%vi2

    x = mesh%V( vi,1)
    y = mesh%V( vi,2)

    ! Clean up previous map
    do i = 1, stackN
      vj = stack( i)
      map( vj) = 0
    end do

    ! Initialise the list of neighbours: just vi itself
    map( vi)  = 1
    stackN    = 1
    stack( 1) = vi

    ! Extend outward until enough neighbours are found to calculate the shape functions
    do while (stackN - 1 < n_neighbours_min)
      call extend_group_single_iteration_a( mesh, map, stack, stackN)
      ! Safety
      if (stackN - 1 > size( i_c)) call crash('expanded local neighbourhood too far!')
    end do

    ! Calculate shape functions; if this fails, add more neighbours until it succeeds
    succeeded = .false.
    do while (.not. succeeded)

      ! Get the coordinates of the neighbours
      n_c = 0
      do i = 1, stackN
        if (n_c == size( i_c)) exit
        vj = stack( i)
        if (vj == vi) cycle
        n_c = n_c + 1
        i_c( n_c) = vj
        x_c( n_c) = mesh%V( vj,1)
        y_c( n_c) = mesh%V( vj,2)
      end do

      ! Calculate shape functions
      call calc_shape_functions_2D_reg_1st_order( x, y, &
        n_c, x_c, y_c, Nfx_i, Nfy_i, Nfx_c, Nfy_c, succeeded)

      ! if the shape functions couldnt be calculated, include more neighbours and try again
      if (.not. succeeded) call extend_group_single_iteration_a( mesh, map, stack, stackN)

    end do ! do while (.not. succeeded)

    ! Fill them into the matrices

    ! Diagonal elements: shape functions for the home element
    call M_ddx_a_a%add_entry( vi, vi, Nfx_i)
    call M_ddy_a_a%add_entry( vi, vi, Nfy_i)

    ! Off-diagonal elements: shape functions for the neighbours
    do i = 1, n_c
      vj = i_c( i)
      call M_ddx_a_a%add_entry( vi, vj, Nfx_c( i))
      call M_ddy_a_a%add_entry( vi, vj, Nfy_c( i))
    end do

  end do

  ! Crop matrix memory
  call M_ddx_a_a%finalise()
  call M_ddy_a_a%finalise()

  ! Convert to PETSc matrices
  call mat_CSR2petsc( M_ddx_a_a, mesh%M_ddx_a_a)
  call mat_CSR2petsc( M_ddy_a_a, mesh%M_ddy_a_a)

  ! Finalise routine path
  call finalise_routine( routine_name)

end subroutine calc_matrix_operators_mesh_a_a

subroutine calc_matrix_operators_mesh_a_b( mesh)
  !< Calculate mapping, d/dx, and d/dy matrix operators
  !< between the a-grid (vertices) and the b-grid (triangles)

  ! In/output variables:
  type(type_mesh), intent(inout) :: mesh

  ! Local variables:
  character(len=*), parameter         :: routine_name = 'calc_matrix_operators_mesh_a_b'
  integer                             :: ncols, nrows, ncols_loc, nrows_loc, nnz_per_row_est, nnz_est_proc
  integer                             :: ti
  real(dp)                            :: x, y
  integer                             :: n, vi
  integer, parameter                  :: n_neighbours_min = 3
  integer,  dimension(mesh%nV)        :: map, stack
  integer                             :: stackN
  integer                             :: i
  integer                             :: n_c
  integer,  dimension(mesh%nC_mem**2) :: i_c
  real(dp), dimension(mesh%nC_mem**2) :: x_c, y_c
  real(dp), dimension(mesh%nC_mem**2) :: Nf_c, Nfx_c, Nfy_c
  logical                             :: succeeded
  type(type_CSR_matrix_dp)            :: M_map_a_b
  type(type_CSR_matrix_dp)            :: M_ddx_a_b
  type(type_CSR_matrix_dp)            :: M_ddy_a_b

  ! Add routine to path
  call init_routine( routine_name)

  ! == Initialise the matrices using the native UFEMISM CSR-matrix format
  ! =====================================================================

  ! Matrix size
  ncols           = mesh%nV        ! from
  ncols_loc       = mesh%nV_loc
  nrows           = mesh%nTri      ! to
  nrows_loc       = mesh%nTri_loc
  nnz_per_row_est = 3
  nnz_est_proc    = nrows_loc * nnz_per_row_est

  call M_map_a_b%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_V, pai_y = mesh%pai_Tri)
  call M_ddx_a_b%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_V, pai_y = mesh%pai_Tri)
  call M_ddy_a_b%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_V, pai_y = mesh%pai_Tri)

  ! Calculate shape functions and fill them into the matrices
  ! =========================================================

  map    = 0
  stack  = 0
  stackN = 0

  do ti = mesh%ti1, mesh%ti2

    x = mesh%TriGC( ti,1)
    y = mesh%TriGC( ti,2)

    ! Clean up previous map
    do i = 1, stackN
      vi = stack( i)
      map( vi) = 0
    end do

    ! Initialise the list of neighbours: the three vertices spanning ti
    stackN = 0
    do n = 1, 3
      vi = mesh%Tri( ti,n)
      map( vi) = 1
      stackN = stackN + 1
      stack( stackN) = vi
    end do

    ! Extend outward until enough neighbours are found to calculate the shape functions
    do while (stackN < n_neighbours_min)
      call extend_group_single_iteration_a( mesh, map, stack, stackN)
      ! Safety
      if (stackN - 1 > size( i_c)) call crash('expanded local neighbourhood too far!')
    end do

    ! Calculate shape functions; if this fails, add more neighbours until it succeeds
    succeeded = .false.
    do while (.not. succeeded)

      ! Get the coordinates of the neighbours
      n_c = 0
      do i = 1, stackN
        if (n_c == size( i_c)) exit
        vi = stack( i)
        n_c = n_c + 1
        i_c( n_c) = vi
        x_c( n_c) = mesh%V( vi,1)
        y_c( n_c) = mesh%V( vi,2)
      end do

      ! Calculate shape functions
      call calc_shape_functions_2D_stag_1st_order( x, y, &
        n_c, x_c, y_c, Nf_c, Nfx_c, Nfy_c, succeeded)

      ! if the shape functions couldnt be calculated, include more neighbours and try again
      if (.not. succeeded) call extend_group_single_iteration_a( mesh, map, stack, stackN)

    end do ! do while (.not. succeeded)

    ! Fill them into the matrices

    ! Off-diagonal elements: shape functions for the neighbours
    do i = 1, n_c
      vi = i_c( i)
      call M_map_a_b%add_entry( ti, vi, Nf_c(  i))
      call M_ddx_a_b%add_entry( ti, vi, Nfx_c( i))
      call M_ddy_a_b%add_entry( ti, vi, Nfy_c( i))
    end do

  end do

  ! Crop matrix memory
  call M_map_a_b%finalise()
  call M_ddx_a_b%finalise()
  call M_ddy_a_b%finalise()

  ! Convert to PETSc matrices
  call mat_CSR2petsc( M_map_a_b, mesh%M_map_a_b)
  call mat_CSR2petsc( M_ddx_a_b, mesh%M_ddx_a_b)
  call mat_CSR2petsc( M_ddy_a_b, mesh%M_ddy_a_b)

  ! Finalise routine path
  call finalise_routine( routine_name)

end subroutine calc_matrix_operators_mesh_a_b

subroutine calc_matrix_operators_mesh_b_a( mesh)
  !< Calculate mapping, d/dx, and d/dy matrix operators
  !< between the b-grid (triangles) and the a-grid (vertices)

  ! In/output variables:
  type(type_mesh), intent(inout) :: mesh

  ! Local variables:
  character(len=*), parameter         :: routine_name = 'calc_matrix_operators_mesh_b_a'
  integer                             :: ncols, nrows, ncols_loc, nrows_loc, nnz_per_row_est, nnz_est_proc
  integer                             :: vi
  real(dp)                            :: x, y
  integer                             :: iti, ti
  integer, parameter                  :: n_neighbours_min = 3
  integer,  dimension(mesh%nTri)      :: map, stack
  integer                             :: stackN
  integer                             :: i
  integer                             :: n_c
  integer,  dimension(mesh%nC_mem**2) :: i_c
  real(dp), dimension(mesh%nC_mem**2) :: x_c, y_c
  real(dp), dimension(mesh%nC_mem**2) :: Nf_c, Nfx_c, Nfy_c
  logical                             :: succeeded
  type(type_CSR_matrix_dp)            :: M_map_b_a
  type(type_CSR_matrix_dp)            :: M_ddx_b_a
  type(type_CSR_matrix_dp)            :: M_ddy_b_a

  ! Add routine to path
  call init_routine( routine_name)

  ! == Initialise the matrices using the native UFEMISM CSR-matrix format
  ! =====================================================================

  ! Matrix size
  ncols           = mesh%nTri    ! from
  ncols_loc       = mesh%nTri_loc
  nrows           = mesh%nV      ! to
  nrows_loc       = mesh%nV_loc
  nnz_per_row_est = mesh%nC_mem+1
  nnz_est_proc    = nrows_loc * nnz_per_row_est

  call M_map_b_a%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_V)
  call M_ddx_b_a%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_V)
  call M_ddy_b_a%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_V)

  ! Calculate shape functions and fill them into the matrices
  ! =========================================================

  map    = 0
  stack  = 0
  stackN = 0

  do vi = mesh%vi1, mesh%vi2

    x = mesh%V( vi,1)
    y = mesh%V( vi,2)

    ! Clean up previous map
    do i = 1, stackN
      ti = stack( i)
      map( ti) = 0
    end do

    ! Initialise the list of neighbours: all the triangles surrounding vi
    stackN = 0
    do iti = 1, mesh%niTri( vi)
      ti = mesh%iTri( vi,iti)
      map( ti) = 1
      stackN = stackN + 1
      stack( stackN) = ti
    end do

    ! Extend outward until enough neighbours are found to calculate the shape functions
    do while (stackN < n_neighbours_min)
      call extend_group_single_iteration_b( mesh, map, stack, stackN)
      ! Safety
      if (stackN - 1 > size( i_c)) call crash('expanded local neighbourhood too far!')
    end do

    ! Calculate shape functions; if this fails, add more neighbours until it succeeds
    succeeded = .false.
    do while (.not. succeeded)

      ! Get the coordinates of the neighbours
      n_c = 0
      do i = 1, stackN
        if (n_c == size( i_c)) exit
        ti = stack( i)
        n_c = n_c + 1
        i_c( n_c) = ti
        x_c( n_c) = mesh%TriGC( ti,1)
        y_c( n_c) = mesh%TriGC( ti,2)
      end do

      ! Calculate shape functions
      call calc_shape_functions_2D_stag_1st_order( x, y, &
        n_c, x_c, y_c, Nf_c, Nfx_c, Nfy_c, succeeded)

      ! if the shape functions couldnt be calculated, include more neighbours and try again
      if (.not. succeeded) call extend_group_single_iteration_b( mesh, map, stack, stackN)

    end do ! do while (.not. succeeded)

    ! Fill them into the matrices

    ! Off-diagonal elements: shape functions for the neighbours
    do i = 1, n_c
      ti = i_c( i)
      call M_map_b_a%add_entry( vi, ti, Nf_c(  i))
      call M_ddx_b_a%add_entry( vi, ti, Nfx_c( i))
      call M_ddy_b_a%add_entry( vi, ti, Nfy_c( i))
    end do

  end do

  ! Crop matrix memory
  call M_map_b_a%finalise()
  call M_ddx_b_a%finalise()
  call M_ddy_b_a%finalise()

  ! Convert to PETSc matrices
  call mat_CSR2petsc( M_map_b_a, mesh%M_map_b_a)
  call mat_CSR2petsc( M_ddx_b_a, mesh%M_ddx_b_a)
  call mat_CSR2petsc( M_ddy_b_a, mesh%M_ddy_b_a)

  ! Finalise routine path
  call finalise_routine( routine_name)

end subroutine calc_matrix_operators_mesh_b_a

subroutine calc_matrix_operators_mesh_b_b( mesh)
  !< Calculate d/dx, and d/dy matrix operators between
  !< the b-grid (triangles) and the b-grid (triangles)

  ! In/output variables:
  type(type_mesh), intent(inout) :: mesh

  ! Local variables:
  character(len=*), parameter         :: routine_name = 'calc_matrix_operators_mesh_b_b'
  integer                             :: ncols, nrows, ncols_loc, nrows_loc, nnz_per_row_est, nnz_est_proc
  integer                             :: ti
  real(dp)                            :: x, y
  integer                             :: tj
  integer, parameter                  :: n_neighbours_min = 2
  integer,  dimension(mesh%nTri)      :: map, stack
  integer                             :: stackN
  integer                             :: i
  integer                             :: n_c
  integer,  dimension(mesh%nC_mem**2) :: i_c
  real(dp), dimension(mesh%nC_mem**2) :: x_c, y_c
  real(dp)                            :: Nfx_i, Nfy_i
  real(dp), dimension(mesh%nC_mem**2) :: Nfx_c, Nfy_c
  logical                             :: succeeded
  type(type_CSR_matrix_dp)            :: M_ddx_b_b
  type(type_CSR_matrix_dp)            :: M_ddy_b_b

  ! Add routine to path
  call init_routine( routine_name)

  ! == Initialise the matrices using the native UFEMISM CSR-matrix format
  ! =====================================================================

  ! Matrix size
  ncols           = mesh%nTri    ! from
  ncols_loc       = mesh%nTri_loc
  nrows           = mesh%nTri    ! to
  nrows_loc       = mesh%nTri_loc
  nnz_per_row_est = mesh%nC_mem+1
  nnz_est_proc    = nrows_loc * nnz_per_row_est

  call M_ddx_b_b%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)
  call M_ddy_b_b%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)

  ! Calculate shape functions and fill them into the matrices
  ! =========================================================

  map    = 0
  stack  = 0
  stackN = 0

  do ti = mesh%ti1, mesh%ti2

    x = mesh%TriGC( ti,1)
    y = mesh%TriGC( ti,2)

    ! Clean up previous map
    do i = 1, stackN
      tj = stack( i)
      map( tj) = 0
    end do

    ! Initialise the list of neighbours: just ti itself
    map( ti)  = 1
    stackN    = 1
    stack( 1) = ti

    ! Extend outward until enough neighbours are found to calculate the shape functions
    do while (stackN - 1 < n_neighbours_min)
      call extend_group_single_iteration_b( mesh, map, stack, stackN)
      ! Safety
      if (stackN - 1 > size( i_c)) call crash('expanded local neighbourhood too far!')
    end do

    ! Calculate shape functions; if this fails, add more neighbours until it succeeds
    succeeded = .false.
    do while (.not. succeeded)

      ! Get the coordinates of the neighbours
      n_c = 0
      do i = 1, stackN
        if (n_c == size( i_c)) exit
        tj = stack( i)
        if (tj == ti) cycle
        n_c = n_c + 1
        i_c( n_c) = tj
        x_c( n_c) = mesh%TriGC( tj,1)
        y_c( n_c) = mesh%TriGC( tj,2)
      end do

      ! Calculate shape functions
      call calc_shape_functions_2D_reg_1st_order( x, y, &
        n_c, x_c, y_c, Nfx_i, Nfy_i, Nfx_c, Nfy_c, succeeded)

      ! if the shape functions couldnt be calculated, include more neighbours and try again
      if (.not. succeeded) call extend_group_single_iteration_b( mesh, map, stack, stackN)

    end do ! do while (.not. succeeded)

    ! Fill them into the matrices

    ! Diagonal elements: shape functions for the home element
    call M_ddx_b_b%add_entry( ti, ti, Nfx_i)
    call M_ddy_b_b%add_entry( ti, ti, Nfy_i)

    ! Off-diagonal elements: shape functions for the neighbours
    do i = 1, n_c
      tj = i_c( i)
      call M_ddx_b_b%add_entry( ti, tj, Nfx_c( i))
      call M_ddy_b_b%add_entry( ti, tj, Nfy_c( i))
    end do

  end do

  ! Crop matrix memory
  call M_ddx_b_b%finalise()
  call M_ddy_b_b%finalise()

  ! Convert to PETSc matrices
  call mat_CSR2petsc( M_ddx_b_b, mesh%M_ddx_b_b)
  call mat_CSR2petsc( M_ddy_b_b, mesh%M_ddy_b_b)

  ! Finalise routine path
  call finalise_routine( routine_name)

end subroutine calc_matrix_operators_mesh_b_b

subroutine calc_matrix_operators_mesh_b_b_2nd_order( mesh)
  !< Calculate 2nd-order accurate d/dx, d/dy, d2/dx2, d2/dxdy, and d2/dy2
  !< matrix operators between the b-grid (triangles) and the b-grid (triangles)

  ! In/output variables:
  type(type_mesh), intent(inout) :: mesh

  ! Local variables:
  character(len=*), parameter         :: routine_name = 'calc_matrix_operators_mesh_b_b_2nd_order'
  integer                             :: ncols, nrows, ncols_loc, nrows_loc, nnz_per_row_est, nnz_est_proc
  integer                             :: ti
  real(dp)                            :: x, y
  integer                             :: tj
  integer, parameter                  :: n_neighbours_min = 5
  integer,  dimension(mesh%nTri)      :: map, stack
  integer                             :: stackN
  integer                             :: i
  integer                             :: n_c
  integer,  dimension(mesh%nC_mem**2) :: i_c
  real(dp), dimension(mesh%nC_mem**2) :: x_c, y_c
  real(dp)                            :: Nfx_i, Nfy_i, Nfxx_i, Nfxy_i, Nfyy_i
  real(dp), dimension(mesh%nC_mem**2) :: Nfx_c, Nfy_c, Nfxx_c, Nfxy_c, Nfyy_c
  logical                             :: succeeded
  type(type_CSR_matrix_dp)            :: M2_ddx_b_b
  type(type_CSR_matrix_dp)            :: M2_ddy_b_b
  type(type_CSR_matrix_dp)            :: M2_d2dx2_b_b
  type(type_CSR_matrix_dp)            :: M2_d2dxdy_b_b
  type(type_CSR_matrix_dp)            :: M2_d2dy2_b_b

  ! Add routine to path
  call init_routine( routine_name)

  ! == Initialise the matrices using the native UFEMISM CSR-matrix format
  ! =====================================================================

  ! Matrix size
  ncols           = mesh%nTri    ! from
  ncols_loc       = mesh%nTri_loc
  nrows           = mesh%nTri    ! to
  nrows_loc       = mesh%nTri_loc
  nnz_per_row_est = mesh%nC_mem+1
  nnz_est_proc    = nrows_loc * nnz_per_row_est

  call M2_ddx_b_b%allocate   ( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)
  call M2_ddy_b_b%allocate   ( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)
  call M2_d2dx2_b_b%allocate ( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)
  call M2_d2dxdy_b_b%allocate( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)
  call M2_d2dy2_b_b%allocate ( nrows, ncols, nrows_loc, ncols_loc, nnz_est_proc, pai_x = mesh%pai_Tri, pai_y = mesh%pai_Tri)

  ! Calculate shape functions and fill them into the matrices
  ! =========================================================

  map    = 0
  stack  = 0
  stackN = 0

  do ti = mesh%ti1, mesh%ti2

    x = mesh%TriGC( ti,1)
    y = mesh%TriGC( ti,2)

    ! Clean up previous map
    do i = 1, stackN
      tj = stack( i)
      map( tj) = 0
    end do

    ! Initialise the list of neighbours: just ti itself
    map( ti)  = 1
    stackN    = 1
    stack( 1) = ti

    ! Extend outward until enough neighbours are found to calculate the shape functions
    do while (stackN - 1 < n_neighbours_min)
      call extend_group_single_iteration_b( mesh, map, stack, stackN)
      ! Safety
      if (stackN - 1 > size( i_c)) call crash('expanded local neighbourhood too far!')
    end do

    ! Calculate shape functions; if this fails, add more neighbours until it succeeds
    succeeded = .false.
    do while (.not. succeeded)

      ! Get the coordinates of the neighbours
      n_c = 0
      do i = 1, stackN
        if (n_c == size( i_c)) exit
        tj = stack( i)
        if (tj == ti) cycle
        n_c = n_c + 1
        i_c( n_c) = tj
        x_c( n_c) = mesh%TriGC( tj,1)
        y_c( n_c) = mesh%TriGC( tj,2)
      end do

      ! Calculate shape functions
      call calc_shape_functions_2D_reg_2nd_order( x, y, &
        n_c, x_c, y_c, Nfx_i, Nfy_i, Nfxx_i, Nfxy_i, Nfyy_i, Nfx_c, Nfy_c, Nfxx_c, Nfxy_c, Nfyy_c, succeeded)

      ! if the shape functions couldnt be calculated, include more neighbours and try again
      if (.not. succeeded) call extend_group_single_iteration_b( mesh, map, stack, stackN)

    end do ! do while (.not. succeeded)

    ! Fill them into the matrices

    ! Diagonal elements: shape functions for the home element
    call M2_ddx_b_b%add_entry(    ti, ti, Nfx_i )
    call M2_ddy_b_b%add_entry(    ti, ti, Nfy_i )
    call M2_d2dx2_b_b%add_entry(  ti, ti, Nfxx_i)
    call M2_d2dxdy_b_b%add_entry( ti, ti, Nfxy_i)
    call M2_d2dy2_b_b%add_entry(  ti, ti, Nfyy_i)

    ! Off-diagonal elements: shape functions for the neighbours
    do i = 1, n_c
      tj = i_c( i)
      call M2_ddx_b_b%add_entry(    ti, tj, Nfx_c(  i))
      call M2_ddy_b_b%add_entry(    ti, tj, Nfy_c(  i))
      call M2_d2dx2_b_b%add_entry(  ti, tj, Nfxx_c( i))
      call M2_d2dxdy_b_b%add_entry( ti, tj, Nfxy_c( i))
      call M2_d2dy2_b_b%add_entry(  ti, tj, Nfyy_c( i))
    end do

  end do

  ! Crop matrix memory
  call M2_ddx_b_b%finalise()
  call M2_ddy_b_b%finalise()
  call M2_d2dx2_b_b%finalise()
  call M2_d2dxdy_b_b%finalise()
  call M2_d2dy2_b_b%finalise()

  ! Convert to PETSc matrices
  call mat_CSR2petsc( M2_ddx_b_b   , mesh%M2_ddx_b_b   )
  call mat_CSR2petsc( M2_ddy_b_b   , mesh%M2_ddy_b_b   )
  call mat_CSR2petsc( M2_d2dx2_b_b , mesh%M2_d2dx2_b_b )
  call mat_CSR2petsc( M2_d2dxdy_b_b, mesh%M2_d2dxdy_b_b)
  call mat_CSR2petsc( M2_d2dy2_b_b , mesh%M2_d2dy2_b_b )

  ! Finalise routine path
  call finalise_routine( routine_name)

end subroutine calc_matrix_operators_mesh_b_b_2nd_order

end module mesh_disc_calc_matrix_operators_2D
