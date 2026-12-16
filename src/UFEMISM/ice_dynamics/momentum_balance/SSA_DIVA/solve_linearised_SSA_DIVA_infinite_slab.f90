submodule(momentum_balance_solver_SSADIVA) solve_linearised_SSA_DIVA_infinite_slab

#include <petsc/finclude/petscsys.h>

contains

  subroutine solve_SSA_DIVA_linearised( self, u_ii_term, n_Axb_its, BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b)
    !< Solve the linearised SSA

    use petsc, only: MatDestroy

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA),     intent(inout) :: self
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: u_ii_term             ! Term to add to the diagonal; either the basal friction coefficient in the SSA, or beta_eff in the DIVA
    integer,                                          intent(  out) :: n_Axb_its             ! Number of iterations used in the iterative solver
    integer,  dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_mask_b      ! Mask of triangles where velocity is prescribed
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_u_b         ! Prescribed velocities in the x-direction
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_v_b         ! Prescribed velocities in the y-direction

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'solve_SSA_DIVA_linearised'
    type(tMat)                          :: A
    real(dp), dimension(:), allocatable :: bb
    real(dp), dimension(:), allocatable :: uv_buv
    type(type_par_arr_info)             :: pai_buv
    integer                             :: ti, ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Store the previous solution
    call gather_dist_shared_to_all( self%mesh%pai_Tri, self%u_vav_b, self%u_vav_b_prev)
    call gather_dist_shared_to_all( self%mesh%pai_Tri, self%v_vav_b, self%v_vav_b_prev)

    ! Assemble the matrix equation
    call self%assemble_SSA_DIVA_linearised_matrix_eq( u_ii_term, &
      BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, A, bb, uv_buv)

    ! Checksums
    pai_buv%n      = self%mesh%pai_Tri%n      * 2
    pai_buv%n_loc  = self%mesh%pai_Tri%n_loc  * 2
    pai_buv%i1     = self%tiuv2n( self%mesh%pai_Tri%i1, 1)
    pai_buv%i2     = self%tiuv2n( self%mesh%pai_Tri%i2, 2)
    call checksum(          A     , 'A_CSR')
    call checksum( pai_buv, bb    , 'bb')
    call checksum( pai_buv, uv_buv, 'uv_buv')

    ! Use PETSc to solve the matrix equation
    call solve_matrix_equation_PETSc( A, bb, uv_buv, self%PETSc_rtol, self%PETSc_abstol, n_Axb_its, &
      PETSc_KSPtype = C%stress_balance_PETSc_KSPtype, PETSc_PCtype = C%stress_balance_PETSc_PCtype)

    call MatDestroy( A, ierr)

    ! Disentangle the u and v components of the velocity solution
    do ti = self%mesh%ti1, self%mesh%ti2
      self%u_vav_b( ti) = uv_buv( self%tiuv2n( ti,1))
      self%v_vav_b( ti) = uv_buv( self%tiuv2n( ti,2))
    end do

    call checksum( self%mesh%pai_Tri, self%u_vav_b, 'DIVA%u_vav_b')
    call checksum( self%mesh%pai_Tri, self%v_vav_b, 'DIVA%v_vav_b')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine solve_SSA_DIVA_linearised

  subroutine insert_SSA_DIVA_BC_rows( self, BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, Auu, Avv, bb)
    !< Insert the rows of the boundary-condition triangles (prescribed velocities, and
    !< the domain border) into the u-u and v-v blocks of the stiffness matrix, and set
    !< the corresponding entries of the load vector.
    !<
    !< None of these boundary conditions couple u to v, so the u-v and v-u blocks are
    !< zero on these rows. The caller must have cleared these rows in all four blocks
    !< (MatZeroRows) before calling this routine, and must assemble Auu and Avv after.
    !< Column indices are plain (0-based) triangle indices, since the blocks are
    !< nTri x nTri matrices.

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
    integer,  dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_mask_b      ! Mask of triangles where velocity is prescribed
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_u_b         ! Prescribed velocities in the x-direction
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_v_b         ! Prescribed velocities in the y-direction
    type(tMat),                                       intent(inout) :: Auu, Avv
    real(dp), dimension(:), allocatable,              intent(inout) :: bb                    ! Load vector, indexed with tiuv2n

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'insert_SSA_DIVA_BC_rows'
    character(len=:), allocatable :: choice_BC_u, choice_BC_v
    integer,  dimension(4)        :: cols
    real(dp), dimension(4)        :: vals
    integer                       :: ti, ncols, ierr

    ! Add routine to path
    call init_routine( routine_name)

    do ti = self%mesh%ti1, self%mesh%ti2

      if (BC_prescr_mask_b( ti) == 1) then
        ! Dirichlet boundary condition; velocities are prescribed for this triangle

        call MatSetValues( Auu, 1, [ti-1], 1, [ti-1], [1._dp], INSERT_VALUES, ierr)
        call MatSetValues( Avv, 1, [ti-1], 1, [ti-1], [1._dp], INSERT_VALUES, ierr)
        bb( self%tiuv2n( ti,1)) = BC_prescr_u_b( ti)
        bb( self%tiuv2n( ti,2)) = BC_prescr_v_b( ti)

      elseif (self%mesh%TriBI( ti) > 0) then
        ! Domain border: apply boundary conditions

        select case (self%mesh%TriBI( ti))
        case default
          call crash('invalid TriBI value at triangle {int_01}', int_01 = ti)
        case (1,2)
          ! Northern domain border
          choice_BC_u = C%BC_u_north
          choice_BC_v = C%BC_v_north
        case (3,4)
          ! Eastern domain border
          choice_BC_u = C%BC_u_east
          choice_BC_v = C%BC_v_east
        case (5,6)
          ! Southern domain border
          choice_BC_u = C%BC_u_south
          choice_BC_v = C%BC_v_south
        case (7,8)
          ! Western domain border
          choice_BC_u = C%BC_u_west
          choice_BC_v = C%BC_v_west
        end select

        call calc_BC_row_u( self, ti, choice_BC_u, ncols, cols, vals, bb( self%tiuv2n( ti,1)))
        call MatSetValues( Auu, 1, [ti-1], ncols, cols( 1:ncols), vals( 1:ncols), INSERT_VALUES, ierr)

        call calc_BC_row_v( self, ti, choice_BC_v, ncols, cols, vals, bb( self%tiuv2n( ti,2)))
        call MatSetValues( Avv, 1, [ti-1], ncols, cols( 1:ncols), vals( 1:ncols), INSERT_VALUES, ierr)

      end if

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine insert_SSA_DIVA_BC_rows

  subroutine calc_BC_row_u( self, ti, choice_BC_u, ncols, cols, vals, b)
    !< Matrix row (u-u block; 0-based triangle column indices) and load vector entry
    !< representing the boundary condition for u on domain-border triangle ti

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(in   ) :: self
    integer,                                      intent(in   ) :: ti
    character(len=*),                             intent(in   ) :: choice_BC_u
    integer,                                      intent(  out) :: ncols
    integer,  dimension(4),                       intent(  out) :: cols
    real(dp), dimension(4),                       intent(  out) :: vals
    real(dp),                                     intent(  out) :: b

    ! Local variables:
    real(dp) :: u_fixed, y, till_yield_stress

    select case (choice_BC_u)
    case default
      call crash('unknown choice_BC_u "' // trim( choice_BC_u) // '"!')
    case('infinite')
      ! du/dx = 0
      !
      ! NOTE: using the d/dx operator matrix doesn't always work well, not sure why...

      ! Set u on this triangle equal to the average value on its neighbours
      call calc_BC_row_infinite( self, ti, ncols, cols, vals)
      b = 0._dp

    case ('zero')
      ! u = 0

      call calc_BC_row_identity( ti, ncols, cols, vals)
      b = 0._dp

    case ('periodic_ISMIP-HOM')
      ! Prescribe u on the border

      call calc_BC_row_identity( ti, ncols, cols, vals)
      b = u_BC_ISMIP_HOM_surf()

    case ('infinite_SSA_icestream')
      ! Just set values on the domain border to the analytical solution

      y = self%mesh%Trigc( ti,2)
      call Schoof2006_icestream( C%uniform_Glens_flow_factor, C%Glens_flow_law_exponent, C%refgeo_idealised_SSA_icestream_Hi, &
        C%refgeo_idealised_SSA_icestream_dhdx, C%refgeo_idealised_SSA_icestream_L, C%refgeo_idealised_SSA_icestream_m, &
        y, u_fixed, till_yield_stress)

      call calc_BC_row_identity( ti, ncols, cols, vals)
      b = u_fixed

    end select

  end subroutine calc_BC_row_u

  subroutine calc_BC_row_v( self, ti, choice_BC_v, ncols, cols, vals, b)
    !< Matrix row (v-v block; 0-based triangle column indices) and load vector entry
    !< representing the boundary condition for v on domain-border triangle ti

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(in   ) :: self
    integer,                                      intent(in   ) :: ti
    character(len=*),                             intent(in   ) :: choice_BC_v
    integer,                                      intent(  out) :: ncols
    integer,  dimension(4),                       intent(  out) :: cols
    real(dp), dimension(4),                       intent(  out) :: vals
    real(dp),                                     intent(  out) :: b

    select case (choice_BC_v)
    case default
      call crash('unknown choice_BC_v "' // trim( choice_BC_v) // '"!')
    case('infinite')
      ! dv/dx = 0
      !
      ! NOTE: using the d/dx operator matrix doesn't always work well, not sure why...

      ! Set v on this triangle equal to the average value on its neighbours
      call calc_BC_row_infinite( self, ti, ncols, cols, vals)
      b = 0._dp

    case ('zero')
      ! v = 0

      call calc_BC_row_identity( ti, ncols, cols, vals)
      b = 0._dp

    case ('periodic_ISMIP-HOM')
      ! Just set v=0 on the border

      call calc_BC_row_identity( ti, ncols, cols, vals)
      b = 0._dp

    end select

  end subroutine calc_BC_row_v

  subroutine calc_BC_row_infinite( self, ti, ncols, cols, vals)
    !< Matrix row setting the value on triangle ti equal to the average of its neighbours

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(in   ) :: self
    integer,                                      intent(in   ) :: ti
    integer,                                      intent(  out) :: ncols
    integer,  dimension(4),                       intent(  out) :: cols
    real(dp), dimension(4),                       intent(  out) :: vals

    ! Local variables:
    integer :: n, tj

    ncols = 0
    do n = 1, 3
      tj = self%mesh%TriC( ti,n)
      if (tj == 0) cycle
      ncols = ncols + 1
      cols( ncols) = tj - 1
      vals( ncols) = 1._dp
    end do
    if (ncols == 0) call crash('whaa!')

    ncols = ncols + 1
    cols( ncols) = ti - 1
    vals( ncols) = -1._dp * real( ncols-1,dp)

  end subroutine calc_BC_row_infinite

  subroutine calc_BC_row_identity( ti, ncols, cols, vals)
    !< Matrix row containing only a 1 on the diagonal

    ! In/output variables:
    integer,                intent(in   ) :: ti
    integer,                intent(  out) :: ncols
    integer,  dimension(4), intent(  out) :: cols
    real(dp), dimension(4), intent(  out) :: vals

    ncols = 1
    cols( 1) = ti - 1
    vals( 1) = 1._dp

  end subroutine calc_BC_row_identity

  subroutine assemble_SSA_DIVA_linearised_matrix_eq( self, u_ii_term, &
    BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, A, bb, uv_buv)
    !< Assemble the matrix equation representing the linearised SSA/DIVA: the
    !< stiffness matrix A as a PETSc matrix, and the load vector bb and the current
    !< velocity solution uv_buv (the initial guess) as local arrays. All three use
    !< the interleaved numbering: u and v of triangle ti in rows 2*ti-1 and 2*ti
    !< (1-based; bb and uv_buv are allocated with bounds 2*ti1-1:2*ti2).

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: u_ii_term             ! Term to add to the diagonal; either the basal friction coefficient in the SSA, or beta_eff in the DIVA
    integer,  dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_mask_b      ! Mask of triangles where velocity is prescribed
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_u_b         ! Prescribed velocities in the x-direction
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_v_b         ! Prescribed velocities in the y-direction
    type(tMat),                                       intent(  out) :: A
    real(dp), dimension(:), allocatable,              intent(inout) :: bb
    real(dp), dimension(:), allocatable,              intent(inout) :: uv_buv

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'assemble_SSA_DIVA_linearised_matrix_eq'
    type(tMat)                          :: Auu, Auv, Avu, Avv
    integer,  dimension(:), allocatable :: BC_tris0
    integer                             :: ti, n_BC_tris, ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! The four blocks, with the SSA/DIVA in every row
    call self%build_SSA_DIVA_stiffness_blocks_petsc( u_ii_term, Auu, Auv, Avu, Avv)

    ! Boundary-condition rows can have entries (e.g. the "infinite" boundary
    ! condition's neighbours) outside the sparsity pattern of the SSA/DIVA rows
    call MatSetOption( Auu, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE, ierr)
    call MatSetOption( Auv, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE, ierr)
    call MatSetOption( Avu, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE, ierr)
    call MatSetOption( Avv, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE, ierr)

    ! Clear the boundary-condition rows in all four blocks (0-based triangle indices)
    allocate( BC_tris0( self%mesh%nTri_loc))
    n_BC_tris = 0
    do ti = self%mesh%ti1, self%mesh%ti2
      if (BC_prescr_mask_b( ti) == 1 .or. self%mesh%TriBI( ti) > 0) then
        n_BC_tris = n_BC_tris + 1
        BC_tris0( n_BC_tris) = ti - 1
      end if
    end do

    ! NOTE: MatZeroRows is collective, so it must be called on every process,
    !       including those that own no boundary-condition rows
    call MatZeroRows( Auu, n_BC_tris, BC_tris0( 1:n_BC_tris), 0._dp, PETSC_NULL_VEC, PETSC_NULL_VEC, ierr)
    call MatZeroRows( Auv, n_BC_tris, BC_tris0( 1:n_BC_tris), 0._dp, PETSC_NULL_VEC, PETSC_NULL_VEC, ierr)
    call MatZeroRows( Avu, n_BC_tris, BC_tris0( 1:n_BC_tris), 0._dp, PETSC_NULL_VEC, PETSC_NULL_VEC, ierr)
    call MatZeroRows( Avv, n_BC_tris, BC_tris0( 1:n_BC_tris), 0._dp, PETSC_NULL_VEC, PETSC_NULL_VEC, ierr)

    ! Load vector (driving stress; overwritten on the boundary-condition rows below)
    ! and current velocity solution
    if (allocated( bb    )) deallocate( bb    )
    if (allocated( uv_buv)) deallocate( uv_buv)
    allocate( bb(     self%tiuv2n( self%mesh%ti1,1) : self%tiuv2n( self%mesh%ti2,2)))
    allocate( uv_buv( self%tiuv2n( self%mesh%ti1,1) : self%tiuv2n( self%mesh%ti2,2)))
    do ti = self%mesh%ti1, self%mesh%ti2
      bb(     self%tiuv2n( ti,1)) = -self%tau_dx_b( ti)
      bb(     self%tiuv2n( ti,2)) = -self%tau_dy_b( ti)
      uv_buv( self%tiuv2n( ti,1)) = self%u_vav_b( ti)
      uv_buv( self%tiuv2n( ti,2)) = self%v_vav_b( ti)
    end do

    ! Boundary-condition rows
    call self%insert_SSA_DIVA_BC_rows( BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, Auu, Avv, bb)

    call MatAssemblyBegin( Auu, MAT_FINAL_ASSEMBLY, ierr); call MatAssemblyEnd( Auu, MAT_FINAL_ASSEMBLY, ierr)
    call MatAssemblyBegin( Auv, MAT_FINAL_ASSEMBLY, ierr); call MatAssemblyEnd( Auv, MAT_FINAL_ASSEMBLY, ierr)
    call MatAssemblyBegin( Avu, MAT_FINAL_ASSEMBLY, ierr); call MatAssemblyEnd( Avu, MAT_FINAL_ASSEMBLY, ierr)
    call MatAssemblyBegin( Avv, MAT_FINAL_ASSEMBLY, ierr); call MatAssemblyEnd( Avv, MAT_FINAL_ASSEMBLY, ierr)

    ! Combine the four blocks into the interleaved stiffness matrix
    call self%combine_uv_blocks_interleaved( Auu, Auv, Avu, Avv, A)

    call MatDestroy( Auu, ierr)
    call MatDestroy( Auv, ierr)
    call MatDestroy( Avu, ierr)
    call MatDestroy( Avv, ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine assemble_SSA_DIVA_linearised_matrix_eq

  subroutine combine_uv_blocks_interleaved( self, Auu, Auv, Avu, Avv, A)
    !< Combine four nTri x nTri blocks (x-/y-stress rows vs u/v columns) into one
    !< 2*nTri x 2*nTri matrix in the interleaved numbering: u and v of triangle ti in
    !< global rows/columns 2*ti-2 and 2*ti-1 (0-based). MatCreateNest does the
    !< interleaving, given strided index sets that map each block's own rows/columns
    !< to these global rows/columns; MatConvert then flattens the nested matrix to a
    !< plain AIJ matrix (a MATNEST can't be MatAXPY'd or factorised).

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(in   ) :: self
    type(tMat),                                   intent(in   ) :: Auu, Auv, Avu, Avv
    type(tMat),                                   intent(  out) :: A

    ! Local variables:
    character(len=*), parameter :: routine_name = 'combine_uv_blocks_interleaved'
    type(tIS)                   :: is_u, is_v
    type(tMat)                  :: A_nest
    integer                     :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Row/column of u (resp. v) of this process' triangles ti1..ti2 in the combined
    ! matrix: tiuv2n( ti,1) (resp. tiuv2n( ti,2)), minus 1 for PETSc's 0-based
    ! indexing. Consecutive triangles are 2 rows apart, since u and v are interleaved.
    call ISCreateStride( PETSC_COMM_WORLD, self%mesh%nTri_loc, self%tiuv2n( self%mesh%ti1,1) - 1, &
      self%tiuv2n( self%mesh%ti1+1,1) - self%tiuv2n( self%mesh%ti1,1), is_u, ierr)
    call ISCreateStride( PETSC_COMM_WORLD, self%mesh%nTri_loc, self%tiuv2n( self%mesh%ti1,2) - 1, &
      self%tiuv2n( self%mesh%ti1+1,2) - self%tiuv2n( self%mesh%ti1,2), is_v, ierr)

    call MatCreateNest( PETSC_COMM_WORLD, 2, [is_u, is_v], 2, [is_u, is_v], &
      [Auu, Auv, Avu, Avv], A_nest, ierr)
    call MatConvert( A_nest, MATAIJ, MAT_INITIAL_MATRIX, A, ierr)

    call MatDestroy( A_nest, ierr)
    call ISDestroy( is_u, ierr)
    call ISDestroy( is_v, ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine combine_uv_blocks_interleaved

  subroutine build_SSA_DIVA_stiffness_blocks_petsc( self, u_ii_term, Auu, Auv, Avu, Avv)
    !< Build the four nTri x nTri blocks of the linearised SSA/DIVA stiffness matrix
    !< (the SSA/DIVA in every row - no boundary conditions), as PETSc matrices
    !< (caller owns and must MatDestroy them).
    !<
    !< The SSA reads;
    !<
    !<   d/dx [ 2 N ( 2 du/dx + dv/dy )] + d/dy [ N ( du/dy + dv/dx)] - beta_b u = -tau_dx
    !<
    !<   d/dy [ 2 N ( 2 dv/dy + du/dx )] + d/dx [ N ( dv/dx + du/dy)] - beta_b v = -tau_dy
    !<
    !< Using the chain rule, this expands to read:
    !<
    !<   4 N d2u/dx2 + 4 dN/dx du/dx + 2 N d2v/dxdy + 2 dN/dx dv/dy + ...
    !<     N d2u/dy2 +   dN/dy du/dy +   N d2v/dxdy +   dN/dy dv/dx - beta_b u = -tau_dx
    !<
    !<   4 N d2v/dy2 + 4 dN/dy dv/dy + 2 N d2u/dxdy + 2 dN/dy du/dx + ...
    !<     N d2v/dx2 +   dN/dx dv/dx +   N d2u/dxdy +   dN/dx du/dy - beta_b v = -tau_dy
    !<
    !< Rearranging to gather the terms involving u and v gives:
    !<
    !<   4 N d2u/dx2  + 4 dN/dx du/dx + N d2u/dy2 + dN/dy du/dy - beta_b u + ...
    !<   3 N d2v/dxdy + 2 dN/dx dv/dy +             dN/dy dv/dx = -tau_dx
    !<
    !<   4 N d2v/dy2  + 4 dN/dy dv/dy + N d2v/dx2 + dN/dx dv/dx - beta_b v + ...
    !<   3 N d2u/dxdy + 2 dN/dy du/dx +             dN/dx du/dy = -tau_dy
    !<
    !< We define the velocities u,v, the basal friction coefficient beta_b, and the driving
    !< stress tau_d on the b-grid (triangles), and the effective viscosity eta and the
    !< product term N = eta H on the a-grid (vertices). In the DIVA, beta_b is replaced
    !< by beta_eff (u_ii_term).

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: u_ii_term
    type(tMat),                                       intent(  out) :: Auu, Auv, Avu, Avv

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'build_SSA_DIVA_stiffness_blocks_petsc'
    type(tMat)                          :: D2x, D2y, D2xy, Dx, Dy
    type(tVec)                          :: N_vec, Nx_vec, Ny_vec
    real(dp), dimension(:), allocatable :: diag_term
    integer                             :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Shared b->b FD operators, converted to PETSc (fresh every call, matching the
    ! rest of this solver's PETSc conversions)
    call mat_CSR2petsc( self%mesh%M2_d2dx2_b_b,  D2x)
    call mat_CSR2petsc( self%mesh%M2_d2dy2_b_b,  D2y)
    call mat_CSR2petsc( self%mesh%M2_d2dxdy_b_b, D2xy)
    call mat_CSR2petsc( self%mesh%M2_ddx_b_b,    Dx)
    call mat_CSR2petsc( self%mesh%M2_ddy_b_b,    Dy)

    call vec_double2petsc( self%N_b,     N_vec)
    call vec_double2petsc( self%dN_dx_b, Nx_vec)
    call vec_double2petsc( self%dN_dy_b, Ny_vec)

    !   4 N d2u/dx2  + 4 dN/dx du/dx + N d2u/dy2 + dN/dy du/dy - beta_b u + ...
    !   3 N d2v/dxdy + 2 dN/dx dv/dy +             dN/dy dv/dx = -tau_dx
    call combine_diag_scaled( D2x,  N_vec,  4._dp, Auu)
    call add_diag_scaled(     Auu,  Dx,     Nx_vec, 4._dp)
    call add_diag_scaled(     Auu,  D2y,    N_vec,  1._dp)
    call add_diag_scaled(     Auu,  Dy,     Ny_vec, 1._dp)

    call combine_diag_scaled( D2xy, N_vec,  3._dp, Auv)
    call add_diag_scaled(     Auv,  Dy,     Nx_vec, 2._dp)
    call add_diag_scaled(     Auv,  Dx,     Ny_vec, 1._dp)

    !   4 N d2v/dy2  + 4 dN/dy dv/dy + N d2v/dx2 + dN/dx dv/dx - beta_b v + ...
    !   3 N d2u/dxdy + 2 dN/dy du/dx +             dN/dx du/dy = -tau_dy
    call combine_diag_scaled( D2y,  N_vec,  4._dp, Avv)
    call add_diag_scaled(     Avv,  Dy,     Ny_vec, 4._dp)
    call add_diag_scaled(     Avv,  D2x,    N_vec,  1._dp)
    call add_diag_scaled(     Avv,  Dx,     Nx_vec, 1._dp)

    call combine_diag_scaled( D2xy, N_vec,  3._dp, Avu)
    call add_diag_scaled(     Avu,  Dx,     Ny_vec, 2._dp)
    call add_diag_scaled(     Avu,  Dy,     Nx_vec, 1._dp)

    call VecDestroy( N_vec, ierr)
    call VecDestroy( Nx_vec, ierr)
    call VecDestroy( Ny_vec, ierr)

    allocate( diag_term( self%mesh%ti1:self%mesh%ti2))
    diag_term = -u_ii_term

    ! Diagonal friction / beta_eff term: every triangle's own row already has a
    ! nonzero self-entry in the shared operators (the local stencil always
    ! includes the triangle itself), so this adds to an existing diagonal entry
    call add_to_diagonal( Auu, diag_term)
    call add_to_diagonal( Avv, diag_term)

    call MatDestroy( D2x,  ierr)
    call MatDestroy( D2y,  ierr)
    call MatDestroy( D2xy, ierr)
    call MatDestroy( Dx,   ierr)
    call MatDestroy( Dy,   ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine build_SSA_DIVA_stiffness_blocks_petsc

  subroutine combine_diag_scaled( op, dvec, scalar, dest)
    !< dest := scalar * diag(dvec) * op   (dest freshly created)
    type(tMat), intent(in   ) :: op
    type(tVec), intent(in   ) :: dvec
    real(dp),   intent(in   ) :: scalar
    type(tMat), intent(  out) :: dest
    integer :: ierr_loc
    call MatDuplicate( op, MAT_COPY_VALUES, dest, ierr_loc)
    call MatDiagonalScale( dest, dvec, PETSC_NULL_VEC, ierr_loc)
    if (scalar /= 1._dp) call MatScale( dest, scalar, ierr_loc)
  end subroutine combine_diag_scaled

  subroutine add_diag_scaled( dest, op, dvec, scalar)
    !< dest := dest + scalar * diag(dvec) * op
    type(tMat), intent(inout) :: dest
    type(tMat), intent(in   ) :: op
    type(tVec), intent(in   ) :: dvec
    real(dp),   intent(in   ) :: scalar
    type(tMat) :: tmp
    integer    :: ierr_loc
    call MatDuplicate( op, MAT_COPY_VALUES, tmp, ierr_loc)
    call MatDiagonalScale( tmp, dvec, PETSC_NULL_VEC, ierr_loc)
    if (scalar /= 1._dp) call MatScale( tmp, scalar, ierr_loc)
    call MatAXPY( dest, 1._dp, tmp, DIFFERENT_NONZERO_PATTERN, ierr_loc)
    call MatDestroy( tmp, ierr_loc)
  end subroutine add_diag_scaled

  subroutine add_to_diagonal( dest, dvals)
    !< dest := dest + diag(dvals)
    type(tMat),             intent(inout) :: dest
    real(dp), dimension(:), intent(in   ) :: dvals
    type(tVec) :: dvec
    integer    :: ierr_loc
    call vec_double2petsc( dvals, dvec)
    call MatDiagonalSet( dest, dvec, ADD_VALUES, ierr_loc)
    call VecDestroy( dvec, ierr_loc)
  end subroutine add_to_diagonal

end submodule solve_linearised_SSA_DIVA_infinite_slab
