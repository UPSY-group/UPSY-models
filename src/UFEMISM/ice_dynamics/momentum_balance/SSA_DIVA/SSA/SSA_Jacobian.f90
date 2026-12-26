submodule(momentum_balance_solver_SSA_FD_SNES) SSA_Jacobian

#include <petsc/finclude/petscsys.h>

contains

  subroutine build_SSA_FD_SNES_jacobian_petsc( self, ice, geom, J, uv_buv)
    !< Build the analytic Jacobian dF_hat/du_hat of the (non-dimensionalised) SSA
    !< residual as a PETSc matrix: the frozen-coefficient ("Picard") operator A(u)
    !< plus the coefficient-derivative term d/du[A(u)] u, then scaled by
    !< velocity_scale / stress_scale. Also returns the current velocity packed
    !< into the 2*nTri vector layout (uv_buv), for the caller's initial guess.
    !<
    !< The coefficient-derivative term is itself the sum of three physically
    !< distinct contributions - see SSA_FD_SNES_jacobian_derivation.tex - each
    !< built by its own subroutine as a complete (2*nTri x 2*nTri) matrix,
    !< so this routine only has to add them to the Picard operator:
    !<   - calc_Jacobian_contribution_N: N's own dependence on the velocity
    !<   - calc_Jacobian_contribution_N_gradients: dN/dx, dN/dy's dependence
    !<   - calc_Jacobian_contribution_friction: the sliding law's dependence, from
    !<     the sliding law's derivatives dbeta_a/d{u,v}_b (calc_dbeta_a_duv_base_b;
    !<     currently Zoet-Iverson only)

    ! In/output variables:
    class(type_momentum_balance_solver_SSA_FD_SNES), intent(in   ) :: self
    class(atype_ice_model_data),                     intent(in   ) :: ice
    class(atype_ice_geometry_model_data),            intent(in   ) :: geom
    type(tMat),                                      intent(  out) :: J
    real(dp), dimension(:), allocatable,             intent(inout) :: uv_buv

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'build_SSA_FD_SNES_jacobian_petsc'
    type(tMat)                          :: J_N, J_N_gradients, J_friction
    real(dp), dimension(:), allocatable :: bb
    integer                            :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Frozen-coefficient (Picard) operator, with the boundary-condition rows
    call self%assemble_SSA_DIVA_linearised_matrix_eq( self%basal_friction_coefficient_b, &
      self%BC_prescr_mask_b_applied, self%BC_prescr_u_b_applied, self%BC_prescr_v_b_applied, &
      J, bb, uv_buv)

    ! Coefficient-derivative term: three contributions, each already a complete
    ! (2*nTri x 2*nTri) matrix in the same (interleaved) row/column numbering as J
    ! above - just add them
    call calc_Jacobian_contribution_N( self, geom, J_N)
    call MatAXPY( J, 1.0_dp, J_N, DIFFERENT_NONZERO_PATTERN, ierr)
    call MatDestroy( J_N, ierr)

    call calc_Jacobian_contribution_N_gradients( self, geom, J_N_gradients)
    call MatAXPY( J, 1.0_dp, J_N_gradients, DIFFERENT_NONZERO_PATTERN, ierr)
    call MatDestroy( J_N_gradients, ierr)

    ! Friction: the sliding law's derivative dbeta_a/d{u,v}_a (in the SSA, the basal
    ! velocity is the vertically averaged velocity), then the SSA-specific chain
    call calc_Jacobian_contribution_friction( self, ice, geom, self%u_vav_b, self%v_vav_b, J_friction)
    call MatAXPY( J, 1.0_dp, J_friction, DIFFERENT_NONZERO_PATTERN, ierr)
    call MatDestroy( J_friction, ierr)

    ! Non-dimensionalise
    call MatScale( J, velocity_scale / stress_scale, ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine build_SSA_FD_SNES_jacobian_petsc

  subroutine calc_viscosity_derivative_factors( self, geom, gxx_vec, gsh_vec, gyy_vec)
    !< Per-vertex viscosity-derivative factors g = Hbar * deta/d(eps_sq) * d(eps_sq)/d(strain),
    !< i.e. the chain rule factors such that d N_a/d u_a = gxx*M_ddx_b_a + gsh*M_ddy_b_a
    !< and d N_a/d v_a = gsh*M_ddx_b_a + gyy*M_ddy_b_a (see
    !< SSA_FD_SNES_jacobian_derivation.tex) - shared by
    !< calc_Jacobian_contribution_N and calc_Jacobian_contribution_N_gradients,
    !< which both chain through this same d N_a/d{u,v} term.
    !<
    !< The factors in the chain come from:
    !<   - deta/d(eps_sq):          the flow law (calc_deta_depsilon_sq_vav_a; zero where
    !<                              eta is limited)
    !<   - d(eps_sq)/d(strain):     the definition of the effective strain rate
    !<                              (calc_depsilon_sq_dstrain_rates; in the SSA, all
    !<                              vertical strain rates other than dw/dz are zero)
    !<   - Hbar = max( 0.1, H):     the SSA's product term N = eta * Hbar
    !<
    !< Uses the effective strain rate self%epsilon_sq_vav_a as calculated by
    !< calc_effective_viscosity for the current velocity solution.

    ! In/output variables:
    class(type_momentum_balance_solver_SSA_FD_SNES), intent(in   ) :: self
    class(atype_ice_geometry_model_data),            intent(in   ) :: geom
    type(tVec),                                      intent(  out) :: gxx_vec, gsh_vec, gyy_vec

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'calc_viscosity_derivative_factors'
    real(dp), dimension(:), allocatable :: deta_depsilon_sq
    real(dp)                            :: depsilon_sq_ddu_dx, depsilon_sq_ddu_dy, depsilon_sq_ddu_dz
    real(dp)                            :: depsilon_sq_ddv_dx, depsilon_sq_ddv_dy, depsilon_sq_ddv_dz
    real(dp)                            :: depsilon_sq_ddw_dx, depsilon_sq_ddw_dy
    real(dp)                            :: cfac
    real(dp), dimension(:), allocatable :: gxx_o, gsh_o, gyy_o
    integer                             :: va

    ! Add routine to path
    call init_routine( routine_name)

    ! Derivative of the effective viscosity with respect to the effective strain rate squared
    allocate( deta_depsilon_sq( self%mesh%vi1:self%mesh%vi2))
    call self%p_flow_law%calc_deta_depsilon_sq_vav_a( &
      self%epsilon_sq_vav_a, C%Glens_flow_law_epsilon_sq_0, deta_depsilon_sq)

    allocate( gxx_o( self%mesh%vi1:self%mesh%vi2))
    allocate( gsh_o( self%mesh%vi1:self%mesh%vi2))
    allocate( gyy_o( self%mesh%vi1:self%mesh%vi2))
    do va = self%mesh%vi1, self%mesh%vi2

      ! Derivatives of the effective strain rate squared with respect to the strain
      ! rates (same arguments as in calc_effective_viscosity)
      call self%calc_depsilon_sq_dstrain_rates( &
        self%du_dx_a( va), self%du_dy_a( va), 0._dp, &
        self%dv_dx_a( va), self%dv_dy_a( va), 0._dp, &
        0._dp, 0._dp, &
        depsilon_sq_ddu_dx, depsilon_sq_ddu_dy, depsilon_sq_ddu_dz, &
        depsilon_sq_ddv_dx, depsilon_sq_ddv_dy, depsilon_sq_ddv_dz, &
        depsilon_sq_ddw_dx, depsilon_sq_ddw_dy)

      cfac = max( 0.1_dp, geom%Hi( va)) * deta_depsilon_sq( va)

      ! NOTE: d(eps_sq)/d(du/dy) and d(eps_sq)/d(dv/dx) are identical (both 1/2 (du/dy + dv/dx)),
      !       so gsh serves as both the du/dy-factor in d N_a/d u_a and the dv/dx-factor in d N_a/d v_a
      gxx_o( va) = cfac * depsilon_sq_ddu_dx
      gsh_o( va) = cfac * depsilon_sq_ddu_dy
      gyy_o( va) = cfac * depsilon_sq_ddv_dy

    end do
    call vec_double2petsc( self%mesh%pai_V, gxx_o, gxx_vec)
    call vec_double2petsc( self%mesh%pai_V, gsh_o, gsh_vec)
    call vec_double2petsc( self%mesh%pai_V, gyy_o, gyy_vec)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_viscosity_derivative_factors

  subroutine calc_Jacobian_contribution_N( self, geom, J_N)
    !< The part of the Jacobian's coefficient-derivative term arising from N's own
    !< dependence on the velocity (holding dN/dx, dN/dy fixed) - the "coef_map"
    !< part of the viscosity term in build_SSA_DIVA_stiffness_blocks_petsc. See
    !< SSA_FD_SNES_jacobian_derivation.tex.
    !<   Row_{u,v} = diag(coef_map_{u,v}) * M_map_a_b               (nTri x nV)
    !<   G_{u,v}   = d N_a / d{u,v}                                 (nV x nTri)
    !<   => blocks = Row_u*G_u, Row_u*G_v, Row_v*G_u, Row_v*G_v
    !< coef_map_{u,v}(ti) is the current-velocity-derivative bracket (4 uxx + uyy +
    !< 3 vxy, and its v-counterpart), obtained as a plain MatMult of the shared b->b
    !< operators against the current velocity - no per-row loop needed.

    ! In/output variables:
    class(type_momentum_balance_solver_SSA_FD_SNES), intent(in   ) :: self
    class(atype_ice_geometry_model_data),            intent(in   ) :: geom
    type(tMat),                                      intent(  out) :: J_N

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'calc_Jacobian_contribution_N'
    type(tMat) :: G_u, G_v, Row_u, Row_v, Auu, Auv, Avu, Avv
    type(tVec) :: gxx_vec, gsh_vec, gyy_vec, coef_map_u_vec, coef_map_v_vec
    real(dp), dimension(:), allocatable :: uxx, uyy, uxy, vxx, vyy, vxy
    real(dp), dimension(:), allocatable :: coef_map_u, coef_map_v
    integer :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    allocate( uxx( self%mesh%ti1:self%mesh%ti2))
    allocate( vxx( self%mesh%ti1:self%mesh%ti2))
    allocate( uyy( self%mesh%ti1:self%mesh%ti2))
    allocate( vyy( self%mesh%ti1:self%mesh%ti2))
    allocate( uxy( self%mesh%ti1:self%mesh%ti2))
    allocate( vxy( self%mesh%ti1:self%mesh%ti2))

    call multiply_PETSc_matrix_with_vector( self%mesh%M2_d2dx2_b_b , self%mesh%pai_Tri, self%u_vav_b, self%mesh%pai_Tri, uxx)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_d2dx2_b_b , self%mesh%pai_Tri, self%v_vav_b, self%mesh%pai_Tri, vxx)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_d2dy2_b_b , self%mesh%pai_Tri, self%u_vav_b, self%mesh%pai_Tri, uyy)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_d2dy2_b_b , self%mesh%pai_Tri, self%v_vav_b, self%mesh%pai_Tri, vyy)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_d2dxdy_b_b, self%mesh%pai_Tri, self%u_vav_b, self%mesh%pai_Tri, uxy)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_d2dxdy_b_b, self%mesh%pai_Tri, self%v_vav_b, self%mesh%pai_Tri, vxy)

    allocate( coef_map_u( self%mesh%ti1:self%mesh%ti2))
    allocate( coef_map_v( self%mesh%ti1:self%mesh%ti2))

    coef_map_u = 4._dp*uxx + uyy + 3._dp*vxy
    coef_map_v = 4._dp*vyy + vxx + 3._dp*uxy

    call vec_double2petsc( self%mesh%pai_Tri, coef_map_u, coef_map_u_vec)
    call vec_double2petsc( self%mesh%pai_Tri, coef_map_v, coef_map_v_vec)

    call calc_viscosity_derivative_factors( self, geom, gxx_vec, gsh_vec, gyy_vec)

    call combine_diag_scaled( self%mesh%M_ddx_b_a, gxx_vec, 1._dp, G_u)
    call add_diag_scaled(     G_u, self%mesh%M_ddy_b_a, gsh_vec, 1._dp)
    call combine_diag_scaled( self%mesh%M_ddx_b_a, gsh_vec, 1._dp, G_v)
    call add_diag_scaled(     G_v, self%mesh%M_ddy_b_a, gyy_vec, 1._dp)

    call combine_diag_scaled( self%mesh%M_map_a_b, coef_map_u_vec, 1._dp, Row_u)
    call combine_diag_scaled( self%mesh%M_map_a_b, coef_map_v_vec, 1._dp, Row_v)

    call MatMatMult( Row_u, G_u, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Auu, ierr)
    call MatMatMult( Row_u, G_v, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Auv, ierr)
    call MatMatMult( Row_v, G_u, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Avu, ierr)
    call MatMatMult( Row_v, G_v, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Avv, ierr)

    call self%combine_uv_blocks_interleaved( Auu, Auv, Avu, Avv, J_N)
    call zero_BC_rows_in_jacobian_term( self, J_N)

    call MatDestroy( G_u, ierr); call MatDestroy( G_v, ierr)
    call MatDestroy( Row_u, ierr); call MatDestroy( Row_v, ierr)
    call MatDestroy( Auu, ierr); call MatDestroy( Auv, ierr); call MatDestroy( Avu, ierr); call MatDestroy( Avv, ierr)
    call VecDestroy( gxx_vec, ierr); call VecDestroy( gsh_vec, ierr); call VecDestroy( gyy_vec, ierr)
    call VecDestroy( coef_map_u_vec, ierr); call VecDestroy( coef_map_v_vec, ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_Jacobian_contribution_N

  subroutine calc_Jacobian_contribution_N_gradients( self, geom, J_N_gradients)
    !< The part of the Jacobian's coefficient-derivative term arising from the
    !< spatial gradients of N (dN/dx, dN/dy)'s own dependence on the velocity
    !< (holding N itself fixed) - the "coef_ddx"/"coef_ddy" part of the viscosity
    !< term in build_SSA_DIVA_stiffness_blocks_petsc. See
    !< SSA_FD_SNES_jacobian_derivation.tex.
    !<   Row_{u,v} = diag(coef_ddx_{u,v})*M_ddx_a_b + diag(coef_ddy_{u,v})*M_ddy_a_b
    !<                                                               (nTri x nV)
    !<   G_{u,v}   = d N_a / d{u,v}   (same chain as calc_Jacobian_contribution_N,
    !<               recomputed here so this routine is self-contained)
    !<   => blocks = Row_u*G_u, Row_u*G_v, Row_v*G_u, Row_v*G_v

    ! In/output variables:
    class(type_momentum_balance_solver_SSA_FD_SNES), intent(in   ) :: self
    class(atype_ice_geometry_model_data),            intent(in   ) :: geom
    type(tMat),                                      intent(  out) :: J_N_gradients

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_Jacobian_contribution_N_gradients'
    type(tMat) :: G_u, G_v, Row_u, Row_v, Auu, Auv, Avu, Avv
    type(tVec) :: gxx_vec, gsh_vec, gyy_vec
    type(tVec) :: coef_ddx_u_vec, coef_ddy_u_vec, coef_ddx_v_vec, coef_ddy_v_vec
    real(dp), dimension(:), allocatable :: ux1, uy1, vx1, vy1
    real(dp), dimension(:), allocatable :: coef_ddx_u, coef_ddy_u, coef_ddx_v, coef_ddy_v
    integer :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    allocate( ux1( self%mesh%ti1:self%mesh%ti2))
    allocate( vx1( self%mesh%ti1:self%mesh%ti2))
    allocate( uy1( self%mesh%ti1:self%mesh%ti2))
    allocate( vy1( self%mesh%ti1:self%mesh%ti2))

    call multiply_PETSc_matrix_with_vector( self%mesh%M2_ddx_b_b, self%mesh%pai_Tri, self%u_vav_b, self%mesh%pai_Tri, ux1)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_ddx_b_b, self%mesh%pai_Tri, self%v_vav_b, self%mesh%pai_Tri, vx1)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_ddy_b_b, self%mesh%pai_Tri, self%u_vav_b, self%mesh%pai_Tri, uy1)
    call multiply_PETSc_matrix_with_vector( self%mesh%M2_ddy_b_b, self%mesh%pai_Tri, self%v_vav_b, self%mesh%pai_Tri, vy1)

    allocate( coef_ddx_u( self%mesh%ti1:self%mesh%ti2))
    allocate( coef_ddy_u( self%mesh%ti1:self%mesh%ti2))
    allocate( coef_ddx_v( self%mesh%ti1:self%mesh%ti2))
    allocate( coef_ddy_v( self%mesh%ti1:self%mesh%ti2))

    coef_ddx_u = 4._dp*ux1 + 2._dp*vy1
    coef_ddy_u = uy1 + vx1
    coef_ddx_v = vx1 + uy1
    coef_ddy_v = 4._dp*vy1 + 2._dp*ux1

    call vec_double2petsc( self%mesh%pai_Tri, coef_ddx_u, coef_ddx_u_vec)
    call vec_double2petsc( self%mesh%pai_Tri, coef_ddy_u, coef_ddy_u_vec)
    call vec_double2petsc( self%mesh%pai_Tri, coef_ddx_v, coef_ddx_v_vec)
    call vec_double2petsc( self%mesh%pai_Tri, coef_ddy_v, coef_ddy_v_vec)

    call calc_viscosity_derivative_factors( self, geom, gxx_vec, gsh_vec, gyy_vec)

    call combine_diag_scaled( self%mesh%M_ddx_b_a, gxx_vec, 1._dp, G_u)
    call add_diag_scaled(     G_u, self%mesh%M_ddy_b_a, gsh_vec, 1._dp)
    call combine_diag_scaled( self%mesh%M_ddx_b_a, gsh_vec, 1._dp, G_v)
    call add_diag_scaled(     G_v, self%mesh%M_ddy_b_a, gyy_vec, 1._dp)

    call combine_diag_scaled( self%mesh%M_ddx_a_b, coef_ddx_u_vec, 1._dp, Row_u)
    call add_diag_scaled(     Row_u, self%mesh%M_ddy_a_b, coef_ddy_u_vec, 1._dp)
    call combine_diag_scaled( self%mesh%M_ddx_a_b, coef_ddx_v_vec, 1._dp, Row_v)
    call add_diag_scaled(     Row_v, self%mesh%M_ddy_a_b, coef_ddy_v_vec, 1._dp)

    call MatMatMult( Row_u, G_u, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Auu, ierr)
    call MatMatMult( Row_u, G_v, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Auv, ierr)
    call MatMatMult( Row_v, G_u, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Avu, ierr)
    call MatMatMult( Row_v, G_v, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, Avv, ierr)

    call self%combine_uv_blocks_interleaved( Auu, Auv, Avu, Avv, J_N_gradients)
    call zero_BC_rows_in_jacobian_term( self, J_N_gradients)

    call MatDestroy( G_u, ierr); call MatDestroy( G_v, ierr)
    call MatDestroy( Row_u, ierr); call MatDestroy( Row_v, ierr)
    call MatDestroy( Auu, ierr); call MatDestroy( Auv, ierr); call MatDestroy( Avu, ierr); call MatDestroy( Avv, ierr)
    call VecDestroy( gxx_vec, ierr); call VecDestroy( gsh_vec, ierr); call VecDestroy( gyy_vec, ierr)
    call VecDestroy( coef_ddx_u_vec, ierr); call VecDestroy( coef_ddy_u_vec, ierr)
    call VecDestroy( coef_ddx_v_vec, ierr); call VecDestroy( coef_ddy_v_vec, ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_Jacobian_contribution_N_gradients

  subroutine calc_Jacobian_contribution_friction( self, ice, geom, u_base_b, v_base_b, J_friction)
    !< The part of the Jacobian's coefficient-derivative term arising from the
    !< basal friction coefficient beta_b's dependence on the velocity.
    !< This is the SSA-specific part: in the SSA, the
    !< basal velocity is the (vertically averaged) velocity itself, and beta_b
    !< multiplies it directly in the stress balance. See
    !< SSA_FD_SNES_jacobian_derivation.tex.
    !<   => blocks = diag(spre_u) * dbeta_b_d{u,v}_b, diag(spre_v) * dbeta_b_d{u,v}_b

    ! In/output variables:
    class(type_momentum_balance_solver_SSA_FD_SNES),  intent(in   ) :: self
    class(atype_ice_model_data),                      intent(in   ) :: ice
    class(atype_ice_geometry_model_data),             intent(in   ) :: geom
    real(dp), dimension(:),                           intent(in   ) :: u_base_b, v_base_b
    type(tMat),                                       intent(  out) :: J_friction

    ! Local variables:
    character(len=*), parameter                      :: routine_name = 'calc_Jacobian_contribution_friction'
    type(tMat)                                       :: dbeta_a_du_b, dbeta_a_dv_b
    type(tMat)                                       :: dbeta_b_du_b, dbeta_b_dv_b
    real(dp), dimension(self%mesh%ti1:self%mesh%ti2) :: fr, spre_u, spre_v
    type(tVec)                                       :: spre_u_vec, spre_v_vec
    type(tMat)                                       :: Auu, Auv, Avu, Avv
    integer                                          :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    call self%sliding_law%calc_dbeta_a_duv_base_b( ice, u_base_b, v_base_b, dbeta_a_du_b, dbeta_a_dv_b)

    PetscCall( MatMatMult( self%mesh%M_map_a_b, dbeta_a_du_b, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, dbeta_b_du_b, ierr))
    PetscCall( MatMatMult( self%mesh%M_map_a_b, dbeta_a_dv_b, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, dbeta_b_dv_b, ierr))

    ! Row scalars: spre_u(ti) = -u(ti)*fr(ti), spre_v(ti) = -v(ti)*fr(ti), where u, v
    ! is the velocity that beta_b multiplies in the stress balance. In the SSA that
    ! is the vertically averaged velocity, which equals the basal velocity
    ! u_base_b, v_base_b; in the DIVA these two differ.
    if (C%do_GL_subgrid_friction) then
      fr = geom%fraction_gr_b( self%mesh%ti1:self%mesh%ti2) ** C%subgrid_friction_exponent_on_B_grid
    else
      fr = 1._dp
    end if

    spre_u = -self%u_vav_b( self%mesh%ti1:self%mesh%ti2) * fr
    spre_v = -self%v_vav_b( self%mesh%ti1:self%mesh%ti2) * fr

    call vec_double2petsc( self%mesh%pai_Tri, spre_u, spre_u_vec)
    call vec_double2petsc( self%mesh%pai_Tri, spre_v, spre_v_vec)

    call combine_diag_scaled( dbeta_b_du_b, spre_u_vec, 1._dp, Auu)
    call combine_diag_scaled( dbeta_b_dv_b, spre_u_vec, 1._dp, Auv)
    call combine_diag_scaled( dbeta_b_du_b, spre_v_vec, 1._dp, Avu)
    call combine_diag_scaled( dbeta_b_dv_b, spre_v_vec, 1._dp, Avv)

    call self%combine_uv_blocks_interleaved( Auu, Auv, Avu, Avv, J_friction)
    call zero_BC_rows_in_jacobian_term( self, J_friction)

    PetscCall( MatDestroy( dbeta_a_du_b, ierr))
    PetscCall( MatDestroy( dbeta_a_dv_b, ierr))
    PetscCall( MatDestroy( dbeta_b_du_b, ierr))
    PetscCall( MatDestroy( dbeta_b_dv_b, ierr))
    PetscCall( VecDestroy( spre_u_vec, ierr))
    PetscCall( VecDestroy( spre_v_vec, ierr))
    PetscCall( MatDestroy( Auu, ierr))
    PetscCall( MatDestroy( Auv, ierr))
    PetscCall( MatDestroy( Avu, ierr))
    PetscCall( MatDestroy( Avv, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_Jacobian_contribution_friction

  subroutine zero_BC_rows_in_jacobian_term( self, J)
    !< Zero this rank's boundary/Dirichlet rows of a Jacobian coefficient-derivative
    !< contribution: every one of them is genuinely zero there (the boundary
    !< conditions in insert_SSA_DIVA_BC_rows have no coefficient-derivative term at
    !< all), but the block-diagonal combination that built the contribution's blocks
    !< does not know that, so this needs clearing explicitly.

    ! In/output variables:
    class(type_momentum_balance_solver_SSA_FD_SNES), intent(in   ) :: self
    type(tMat),                                      intent(inout) :: J

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'zero_BC_rows_in_jacobian_term'
    integer,  dimension(:), allocatable :: BC_rows
    integer                             :: ti, n_BC_rows, ierr

    ! Add routine to path
    call init_routine( routine_name)

    ! Rows of u and v of the boundary-condition triangles (minus 1 for PETSc's 0-based indexing)
    allocate( BC_rows( 2 * self%mesh%nTri_loc))
    n_BC_rows = 0
    do ti = self%mesh%ti1, self%mesh%ti2
      if (self%BC_prescr_mask_b_applied( ti) == 1 .or. self%mesh%TriBI( ti) > 0) then
        n_BC_rows = n_BC_rows + 1; BC_rows( n_BC_rows) = self%tiuv2n( ti,1) - 1
        n_BC_rows = n_BC_rows + 1; BC_rows( n_BC_rows) = self%tiuv2n( ti,2) - 1
      end if
    end do

    ! NOTE: MatZeroRows is collective, so it must be called on every process,
    !       including those that own no boundary-condition rows
    call MatZeroRows( J, n_BC_rows, BC_rows( 1:n_BC_rows), 0._dp, PETSC_NULL_VEC, PETSC_NULL_VEC, ierr)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine zero_BC_rows_in_jacobian_term

end submodule SSA_Jacobian