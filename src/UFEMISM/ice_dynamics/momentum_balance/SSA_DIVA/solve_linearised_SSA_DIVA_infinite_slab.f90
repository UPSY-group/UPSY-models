submodule(momentum_balance_solver_SSADIVA) solve_linearised_SSA_DIVA_infinite_slab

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

end submodule solve_linearised_SSA_DIVA_infinite_slab
