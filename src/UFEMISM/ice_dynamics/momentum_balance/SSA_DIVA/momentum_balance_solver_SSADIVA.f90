module momentum_balance_solver_SSADIVA

  ! Intermediate class containing data and functions that are
  ! shared between the SSA and DIVA momentum balance solvers

  use precisions, only: dp
  use UPSY_main, only: UPSY
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use model_configuration, only: C
  use mesh_basic, only: type_mesh
  use momentum_balance_solver_basic, only: atype_momentum_balance_solver
  use mesh_disc_apply_operators, only: map_a_b_2D, map_b_a_2D, ddx_a_b_2D, ddy_a_b_2D, ddx_b_a_2D, ddy_b_a_2D
  use reallocate_mod, only: reallocate_bounds, reallocate_clean
  use ice_geometry_model_data, only: atype_ice_geometry_model_data
  use mpi_f08, only: MPI_COMM_WORLD, MPI_ALLREDUCE, MPI_DOUBLE_PRECISION, MPI_IN_PLACE, MPI_SUM
  use parameters, only: ice_density, grav
  use checksum_mod, only: checksum
  use mpi_distributed_memory, only: gather_to_all
  use mpi_distributed_shared_memory, only: gather_dist_shared_to_all
  use petsc_basic, only: solve_matrix_equation_PETSc, mat_CSR2petsc, vec_double2petsc, &
    combine_diag_scaled, add_diag_scaled, add_to_diagonal
  use petsc, only: PetscErrorF, tMat, INSERT_VALUES, MAT_FINAL_ASSEMBLY, MAT_NEW_NONZERO_ALLOCATION_ERR, &
    MATAIJ, PETSC_COMM_WORLD, PETSC_FALSE, MatSetSizes, MatCreate, MatSetType, &
    MatSetUp, MatSetOption, MatSetValues, MatAssemblyBegin, MatAssemblyEnd, &
    tVec, tIS, PETSC_NULL_VEC, MatDestroy, VecDestroy, &
    MatZeroRows, ISCreateStride, ISDestroy, MatCreateNest, MatConvert, MAT_INITIAL_MATRIX
  use mpi_f08, only: MPI_WIN, MPI_ALLGATHER, MPI_INTEGER, MPI_COMM_WORLD
  use Arakawa_grid_mod, only: Arakawa_grid
  use fields_dimensions, only: third_dimension
  use mpi_basic, only: par
  use Schoof_SSA_solution, only: Schoof2006_icestream
  use ISMIP_HOM_boundary_conditions, only: u_BC_ISMIP_HOM_surf
  use parallel_array_info_type, only: type_par_arr_info

  implicit none

  private

  public :: atype_momentum_balance_solver_SSADIVA

  type, abstract, extends(atype_momentum_balance_solver) :: atype_momentum_balance_solver_SSADIVA

      ! Solution
      real(dp), dimension(:), contiguous, pointer :: u_vav_b                       => null()   ! [m yr^-1] 2-D horizontal ice velocity
      real(dp), dimension(:), contiguous, pointer :: v_vav_b                       => null()
      type(MPI_WIN) :: wu_vav_b, wv_vav_b

      ! Intermediate data fields
      real(dp), dimension(:), contiguous, pointer :: du_dx_a                       => null()   ! [yr^-1] 2-D horizontal strain rates
      real(dp), dimension(:), contiguous, pointer :: du_dy_a                       => null()
      real(dp), dimension(:), contiguous, pointer :: dv_dx_a                       => null()
      real(dp), dimension(:), contiguous, pointer :: dv_dy_a                       => null()
      real(dp), dimension(:), allocatable :: eta_vav_a                   ! Effective viscosity
      real(dp), dimension(:), allocatable :: N_a                         ! Product term N = eta * H
      real(dp), dimension(:), allocatable :: N_b
      real(dp), dimension(:), allocatable :: dN_dx_b                     ! Gradients of N
      real(dp), dimension(:), allocatable :: dN_dy_b
      real(dp), dimension(:), allocatable :: basal_friction_coefficient_b! Basal friction coefficient (tau_b = u * beta_b)
      real(dp), dimension(:), allocatable :: tau_dx_b                    ! Driving stress
      real(dp), dimension(:), allocatable :: tau_dy_b
      real(dp), dimension(:), allocatable :: u_vav_b_prev                ! Velocity solution from previous viscosity iteration
      real(dp), dimension(:), allocatable :: v_vav_b_prev
      type(MPI_WIN) :: wdu_dx_a, wdu_dy_a, wdv_dx_a, wdv_dy_a

      ! Restart file
      character(len=256)                  :: restart_filename

    contains

      procedure, public :: allocate_shared_SSA_DIVA_variables
      procedure, public :: deallocate_shared_SSA_DIVA_variables
      procedure, public :: remap_shared_SSA_DIVA_variables

      procedure, public :: calc_driving_stress
      procedure, public :: calc_horizontal_strain_rates
      procedure, public :: relax_viscosity_iterations
      procedure, public :: apply_velocity_limits
      procedure, public :: calc_L2_norm_uv

      ! Translation between (triangle ti, velocity component uv) and the row/column
      ! index n in the stiffness matrix and the load/solution vectors of the
      ! linearised SSA/DIVA (interleaved per triangle; 1-based)
      procedure, public, nopass :: tiuv2n
      procedure, public, nopass :: n2ti
      procedure, public, nopass :: n2uv
      procedure, public         :: pai_buv

      ! Linearised SSA/DIVA: PETSc block-matrix assembly and solve. The stiffness
      ! matrix and the load/solution vectors use the interleaved row/column
      ! numbering of tiuv2n, which MatCreateNest produces from the four u/v blocks
      ! via strided index sets - see solve_linearised_SSA_DIVA_infinite_slab.f90.
      procedure, public  :: solve_SSA_DIVA_linearised
      procedure, public  :: assemble_SSA_DIVA_linearised_matrix_eq
      procedure, private :: calc_load_vector_and_initial_guess
      procedure, private :: insert_boundary_conditions
      procedure, private :: build_SSA_DIVA_stiffness_blocks_petsc
      procedure, public  :: combine_uv_blocks_interleaved
      procedure, private :: insert_SSA_DIVA_BC_rows

  end type atype_momentum_balance_solver_SSADIVA

  ! Interfaces for procedures defined in submodules
  interface

    module subroutine solve_SSA_DIVA_linearised( self, u_ii_term, n_Axb_its, BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b)
      class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2),   intent(in   ) :: u_ii_term             ! Term to add to the diagonal; either the basal friction coefficient in the SSA, or beta_eff in the DIVA
      integer,                                            intent(  out) :: n_Axb_its             ! Number of iterations used in the iterative solver
      integer,  dimension(self%mesh%ti1:self%mesh%ti2),   intent(in   ) :: BC_prescr_mask_b      ! Mask of triangles where velocity is prescribed
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2),   intent(in   ) :: BC_prescr_u_b         ! Prescribed velocities in the x-direction
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2),   intent(in   ) :: BC_prescr_v_b         ! Prescribed velocities in the y-direction
    end subroutine solve_SSA_DIVA_linearised

    module subroutine assemble_SSA_DIVA_linearised_matrix_eq( self, u_ii_term, &
      BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, A, bb, uv_buv)
      class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: u_ii_term             ! Term to add to the diagonal; either the basal friction coefficient in the SSA, or beta_eff in the DIVA
      integer,  dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_mask_b      ! Mask of triangles where velocity is prescribed
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_u_b         ! Prescribed velocities in the x-direction
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_v_b         ! Prescribed velocities in the y-direction
      type(tMat),                                       intent(  out) :: A                     ! Stiffness matrix (rows/columns numbered with tiuv2n)
      real(dp), dimension(:), allocatable,              intent(inout) :: bb                    ! Load vector,      indexed with tiuv2n
      real(dp), dimension(:), allocatable,              intent(inout) :: uv_buv                ! Current velocity, indexed with tiuv2n
    end subroutine assemble_SSA_DIVA_linearised_matrix_eq

    module subroutine calc_load_vector_and_initial_guess( self, bb, uv_buv)
      class(atype_momentum_balance_solver_SSADIVA), intent(in   ) :: self
      real(dp), dimension(:), allocatable,          intent(inout) :: bb
      real(dp), dimension(:), allocatable,          intent(inout) :: uv_buv
    end subroutine calc_load_vector_and_initial_guess

    module subroutine insert_boundary_conditions( self, &
      BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, Auu, Auv, Avu, Avv, bb)
      class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
      integer,  dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_mask_b
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_u_b
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_v_b
      type(tMat),                                       intent(inout) :: Auu, Auv, Avu, Avv
      real(dp), dimension(:), allocatable,              intent(inout) :: bb
    end subroutine insert_boundary_conditions

    module subroutine build_SSA_DIVA_stiffness_blocks_petsc( self, u_ii_term, Auu, Auv, Avu, Avv)
      class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: u_ii_term
      type(tMat),                                       intent(  out) :: Auu, Auv, Avu, Avv
    end subroutine build_SSA_DIVA_stiffness_blocks_petsc

    module subroutine combine_uv_blocks_interleaved( self, Auu, Auv, Avu, Avv, A)
      class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
      type(tMat),                                       intent(in   ) :: Auu, Auv, Avu, Avv
      type(tMat),                                       intent(  out) :: A
    end subroutine combine_uv_blocks_interleaved

    module subroutine insert_SSA_DIVA_BC_rows( self, BC_prescr_mask_b, BC_prescr_u_b, BC_prescr_v_b, Auu, Avv, bb)
      class(atype_momentum_balance_solver_SSADIVA),     intent(in   ) :: self
      integer,  dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_mask_b
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_u_b
      real(dp), dimension(self%mesh%ti1:self%mesh%ti2), intent(in   ) :: BC_prescr_v_b
      type(tMat),                                       intent(inout) :: Auu, Avv
      real(dp), dimension(:), allocatable,              intent(inout) :: bb                    ! Load vector, indexed with tiuv2n
    end subroutine insert_SSA_DIVA_BC_rows

  end interface

contains

  ! == Translation between (triangle, velocity component) and matrix row/column index

  elemental function tiuv2n( ti, uv) result( n)
    !< Row/column index n (1-based) of velocity component uv (1 = u, 2 = v) of
    !< triangle ti in the linearised SSA/DIVA: u and v are interleaved per triangle
    integer, intent(in) :: ti, uv
    integer             :: n
    n = 2*ti - 2 + uv
  end function tiuv2n

  elemental function n2ti( n) result( ti)
    !< Triangle ti of row/column index n (1-based) in the linearised SSA/DIVA
    integer, intent(in) :: n
    integer             :: ti
    ti = (n + 1) / 2
  end function n2ti

  elemental function n2uv( n) result( uv)
    !< Velocity component uv (1 = u, 2 = v) of row/column index n (1-based) in the
    !< linearised SSA/DIVA
    integer, intent(in) :: n
    integer             :: uv
    uv = 2 - mod( n, 2)
  end function n2uv

  function pai_buv( self) result( pai)
    !< Parallel array info for the vectors of the linearised SSA/DIVA (indexed with
    !< tiuv2n): each process owns the u and v of its own triangles. These vectors
    !< are purely distributed, so there are no halos, and the "node-including-halos"
    !< range is just the node's range.
    class(atype_momentum_balance_solver_SSADIVA), intent(in) :: self
    type(type_par_arr_info)                                  :: pai

    associate( pai_Tri => self%mesh%pai_Tri)

      pai%n       = 2 * pai_Tri%n

      pai%i1      = tiuv2n( pai_Tri%i1, 1)
      pai%i2      = tiuv2n( pai_Tri%i2, 2)
      pai%n_loc   = 2 * pai_Tri%n_loc

      pai%i1_node = tiuv2n( pai_Tri%i1_node, 1)
      pai%i2_node = tiuv2n( pai_Tri%i2_node, 2)
      pai%n_node  = 2 * pai_Tri%n_node

    end associate

    pai%i1_nih = pai%i1_node
    pai%i2_nih = pai%i2_node
    pai%n_nih  = pai%n_node

    pai%i1_hle = 0
    pai%i2_hle = -1
    pai%n_hle  = 0

    pai%i1_hli = 0
    pai%i2_hli = -1
    pai%n_hli  = 0

    pai%i1_hre = 0
    pai%i2_hre = -1
    pai%n_hre  = 0

    pai%i1_hri = 0
    pai%i2_hri = -1
    pai%n_hri  = 0

  end function pai_buv

  subroutine allocate_shared_SSA_DIVA_variables( self)

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'allocate_shared_SSA_DIVA_variables'

    ! Add routine to path
    call init_routine( routine_name)

    ! Solution
    call self%create_field( self%u_vav_b, self%wu_vav_b, &
      self%mesh, Arakawa_grid%b(), &
      name      = 'u_vav_b', &
      long_name = 'Vertically averaged ice velocity in the x-direction on the triangles', &
      units     = 'm yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())
    call self%create_field( self%v_vav_b, self%wv_vav_b, &
      self%mesh, Arakawa_grid%b(), &
      name      = 'v_vav_b', &
      long_name = 'Vertically averaged ice velocity in the y-direction on the triangles', &
      units     = 'm yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())

    ! Intermediate data fields
    call self%create_field( self%du_dx_a, self%wdu_dx_a, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'du_dx_a', &
      long_name = 'Vertically averaged xx strain rate', &
      units     = 'yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())
    call self%create_field( self%du_dy_a, self%wdu_dy_a, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'du_dy_a', &
      long_name = 'Vertically averaged xy strain rate', &
      units     = 'yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())
    call self%create_field( self%dv_dx_a, self%wdv_dx_a, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'dv_dx_a', &
      long_name = 'Vertically averaged yx strain rate', &
      units     = 'yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())
    call self%create_field( self%dv_dy_a, self%wdv_dy_a, &
      self%mesh, Arakawa_grid%a(), &
      name      = 'dv_dy_a', &
      long_name = 'Vertically averaged yy strain rate', &
      units     = 'yr^-1', &
      remap_method = UPSY%remapping%method%reallocate())
    allocate( self%eta_vav_a(                    self%mesh%vi1:self%mesh%vi2), source = 0._dp)
    allocate( self%N_a(                          self%mesh%vi1:self%mesh%vi2), source = 0._dp)
    allocate( self%N_b(                          self%mesh%ti1:self%mesh%ti2), source = 0._dp)
    allocate( self%dN_dx_b(                      self%mesh%ti1:self%mesh%ti2), source = 0._dp)
    allocate( self%dN_dy_b(                      self%mesh%ti1:self%mesh%ti2), source = 0._dp)
    allocate( self%basal_friction_coefficient_b( self%mesh%ti1:self%mesh%ti2), source = 0._dp)
    allocate( self%tau_dx_b(                     self%mesh%ti1:self%mesh%ti2), source = 0._dp)
    allocate( self%tau_dy_b(                     self%mesh%ti1:self%mesh%ti2), source = 0._dp)
    allocate( self%u_vav_b_prev(                 self%mesh%nTri             ), source = 0._dp)
    allocate( self%v_vav_b_prev(                 self%mesh%nTri             ), source = 0._dp)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine allocate_shared_SSA_DIVA_variables

  subroutine deallocate_shared_SSA_DIVA_variables( self)

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'deallocate_shared_SSA_DIVA_variables'

    ! Add routine to path
    call init_routine( routine_name)

    ! Solution
    nullify( self%u_vav_b)
    nullify( self%v_vav_b)

    ! Intermediate data fields
    nullify( self%du_dx_a)
    nullify( self%du_dy_a)
    nullify( self%dv_dx_a)
    nullify( self%dv_dy_a)
    deallocate( self%eta_vav_a)
    deallocate( self%N_a)
    deallocate( self%N_b)
    deallocate( self%dN_dx_b)
    deallocate( self%dN_dy_b)
    deallocate( self%basal_friction_coefficient_b)
    deallocate( self%tau_dx_b)
    deallocate( self%tau_dy_b)
    deallocate( self%u_vav_b_prev)
    deallocate( self%v_vav_b_prev)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine deallocate_shared_SSA_DIVA_variables

  subroutine remap_shared_SSA_DIVA_variables( self, mesh_old, mesh_new)

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self
    type(type_mesh),                                    intent(in   ) :: mesh_old
    type(type_mesh), target,                            intent(in   ) :: mesh_new

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'remap_shared_SSA_DIVA_variables'
    real(dp), dimension(:), allocatable :: u_vav_a
    real(dp), dimension(:), allocatable :: v_vav_a

    ! Add routine to path
    call init_routine( routine_name)

    ! Remap the fields that are re-used during the viscosity iteration
    ! ================================================================

    ! allocate memory for velocities on the a-grid (vertices)
    allocate( u_vav_a ( mesh_old%vi1: mesh_old%vi2             ))
    allocate( v_vav_a ( mesh_old%vi1: mesh_old%vi2             ))

    ! Map data from the triangles of the old mesh to the vertices of the old mesh
    call map_b_a_2D( mesh_old, self%u_vav_b , u_vav_a )
    call map_b_a_2D( mesh_old, self%v_vav_b , v_vav_a )

    ! Remap data from the vertices of the old mesh to the vertices of the new mesh
    call UPSY%remapping%remap_and_reallocate( mesh_old, UPSY%Arakawa_grid%a(), &
      mesh_new, UPSY%Arakawa_grid%a(), UPSY%remapping%method%second_order_conservative(), u_vav_a)
    call UPSY%remapping%remap_and_reallocate( mesh_old, UPSY%Arakawa_grid%a(), &
      mesh_new, UPSY%Arakawa_grid%a(), UPSY%remapping%method%second_order_conservative(), v_vav_a)

    ! reallocate memory for the data on the triangles
    call self%remap_field( mesh_new, 'u_vav_b', self%u_vav_b)
    call self%remap_field( mesh_new, 'v_vav_b', self%v_vav_b)

    ! Map data from the vertices of the new mesh to the triangles of the new mesh
    call map_a_b_2D( mesh_new, u_vav_a , self%u_vav_b )
    call map_a_b_2D( mesh_new, v_vav_a , self%v_vav_b )

    ! reallocate everything else
    ! ==========================

   !call reallocate_bounds( DIVA%u_vav_b                     , mesh_new%ti1, mesh_new%ti2)
   !call reallocate_bounds( DIVA%v_vav_b                     , mesh_new%ti1, mesh_new%ti2)
    call self%remap_field( mesh_new, 'du_dx_a'                     , self%du_dx_a                     )
    call self%remap_field( mesh_new, 'du_dy_a'                     , self%du_dy_a                     )
    call self%remap_field( mesh_new, 'dv_dx_a'                     , self%dv_dx_a                     )
    call self%remap_field( mesh_new, 'dv_dy_a'                     , self%dv_dy_a                     )
    call reallocate_bounds( self%eta_vav_a                   , mesh_new%vi1, mesh_new%vi2)
    call reallocate_bounds( self%N_a                         , mesh_new%vi1, mesh_new%vi2)
    call reallocate_bounds( self%N_b                         , mesh_new%ti1, mesh_new%ti2)
    call reallocate_bounds( self%dN_dx_b                     , mesh_new%ti1, mesh_new%ti2)
    call reallocate_bounds( self%dN_dy_b                     , mesh_new%ti1, mesh_new%ti2)
    call reallocate_bounds( self%basal_friction_coefficient_b, mesh_new%ti1, mesh_new%ti2)
    call reallocate_bounds( self%tau_dx_b                    , mesh_new%ti1, mesh_new%ti2)
    call reallocate_bounds( self%tau_dy_b                    , mesh_new%ti1, mesh_new%ti2)
    call reallocate_clean ( self%u_vav_b_prev                , mesh_new%nTri             )
    call reallocate_clean ( self%v_vav_b_prev                , mesh_new%nTri             )

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine remap_shared_SSA_DIVA_variables

  subroutine calc_driving_stress( self, geom)

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self
    class(atype_ice_geometry_model_data),               intent(in   ) :: geom

    ! Local variables:
    character(len=*), parameter         :: routine_name = 'calc_driving_stress'
    real(dp), dimension(:), allocatable :: Hi_b
    real(dp), dimension(:), allocatable :: dHs_dx_b
    real(dp), dimension(:), allocatable :: dHs_dy_b
    integer                             :: ti

    ! Add routine to path
    call init_routine( routine_name)

    ! allocate shared memory
    allocate( Hi_b(     self%mesh%ti1:self%mesh%ti2))
    allocate( dHs_dx_b( self%mesh%ti1:self%mesh%ti2))
    allocate( dHs_dy_b( self%mesh%ti1:self%mesh%ti2))

    ! Calculate Hi, dHs/dx, and dHs/dy on the b-grid
    call map_a_b_2D( self%mesh, geom%Hi, Hi_b    )
    call ddx_a_b_2D( self%mesh, geom%Hs, dHs_dx_b)
    call ddy_a_b_2D( self%mesh, geom%Hs, dHs_dy_b)

    ! Calculate the driving stress
    do ti = self%mesh%ti1, self%mesh%ti2
      self%tau_dx_b( ti) = -ice_density * grav * Hi_b( ti) * dHs_dx_b( ti)
      self%tau_dy_b( ti) = -ice_density * grav * Hi_b( ti) * dHs_dy_b( ti)
    end do

    call checksum( self%mesh%pai_Tri, self%tau_dx_b, 'tau_dx_b')
    call checksum( self%mesh%pai_Tri, self%tau_dy_b, 'tau_dy_b')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_driving_stress

  subroutine calc_horizontal_strain_rates( self)
    !< Calculate the vertically averaged horizontal strain rates

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_horizontal_strain_rates'

    ! Add routine to path
    call init_routine( routine_name)

    ! Calculate the strain rates
    call ddx_b_a_2D( self%mesh, self%u_vav_b, self%du_dx_a)
    call ddy_b_a_2D( self%mesh, self%u_vav_b, self%du_dy_a)
    call ddx_b_a_2D( self%mesh, self%v_vav_b, self%dv_dx_a)
    call ddy_b_a_2D( self%mesh, self%v_vav_b, self%dv_dy_a)

    call checksum( self%mesh%pai_V, self%du_dx_a, 'du_dx_a')
    call checksum( self%mesh%pai_V, self%du_dy_a, 'du_dy_a')
    call checksum( self%mesh%pai_V, self%dv_dx_a, 'dv_dx_a')
    call checksum( self%mesh%pai_V, self%dv_dy_a, 'dv_dy_a')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_horizontal_strain_rates

  subroutine relax_viscosity_iterations( self, visc_it_relax)
    !< Reduce the change between velocity solutions

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self
    real(dp),                                           intent(in   ) :: visc_it_relax

    ! Local variables:
    character(len=*), parameter :: routine_name = 'relax_viscosity_iterations'
    integer                     :: ti

    ! Add routine to path
    call init_routine( routine_name)

    do ti = self%mesh%ti1, self%mesh%ti2
      self%u_vav_b( ti) = (visc_it_relax * self%u_vav_b( ti)) + ((1._dp - visc_it_relax) * self%u_vav_b_prev( ti))
      self%v_vav_b( ti) = (visc_it_relax * self%v_vav_b( ti)) + ((1._dp - visc_it_relax) * self%v_vav_b_prev( ti))
    end do

    call checksum( self%mesh%pai_Tri, self%u_vav_b, 'u_vav_b')
    call checksum( self%mesh%pai_Tri, self%v_vav_b, 'v_vav_b')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine relax_viscosity_iterations

  subroutine apply_velocity_limits( self)
    !< Limit velocities for improved stability

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_velocity_limits'
    integer                     :: ti
    real(dp)                    :: uabs

    ! Add routine to path
    call init_routine( routine_name)

    do ti = self%mesh%ti1, self%mesh%ti2

      ! Calculate absolute speed
      uabs = sqrt( self%u_vav_b( ti)**2 + self%v_vav_b( ti)**2)

      ! Reduce velocities if necessary
      if (uabs > C%vel_max) then
        self%u_vav_b( ti) = self%u_vav_b( ti) * C%vel_max / uabs
        self%v_vav_b( ti) = self%v_vav_b( ti) * C%vel_max / uabs
      end if

    end do

    call checksum( self%mesh%pai_Tri, self%u_vav_b, 'u_vav_b')
    call checksum( self%mesh%pai_Tri, self%v_vav_b, 'v_vav_b')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_velocity_limits

  subroutine calc_L2_norm_uv( self, L2_uv)
    !< Calculate the L2-norm of the two consecutive velocity solutions

    ! In/output variables:
    class(atype_momentum_balance_solver_SSADIVA), intent(in   ) :: self
    real(dp),                                           intent(  out) :: L2_uv

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_visc_iter_UV_resid'
    integer                     :: ierr
    integer                     :: ti
    real(dp)                    :: res1, res2

    ! Add routine to path
    call init_routine( routine_name)

    res1 = 0._dp
    res2 = 0._dp

    do ti = self%mesh%ti1, self%mesh%ti2

      if (.not. isnan( self%u_vav_b( ti)) .and. .not. isnan( self%v_vav_b( ti))) then

        res1 = res1 + (self%u_vav_b( ti) - self%u_vav_b_prev( ti))**2
        res1 = res1 + (self%v_vav_b( ti) - self%v_vav_b_prev( ti))**2

        res2 = res2 + (self%u_vav_b( ti) + self%u_vav_b_prev( ti))**2
        res2 = res2 + (self%v_vav_b( ti) + self%v_vav_b_prev( ti))**2

      end if

    end do

    ! Combine results from all processes
    call MPI_ALLREDUCE( MPI_IN_PLACE, res1, 1, MPI_doUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
    call MPI_ALLREDUCE( MPI_IN_PLACE, res2, 1, MPI_doUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)

    ! Calculate L2-norm
    L2_uv = 2._dp * res1 / max( res2, 1E-8_dp)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_L2_norm_uv

end module momentum_balance_solver_SSADIVA
