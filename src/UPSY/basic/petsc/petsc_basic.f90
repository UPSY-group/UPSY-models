module petsc_basic

#include <petsc/finclude/petscsys.h>
  use precisions, only: dp
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use petsc, only: PetscErrorF, tVec, VecCreate, VecSetSizes, VecSetFromOptions, PETSC_DETERMINE, &
    VecGetOwnershipRange, VecGetArray, VecRestoreArray, VecGetArrayRead, VecRestoreArrayRead, &
    PETSC_COMM_WORLD, &
    tMat, MatGetSize, MatGetLocalSize, MatGetOwnershipRange, &
    MatGetRow, MatRestoreRow, MatCreateMPIAIJWithArrays, &
    MatMult, VecDestroy, &
    tKSP, tPC, KSPcreate, KSPSetOperators, KSPSetInitialGuessNonzero, &
    PETSC_TRUE, KSPSetTolerances, PETSC_DEFAULT_REAL, KSPSetFromOptions, &
    KSPGetIterationNumber, KSPDestroy, KSPGetType, PCGetType, &
    KSPSolve, KSPGMRES, KSPLGMRES, KSPFGMRES, KSPPGMRES, KSPBICG, KSPBCGS, KSPIBCGS, &
    PCBJACOBI, PCASM, PCGASM, PCGAMG, PCNONE, KSPSetType, PCSetType, KSPGetPC, MatDestroy, &
    MatDuplicate, MAT_COPY_VALUES, MatDiagonalScale, PETSC_NULL_VEC, MatAXPY, &
    DIFFERENT_NONZERO_PATTERN, MatDiagonalSet, ADD_VALUES, MatScale, &
    MatCreateVecs, VecPlaceArray, VecResetArray, MatGetOwnershipRangeColumn, &
    MatGetInfo, MAT_LOCAL, sMatInfo
  use mpi_basic, only: par, sync_node
  use parallel_array_info_type, only: type_par_arr_info
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use crash_mod, only: crash
  use string_module, only: colour_string

  implicit none

  private

  public :: vec_double2petsc, vec_petsc2double
  public :: mat_petsc2CSR, mat_CSR2petsc
  public :: multiply_PETSc_matrix_with_vector
  public :: solve_matrix_equation_CSR_PETSc, solve_matrix_equation_PETSc
  public :: combine_diag_scaled, add_diag_scaled, add_to_diagonal

  interface multiply_PETSc_matrix_with_vector
    procedure :: multiply_PETSc_matrix_with_vector_1D
    procedure :: multiply_PETSc_matrix_with_vector_2D
  end interface multiply_PETSc_matrix_with_vector

  ! Interfaces for procedures defined in submodules
  interface

    module subroutine vec_double2petsc( pai, xx, x)
      type(type_par_arr_info), intent(in   ) :: pai
      real(dp), dimension(:),  intent(in   ) :: xx
      type(tVec),              intent(  out) :: x
    end subroutine vec_double2petsc

    module subroutine vec_petsc2double( x, pai, xx)
      type(tVec),              intent(in   ) :: x
      type(type_par_arr_info), intent(in   ) :: pai
      real(dp), dimension(:),  intent(  out) :: xx
    end subroutine vec_petsc2double

    module subroutine mat_petsc2CSR( A, AA)
      type(tMat),               intent(in   ) :: A
      type(type_CSR_matrix_dp), intent(  out) :: AA
    end subroutine mat_petsc2CSR

    module subroutine mat_CSR2petsc( AA, A)
      type(type_CSR_matrix_dp), intent(in   ) :: AA
      type(tMat),               intent(  out) :: A
    end subroutine mat_CSR2petsc

    module subroutine multiply_PETSc_matrix_with_vector_1D( A, pai_x, xx, pai_y, yy)
      type(tMat),                                 intent(in   ) :: A
      type(type_par_arr_info),                    intent(in   ) :: pai_x
      real(dp), dimension(:), contiguous, target, intent(in   ) :: xx
      type(type_par_arr_info),                    intent(in   ) :: pai_y
      real(dp), dimension(:), contiguous, target, intent(  out) :: yy
    end subroutine multiply_PETSc_matrix_with_vector_1D

    module subroutine multiply_PETSc_matrix_with_vector_2D( A, pai_x, xx, pai_y, yy)
      type(tMat),                                   intent(in   ) :: A
      type(type_par_arr_info),                      intent(in   ) :: pai_x
      real(dp), dimension(:,:), contiguous, target, intent(in   ) :: xx
      type(type_par_arr_info),                      intent(in   ) :: pai_y
      real(dp), dimension(:,:), contiguous, target, intent(  out) :: yy
    end subroutine multiply_PETSc_matrix_with_vector_2D

    module subroutine get_owned_ranges( A, pai_x, nx, pai_y, ny, j1, j2, i1, i2)
      !< (Not public) Find the ranges xx(j1:j2), yy(i1:i2) owned by this process in
      !< arrays of size nx, ny, and check that the parallel layout of A matches pai_x, pai_y
      type(tMat),              intent(in   ) :: A
      type(type_par_arr_info), intent(in   ) :: pai_x
      integer,                 intent(in   ) :: nx
      type(type_par_arr_info), intent(in   ) :: pai_y
      integer,                 intent(in   ) :: ny
      integer,                 intent(  out) :: j1, j2, i1, i2
    end subroutine get_owned_ranges

    module subroutine solve_matrix_equation_CSR_PETSc( AA, bb, xx, rtol, abstol, &
      n_Axb_its,  PETSc_KSPtype, PETSc_PCtype)
      type(type_CSR_matrix_dp),            intent(in   ) :: AA
      real(dp), dimension(:),              intent(in   ) :: bb
      real(dp), dimension(:),              intent(inout) :: xx
      real(dp),                            intent(in   ) :: rtol, abstol
      integer,                             intent(out)   :: n_Axb_its
      character(len=*), optional,          intent(in   ) :: PETSc_KSPtype
      character(len=*), optional,          intent(in   ) :: PETSc_PCtype
    end subroutine solve_matrix_equation_CSR_PETSc

    module subroutine solve_matrix_equation_PETSc( A, pai_b, bb, pai_x, xx, rtol, abstol, &
      n_Axb_its,  PETSc_KSPtype, PETSc_PCtype)
      type(tMat),                          intent(in   ) :: A
      type(type_par_arr_info),             intent(in   ) :: pai_b
      real(dp), dimension(:),              intent(in   ) :: bb
      type(type_par_arr_info),             intent(in   ) :: pai_x
      real(dp), dimension(:),              intent(inout) :: xx
      real(dp),                            intent(in   ) :: rtol, abstol
      integer,                             intent(out)   :: n_Axb_its
      character(len=*), optional,          intent(in   ) :: PETSc_KSPtype
      character(len=*), optional,          intent(in   ) :: PETSc_PCtype
    end subroutine solve_matrix_equation_PETSc

    module subroutine combine_diag_scaled( A, vec, scalar, B)
      type(tMat), intent(in   ) :: A
      type(tVec), intent(in   ) :: vec
      real(dp),   intent(in   ) :: scalar
      type(tMat), intent(  out) :: B
    end subroutine combine_diag_scaled

    module subroutine add_diag_scaled( A, B, vec, scalar)
      type(tMat), intent(inout) :: A
      type(tMat), intent(in   ) :: B
      type(tVec), intent(in   ) :: vec
      real(dp),   intent(in   ) :: scalar
    end subroutine add_diag_scaled

    module subroutine add_to_diagonal( A, scalar, vec)
      type(tMat),             intent(inout) :: A
      real(dp),               intent(in   ) :: scalar
      real(dp), dimension(:), intent(in   ) :: vec
    end subroutine add_to_diagonal

  end interface

end module petsc_basic
