module ut_mpi_CSR_matrix_vector_CDF

  ! Unit tests for CSR_matrix_vector_CDF_over_row
  !
  ! The expected values were calculated independently, with numpy:
  !   numpy.quantile( x( row's columns), numpy.linspace( 0, 1, nz))
  ! whose default ('linear') method uses the same definition of the CDF bins.

  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use tests_main
  use assertions_basic
  use ut_basic
  use precisions, only: dp
  use parameters, only: NaN
  use mpi_basic, only: par
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine, crash
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use CSR_matrix_vector_multiplication, only: CSR_matrix_vector_CDF_over_row
  use mpi_f08, only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, MPI_WIN
  use mpi_distributed_shared_memory
  use ut_mpi_CSR_matrix_vector_multiplication, only: initialise_test_pai

  implicit none

  private

  public :: test_CSR_matrix_vector_CDF_main

  ! The vector x (one element per process)
  real(dp), dimension(7), parameter :: x_tot = [4._dp, 1._dp, 7._dp, 2._dp, 5._dp, 3._dp, 6._dp]

contains

  subroutine test_CSR_matrix_vector_CDF_main( test_name_parent)
    ! Test CSR_matrix_vector_CDF_over_row

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=1024), parameter        :: routine_name = 'test_CSR_matrix_vector_CDF_main'
    character(len=1024), parameter        :: test_name_local = 'CSR_matrix_vector_CDF_over_row'
    character(len=1024)                   :: test_name
    type(type_par_arr_info)               :: pai
    type(type_CSR_matrix_dp)              :: A_local, A_nonlocal
    real(dp), dimension(:,:), allocatable :: y_correct
    integer                               :: nz

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Safety - should be run on 7 cores
    call assert( test_eq( par%n, 7), 'should be run on 7 cores')

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    call initialise_test_pai( pai)
    call initialise_CDF_matrix_local(    pai, A_local)
    call initialise_CDF_matrix_nonlocal( pai, A_nonlocal)

    ! Safety: make sure both memory paths (x_nih vs. x_tot) are tested
    call assert( A_local%needs_x_tot    == 0, 'A_local should not need x_tot')
    call assert( A_nonlocal%needs_x_tot == 1, 'A_nonlocal should need x_tot')

    do nz = 2, 5, 3

      allocate( y_correct( 7, nz))

      call expected_CDF_matrix_local( nz, y_correct)
      call test_CSR_matrix_vector_CDF_over_row( test_name, 'local', A_local, nz, y_correct)

      call expected_CDF_matrix_nonlocal( nz, y_correct)
      call test_CSR_matrix_vector_CDF_over_row( test_name, 'nonlocal', A_nonlocal, nz, y_correct)

      deallocate( y_correct)

    end do

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_CSR_matrix_vector_CDF_main

  subroutine test_CSR_matrix_vector_CDF_over_row( test_name_parent, matrix_name, A, nz, y_correct)
    ! Test CSR_matrix_vector_CDF_over_row for all combinations of distributed/hybrid x and y

    ! In/output variables:
    character(len=*),               intent(in) :: test_name_parent
    character(len=*),               intent(in) :: matrix_name
    type(type_CSR_matrix_dp),       intent(in) :: A
    integer,                        intent(in) :: nz
    real(dp), dimension(7,nz),      intent(in) :: y_correct

    ! Local variables:
    character(len=1024), parameter                :: routine_name = 'test_CSR_matrix_vector_CDF_over_row'
    character(len=1024)                           :: test_name
    type(type_par_arr_info)                       :: pai
    real(dp), dimension(1)                        :: x
    real(dp), dimension(1,nz)                     :: y
    real(dp), dimension(:  ), contiguous, pointer :: x_nih => null()
    real(dp), dimension(:,:), contiguous, pointer :: y_nih => null()
    type(MPI_WIN)                                 :: wx_nih, wy_nih

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Add test name to list
    write( test_name,'(a,i0)') trim( matrix_name) // '_nz', nz
    test_name = trim( test_name_parent) // '/' // trim( test_name)

    call initialise_test_pai( pai)

    ! Distributed x
    x = x_tot( pai%i1)

    ! Hybrid x
    call allocate_dist_shared( x_nih, wx_nih, [1, pai%n_nih])
    call dist_to_hybrid( pai, x, x_nih)
    call basic_halo_exchange( pai, x_nih)

    ! Hybrid y
    call allocate_dist_shared( y_nih, wy_nih, [1, pai%n_nih], [1, nz])

    ! == Dist-dist ==
    y = -999._dp
    call CSR_matrix_vector_CDF_over_row( A, pai, x, pai, y)
    call check_result( y, y_correct, pai, nz, trim( test_name) // '_dist_dist')

    ! == Dist-hybrid ==
    y_nih = -999._dp
    call CSR_matrix_vector_CDF_over_row( A, pai, x, pai, y_nih)
    call hybrid_to_dist( pai, nz, y_nih, y)
    call check_result( y, y_correct, pai, nz, trim( test_name) // '_dist_hybrid')

    ! == Hybrid-dist ==
    y = -999._dp
    call CSR_matrix_vector_CDF_over_row( A, pai, x_nih, pai, y)
    call check_result( y, y_correct, pai, nz, trim( test_name) // '_hybrid_dist')

    ! == Hybrid-hybrid ==
    y_nih = -999._dp
    call CSR_matrix_vector_CDF_over_row( A, pai, x_nih, pai, y_nih)
    call hybrid_to_dist( pai, nz, y_nih, y)
    call check_result( y, y_correct, pai, nz, trim( test_name) // '_hybrid_hybrid')

    ! Clean up after yourself
    call deallocate_dist_shared( x_nih, wx_nih)
    call deallocate_dist_shared( y_nih, wy_nih)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_CSR_matrix_vector_CDF_over_row

  subroutine check_result( y, y_correct, pai, nz, test_name)
    ! Compare this process' row of y to the expected one (NaN where the row is empty)

    ! In/output variables:
    type(type_par_arr_info),   intent(in) :: pai
    integer,                   intent(in) :: nz
    real(dp), dimension(1,nz), intent(in) :: y
    real(dp), dimension(7,nz), intent(in) :: y_correct
    character(len=*),          intent(in) :: test_name

    ! Local variables:
    logical :: test_result
    integer :: ierr

    test_result = all( &
      (ieee_is_nan( y( 1,:)) .and. ieee_is_nan( y_correct( pai%i1,:))) .or. &
      (abs( y( 1,:) - y_correct( pai%i1,:)) < 1e-12_dp))
    call MPI_ALLREDUCE( MPI_IN_PLACE, test_result, 1, MPI_LOGICAL, MPI_LAND, MPI_COMM_WORLD, ierr)
    call unit_test( test_result, test_name)

  end subroutine check_result

  subroutine initialise_CDF_matrix_local( pai, A)
    ! A matrix whose rows only refer to elements of x within the node's halo range,
    ! so that the CDF can be calculated from x_nih
    !
    !     1  2  3  4  5  6  7      sorted x in row
    ! 1  [ ,  ,  ,  ,  ,  ,  ]     (empty)
    ! 2  [*, *, *,  ,  ,  ,  ]     1, 4, 7
    ! 3  [ , *, *,  ,  ,  ,  ]     1, 7
    ! 4  [ , *, *, *, *, *,  ]     1, 2, 3, 5, 7
    ! 5  [ ,  ,  ,  ,  , *,  ]     3
    ! 6  [ ,  ,  ,  , *, *, *]     3, 5, 6
    ! 7  [ ,  ,  ,  , *,  , *]     5, 6

    ! In/output variables:
    type(type_par_arr_info),  intent(in ) :: pai
    type(type_CSR_matrix_dp), intent(out) :: A

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'initialise_CDF_matrix_local'

    ! Add routine to call stack
    call init_routine( routine_name)

    call A%allocate( 7, 7, 1, 1, 7, pai_x = pai, pai_y = pai)

    select case (par%i)
    case (0)
      call A%add_empty_row( 1)
    case (1)
      call add_row( A, 2, [1, 2, 3])
    case (2)
      call add_row( A, 3, [2, 3])
    case (3)
      call add_row( A, 4, [2, 3, 4, 5, 6])
    case (4)
      call add_row( A, 5, [6])
    case (5)
      call add_row( A, 6, [5, 6, 7])
    case (6)
      call add_row( A, 7, [5, 7])
    end select

    call A%finalise

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine initialise_CDF_matrix_local

  subroutine initialise_CDF_matrix_nonlocal( pai, A)
    ! A matrix whose rows refer to elements of x outside the node's halo range,
    ! so that the CDF must be calculated from x_tot
    !
    !     1  2  3  4  5  6  7      sorted x in row
    ! 1  [ ,  ,  ,  ,  ,  ,  ]     (empty)
    ! 2  [ ,  , *,  ,  ,  ,  ]     7
    ! 3  [*, *,  ,  ,  ,  ,  ]     1, 4
    ! 4  [*, *, *, *, *, *, *]     1, 2, 3, 4, 5, 6, 7
    ! 5  [ ,  ,  , *,  , *, *]     2, 3, 6
    ! 6  [*, *, *,  , *,  ,  ]     1, 4, 5, 7
    ! 7  [ ,  , *, *, *, *, *]     2, 3, 5, 6, 7

    ! In/output variables:
    type(type_par_arr_info),  intent(in ) :: pai
    type(type_CSR_matrix_dp), intent(out) :: A

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'initialise_CDF_matrix_nonlocal'

    ! Add routine to call stack
    call init_routine( routine_name)

    call A%allocate( 7, 7, 1, 1, 7, pai_x = pai, pai_y = pai)

    select case (par%i)
    case (0)
      call A%add_empty_row( 1)
    case (1)
      call add_row( A, 2, [3])
    case (2)
      call add_row( A, 3, [1, 2])
    case (3)
      call add_row( A, 4, [1, 2, 3, 4, 5, 6, 7])
    case (4)
      call add_row( A, 5, [4, 6, 7])
    case (5)
      call add_row( A, 6, [1, 2, 3, 5])
    case (6)
      call add_row( A, 7, [3, 4, 5, 6, 7])
    end select

    call A%finalise

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine initialise_CDF_matrix_nonlocal

  subroutine add_row( A, i, cols)
    ! Add row i to A, with non-zero entries in columns cols. The values are irrelevant
    ! to the CDF, so make them different and non-trivial to make sure they are not used.

    ! In/output variables:
    type(type_CSR_matrix_dp), intent(inout) :: A
    integer,                  intent(in   ) :: i
    integer, dimension(:),    intent(in   ) :: cols

    ! Local variables:
    integer :: k

    do k = 1, size( cols)
      call A%add_entry( i, cols( k), -0.37_dp * real( k,dp))
    end do

  end subroutine add_row

  subroutine expected_CDF_matrix_local( nz, y)
    ! Expected CDFs for initialise_CDF_matrix_local

    ! In/output variables:
    integer,                   intent(in ) :: nz
    real(dp), dimension(7,nz), intent(out) :: y

    select case (nz)
    case default
      call crash('no expected values for this nz')
    case (2)
      y( 1,:) = NaN
      y( 2,:) = [1._dp, 7._dp]
      y( 3,:) = [1._dp, 7._dp]
      y( 4,:) = [1._dp, 7._dp]
      y( 5,:) = [3._dp, 3._dp]
      y( 6,:) = [3._dp, 6._dp]
      y( 7,:) = [5._dp, 6._dp]
    case (5)
      y( 1,:) = NaN
      y( 2,:) = [1._dp, 2.5_dp , 4._dp  , 5.5_dp , 7._dp]
      y( 3,:) = [1._dp, 2.5_dp , 4._dp  , 5.5_dp , 7._dp]
      y( 4,:) = [1._dp, 2._dp  , 3._dp  , 5._dp  , 7._dp]
      y( 5,:) = [3._dp, 3._dp  , 3._dp  , 3._dp  , 3._dp]
      y( 6,:) = [3._dp, 4._dp  , 5._dp  , 5.5_dp , 6._dp]
      y( 7,:) = [5._dp, 5.25_dp, 5.5_dp , 5.75_dp, 6._dp]
    end select

  end subroutine expected_CDF_matrix_local

  subroutine expected_CDF_matrix_nonlocal( nz, y)
    ! Expected CDFs for initialise_CDF_matrix_nonlocal

    ! In/output variables:
    integer,                   intent(in ) :: nz
    real(dp), dimension(7,nz), intent(out) :: y

    select case (nz)
    case default
      call crash('no expected values for this nz')
    case (2)
      y( 1,:) = NaN
      y( 2,:) = [7._dp, 7._dp]
      y( 3,:) = [1._dp, 4._dp]
      y( 4,:) = [1._dp, 7._dp]
      y( 5,:) = [2._dp, 6._dp]
      y( 6,:) = [1._dp, 7._dp]
      y( 7,:) = [2._dp, 7._dp]
    case (5)
      y( 1,:) = NaN
      y( 2,:) = [7._dp, 7._dp  , 7._dp , 7._dp  , 7._dp]
      y( 3,:) = [1._dp, 1.75_dp, 2.5_dp, 3.25_dp, 4._dp]
      y( 4,:) = [1._dp, 2.5_dp , 4._dp , 5.5_dp , 7._dp]
      y( 5,:) = [2._dp, 2.5_dp , 3._dp , 4.5_dp , 6._dp]
      y( 6,:) = [1._dp, 3.25_dp, 4.5_dp, 5.5_dp , 7._dp]
      y( 7,:) = [2._dp, 3._dp  , 5._dp , 6._dp  , 7._dp]
    end select

  end subroutine expected_CDF_matrix_nonlocal

end module ut_mpi_CSR_matrix_vector_CDF
