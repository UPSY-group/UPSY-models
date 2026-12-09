module CSR_matrix_vector_multiplication
  !< Operations that apply a CSR matrix to a vector, row by row:
  !<   - multiply_CSR_matrix_with_vector_* : yy(i) = sum_j( AA(i,j) * xx(j))
  !<   - CSR_matrix_vector_min_over_row    : yy(i) = min( xx(j)), over all j where AA(i,j) is non-zero
  !<   - CSR_matrix_vector_max_over_row    : yy(i) = max( xx(j)), over all j where AA(i,j) is non-zero
  !<   - CSR_matrix_vector_CDF_over_row    : yy(i,1:nz) = cumulative density function of xx(j),
  !<                                         over all j where AA(i,j) is non-zero
  !<
  !< All of these share the same code for handling the memory architecture
  !< (purely distributed vs. hybrid distributed/shared, halo exchange, gathering
  !< x_tot if needed) in apply_CSR_row_operation_*. The operation itself is a small
  !< kernel routine, passed to those as a procedure argument. To add a new
  !< operation, write a new kernel (see kernel_multiply), and a public routine that
  !< calls apply_CSR_row_operation_* with that kernel.
  !<
  !< There are two kinds of kernels:
  !<   - CSR_row_operation_kernel      : one value per row, yy(i). Applied to 1-D vectors
  !<                                     (apply_CSR_row_operation_1D*), or layer by layer
  !<                                     to 2-D arrays (apply_CSR_row_operation_2D*).
  !<   - CSR_row_operation_kernel_multi: nz values per row, yy(i,1:nz), from a 1-D vector
  !<                                     xx (apply_CSR_row_operation_1D_to_2D*).

  use assertions_basic, only: assert
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use precisions, only: dp
  use mpi_basic, only: par, sync, sync_node
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine, crash, warning
  use mpi_f08, only: MPI_ALLREDUCE, MPI_IN_PLACE, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, MPI_WIN
  use parallel_array_info_type, only: type_par_arr_info
  use mpi_distributed_shared_memory, only: allocate_dist_shared, gather_dist_shared_to_all, &
    deallocate_dist_shared, dist_to_hybrid, hybrid_to_dist
  use halo_exchange_mod, only: basic_halo_exchange
  use parameters, only: NaN
  use sorting, only: sort_ascending

  implicit none

  private

  public :: multiply_CSR_matrix_with_vector_1D, multiply_CSR_matrix_with_vector_2D, &
    multiply_CSR_matrix_with_vector_1D_wrapper, multiply_CSR_matrix_with_vector_2D_wrapper, &
    multiply_CSR_matrix_with_vector_local, &
    CSR_matrix_vector_min_over_row, CSR_matrix_vector_max_over_row, &
    CSR_matrix_vector_CDF_over_row

  interface CSR_matrix_vector_min_over_row
    procedure :: CSR_matrix_vector_min_over_row_1D
    procedure :: CSR_matrix_vector_min_over_row_2D
  end interface CSR_matrix_vector_min_over_row

  interface CSR_matrix_vector_max_over_row
    procedure :: CSR_matrix_vector_max_over_row_1D
    procedure :: CSR_matrix_vector_max_over_row_2D
  end interface CSR_matrix_vector_max_over_row

  abstract interface
    subroutine CSR_row_operation_kernel( AA, j1, j2, xx, i1, i2, yy)
      !< Calculate yy(i) for all rows i = AA%i1, AA%i2 owned by this process
      !< xx is either x_tot (j1:j2 = 1:n) or x_nih (j1:j2 = pai_x%i1_nih:pai_x%i2_nih)
      !< yy is y_nih (i1:i2 = pai_y%i1_nih:pai_y%i2_nih)
      import :: type_CSR_matrix_dp, dp
      type(type_CSR_matrix_dp),   intent(in   ) :: AA
      integer,                    intent(in   ) :: j1, j2, i1, i2
      real(dp), dimension(j1:j2), intent(in   ) :: xx
      real(dp), dimension(i1:i2), intent(  out) :: yy
    end subroutine CSR_row_operation_kernel

    subroutine CSR_row_operation_kernel_multi( AA, j1, j2, xx, i1, i2, nz, yy)
      !< Calculate yy(i,1:nz) for all rows i = AA%i1, AA%i2 owned by this process
      !< xx is either x_tot (j1:j2 = 1:n) or x_nih (j1:j2 = pai_x%i1_nih:pai_x%i2_nih)
      !< yy is y_nih (i1:i2 = pai_y%i1_nih:pai_y%i2_nih)
      import :: type_CSR_matrix_dp, dp
      type(type_CSR_matrix_dp),        intent(in   ) :: AA
      integer,                         intent(in   ) :: j1, j2, i1, i2, nz
      real(dp), dimension(j1:j2),      intent(in   ) :: xx
      real(dp), dimension(i1:i2,1:nz), intent(  out) :: yy
    end subroutine CSR_row_operation_kernel_multi
  end interface

contains

  ! ===== Matrix-vector multiplication =====
  ! ========================================

  subroutine multiply_CSR_matrix_with_vector_1D_wrapper( AA, pai_x, xx, pai_y, yy, &
    buffer_xx_nih, buffer_yy_nih)
    !< Evaluate the matrix-vector product yy = AA*xx (xx, yy distributed or hybrid)

    ! In- and output variables:
    type(type_CSR_matrix_dp),                         intent(in   ) :: AA
    type(type_par_arr_info),                          intent(in   ) :: pai_x
    real(dp), dimension(:), target,                   intent(in   ) :: xx
    type(type_par_arr_info),                          intent(in   ) :: pai_y
    real(dp), dimension(:), target,                   intent(  out) :: yy
    real(dp), dimension(:), target, optional,         intent(inout) :: buffer_xx_nih, buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'multiply_CSR_matrix_with_vector_1D_wrapper'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_1D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_multiply, &
      buffer_xx_nih, buffer_yy_nih)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_CSR_matrix_with_vector_1D_wrapper

  subroutine multiply_CSR_matrix_with_vector_2D_wrapper( AA, pai_x, xx, pai_y, yy, &
    buffer_xx_nih, buffer_yy_nih)
    !< Evaluate the matrix-vector product yy = AA*xx (xx, yy distributed or hybrid)

    ! In- and output variables:
    type(type_CSR_matrix_dp),                         intent(in   ) :: AA
    type(type_par_arr_info),                          intent(in   ) :: pai_x
    real(dp), dimension(:,:), target,                 intent(in   ) :: xx
    type(type_par_arr_info),                          intent(in   ) :: pai_y
    real(dp), dimension(:,:), target,                 intent(  out) :: yy
    real(dp), dimension(:,:), target, optional,       intent(inout) :: buffer_xx_nih, buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'multiply_CSR_matrix_with_vector_2D_wrapper'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_2D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_multiply, &
      buffer_xx_nih, buffer_yy_nih)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_CSR_matrix_with_vector_2D_wrapper

  subroutine multiply_CSR_matrix_with_vector_1D( AA, pai_x, xx_nih, pai_y, yy_nih)
    !< Evaluate the matrix-vector product yy = AA*xx (xx, yy hybrid)

    ! In- and output variables:
    type(type_CSR_matrix_dp),                       intent(in   ) :: AA
    type(type_par_arr_info),                        intent(in   ) :: pai_x
    real(dp), dimension(pai_x%i1_nih:pai_x%i2_nih), intent(in   ) :: xx_nih
    type(type_par_arr_info),                        intent(in   ) :: pai_y
    real(dp), dimension(pai_y%i1_nih:pai_y%i2_nih), intent(  out) :: yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'multiply_CSR_matrix_with_vector_1D'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_1D( AA, pai_x, xx_nih, pai_y, yy_nih, kernel_multiply)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_CSR_matrix_with_vector_1D

  subroutine multiply_CSR_matrix_with_vector_2D( AA, pai_x, xx_nih, pai_y, yy_nih, nz)
    !< Evaluate the matrix-vector product yy = AA*xx (xx, yy hybrid)

    ! In- and output variables:
    type(type_CSR_matrix_dp),                                    intent(in   ) :: AA
    type(type_par_arr_info),                                     intent(in   ) :: pai_x
    real(dp), dimension(pai_x%i1_nih:pai_x%i2_nih,1:nz), target, intent(in   ) :: xx_nih
    type(type_par_arr_info),                                     intent(in   ) :: pai_y
    real(dp), dimension(pai_y%i1_nih:pai_y%i2_nih,1:nz), target, intent(  out) :: yy_nih
    integer,                                                     intent(in   ) :: nz

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'multiply_CSR_matrix_with_vector_2D'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_2D( AA, pai_x, xx_nih, pai_y, yy_nih, nz, kernel_multiply)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_CSR_matrix_with_vector_2D

  subroutine multiply_CSR_matrix_with_vector_local( AA, xx, yy)
    !< Evaluate the matrix-vector product yy = AA*xx

    ! In- and output variables:
    type(type_CSR_matrix_dp), intent(in   ) :: AA
    real(dp), dimension(:),          intent(in   ) :: xx
    real(dp), dimension(:),          intent(  out) :: yy

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'multiply_CSR_matrix_with_vector_local'
    integer                        :: i,k1,k2,k,j

    ! Add routine to path
    call init_routine( routine_name)

    ! Safety
    call assert( &
      (AA%n == size( xx,1)) .and. &
      (AA%m == size( yy,1)), &
      'sizes of x/y do not meet expectations of A')

    ! Perform CSR matrix multiplication
    do i = 1, AA%m

      yy( i) = 0._dp

      k1 = AA%ptr( i)
      k2 = AA%ptr( i+1)-1

      do k = k1, k2
        j = AA%ind( k)
        yy( i) = yy( i) + AA%val( k) * xx( j)
      end do

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine multiply_CSR_matrix_with_vector_local

  ! ===== Minimum/maximum over rows =====
  ! =====================================

  subroutine CSR_matrix_vector_min_over_row_1D( AA, pai_x, xx, pai_y, yy)
    !< yy(i) = min( xx(j)) over all j where AA(i,j) is non-zero (xx, yy distributed or hybrid)
    !< Rows without non-zero entries get yy(i) = huge(1._dp)

    ! In- and output variables:
    type(type_CSR_matrix_dp),       intent(in   ) :: AA
    type(type_par_arr_info),        intent(in   ) :: pai_x
    real(dp), dimension(:), target, intent(in   ) :: xx
    type(type_par_arr_info),        intent(in   ) :: pai_y
    real(dp), dimension(:), target, intent(  out) :: yy

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'CSR_matrix_vector_min_over_row_1D'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_1D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_min_over_row)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine CSR_matrix_vector_min_over_row_1D

  subroutine CSR_matrix_vector_min_over_row_2D( AA, pai_x, xx, pai_y, yy)
    !< yy(i,k) = min( xx(j,k)) over all j where AA(i,j) is non-zero (xx, yy distributed or hybrid)
    !< Rows without non-zero entries get yy(i,k) = huge(1._dp)

    ! In- and output variables:
    type(type_CSR_matrix_dp),         intent(in   ) :: AA
    type(type_par_arr_info),          intent(in   ) :: pai_x
    real(dp), dimension(:,:), target, intent(in   ) :: xx
    type(type_par_arr_info),          intent(in   ) :: pai_y
    real(dp), dimension(:,:), target, intent(  out) :: yy

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'CSR_matrix_vector_min_over_row_2D'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_2D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_min_over_row)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine CSR_matrix_vector_min_over_row_2D

  subroutine CSR_matrix_vector_max_over_row_1D( AA, pai_x, xx, pai_y, yy)
    !< yy(i) = max( xx(j)) over all j where AA(i,j) is non-zero (xx, yy distributed or hybrid)
    !< Rows without non-zero entries get yy(i) = -huge(1._dp)

    ! In- and output variables:
    type(type_CSR_matrix_dp),       intent(in   ) :: AA
    type(type_par_arr_info),        intent(in   ) :: pai_x
    real(dp), dimension(:), target, intent(in   ) :: xx
    type(type_par_arr_info),        intent(in   ) :: pai_y
    real(dp), dimension(:), target, intent(  out) :: yy

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'CSR_matrix_vector_max_over_row_1D'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_1D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_max_over_row)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine CSR_matrix_vector_max_over_row_1D

  subroutine CSR_matrix_vector_max_over_row_2D( AA, pai_x, xx, pai_y, yy)
    !< yy(i,k) = max( xx(j,k)) over all j where AA(i,j) is non-zero (xx, yy distributed or hybrid)
    !< Rows without non-zero entries get yy(i,k) = -huge(1._dp)

    ! In- and output variables:
    type(type_CSR_matrix_dp),         intent(in   ) :: AA
    type(type_par_arr_info),          intent(in   ) :: pai_x
    real(dp), dimension(:,:), target, intent(in   ) :: xx
    type(type_par_arr_info),          intent(in   ) :: pai_y
    real(dp), dimension(:,:), target, intent(  out) :: yy

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'CSR_matrix_vector_max_over_row_2D'

    ! Add routine to path
    call init_routine( routine_name)

    call apply_CSR_row_operation_2D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_max_over_row)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine CSR_matrix_vector_max_over_row_2D

  ! ===== Cumulative density function over rows =====
  ! =================================================

  subroutine CSR_matrix_vector_CDF_over_row( AA, pai_x, xx, pai_y, yy)
    !< yy(i,1:nz) = cumulative density function (CDF) of xx(j), over all j where AA(i,j)
    !< is non-zero (xx, yy distributed or hybrid; nz = size(yy,2) >= 2 is the number of bins)
    !<
    !< yy(i,k) is the value below which a fraction (k-1)/(nz-1) of those xx(j) lie, so
    !< yy(i,1) = min( xx(j)), yy(i,nz) = max( xx(j)); see kernel_CDF_over_row.
    !< Only the sparsity pattern of AA is used, not its values.
    !< Rows without non-zero entries get yy(i,:) = NaN

    ! In- and output variables:
    type(type_CSR_matrix_dp),         intent(in   ) :: AA
    type(type_par_arr_info),          intent(in   ) :: pai_x
    real(dp), dimension(:),   target, intent(in   ) :: xx
    type(type_par_arr_info),          intent(in   ) :: pai_y
    real(dp), dimension(:,:), target, intent(  out) :: yy

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'CSR_matrix_vector_CDF_over_row'

    ! Add routine to path
    call init_routine( routine_name)

    if (size( yy,2) < 2) call crash('a CDF needs at least two bins (min and max)')

    call apply_CSR_row_operation_1D_to_2D_wrapper( AA, pai_x, xx, pai_y, yy, kernel_CDF_over_row)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine CSR_matrix_vector_CDF_over_row

  ! ===== Kernels =====
  ! ===================

  subroutine kernel_multiply( AA, j1, j2, xx, i1, i2, yy)
    !< yy(i) = sum_j( AA(i,j) * xx(j))

    ! In- and output variables:
    type(type_CSR_matrix_dp),   intent(in   ) :: AA
    integer,                    intent(in   ) :: j1, j2, i1, i2
    real(dp), dimension(j1:j2), intent(in   ) :: xx
    real(dp), dimension(i1:i2), intent(  out) :: yy

    ! Local variables:
    integer :: i,k1,k2,k,j

    do i = AA%i1, AA%i2

      yy( i) = 0._dp

      k1 = AA%ptr( i)
      k2 = AA%ptr( i+1)-1

      do k = k1, k2
        j = AA%ind( k)
        yy( i) = yy( i) + AA%val( k) * xx( j)
      end do

    end do

  end subroutine kernel_multiply

  subroutine kernel_min_over_row( AA, j1, j2, xx, i1, i2, yy)
    !< yy(i) = min( xx(j)) over all j where AA(i,j) is non-zero

    ! In- and output variables:
    type(type_CSR_matrix_dp),   intent(in   ) :: AA
    integer,                    intent(in   ) :: j1, j2, i1, i2
    real(dp), dimension(j1:j2), intent(in   ) :: xx
    real(dp), dimension(i1:i2), intent(  out) :: yy

    ! Local variables:
    integer :: i,k1,k2,k,j

    do i = AA%i1, AA%i2

      k1 = AA%ptr( i)
      k2 = AA%ptr( i+1)-1

      if (k2 >= k1) then
        yy( i) = huge( 1._dp)
      else
        ! Empty row
        yy( i) = NaN
      end if

      do k = k1, k2
        j = AA%ind( k)
        yy( i) = min( yy( i), xx( j))
      end do

    end do

  end subroutine kernel_min_over_row

  subroutine kernel_max_over_row( AA, j1, j2, xx, i1, i2, yy)
    !< yy(i) = max( xx(j)) over all j where AA(i,j) is non-zero

    ! In- and output variables:
    type(type_CSR_matrix_dp),   intent(in   ) :: AA
    integer,                    intent(in   ) :: j1, j2, i1, i2
    real(dp), dimension(j1:j2), intent(in   ) :: xx
    real(dp), dimension(i1:i2), intent(  out) :: yy

    ! Local variables:
    integer :: i,k1,k2,k,j

    do i = AA%i1, AA%i2

      k1 = AA%ptr( i)
      k2 = AA%ptr( i+1)-1

      if (k2 >= k1) then
        yy( i) = -huge( 1._dp)
      else
        ! Empty row
        yy( i) = NaN
      end if

      do k = k1, k2
        j = AA%ind( k)
        yy( i) = max( yy( i), xx( j))
      end do

    end do

  end subroutine kernel_max_over_row

  subroutine kernel_CDF_over_row( AA, j1, j2, xx, i1, i2, nz, yy)
    !< yy(i,1:nz) = cumulative density function of xx(j) over all j where AA(i,j) is non-zero
    !<
    !< The n values xx(j) of a row are sorted ascendingly into a list. Bin k then lies at
    !< (fractional) position isc = 1 + (n-1) * (k-1) / (nz-1) in that list, and its value
    !< is linearly interpolated between the two neighbouring list entries. So the first bin
    !< is the minimum, the last bin the maximum, and e.g. for nz = 5 the middle bin is the median.

    ! In- and output variables:
    type(type_CSR_matrix_dp),        intent(in   ) :: AA
    integer,                         intent(in   ) :: j1, j2, i1, i2, nz
    real(dp), dimension(j1:j2),      intent(in   ) :: xx
    real(dp), dimension(i1:i2,1:nz), intent(  out) :: yy

    ! Local variables:
    real(dp), dimension(:), allocatable :: list
    integer                             :: i, k1, k2, n, k, ii0, ii1
    real(dp)                            :: isc, w0

    ! Scratch memory for the longest row owned by this process
    n = 0
    do i = AA%i1, AA%i2
      n = max( n, AA%ptr( i+1) - AA%ptr( i))
    end do
    allocate( list( n))

    do i = AA%i1, AA%i2

      k1 = AA%ptr( i)
      k2 = AA%ptr( i+1)-1
      n  = k2 + 1 - k1

      if (n == 0) then
        ! Empty row
        yy( i,:) = NaN
        cycle
      end if

      ! List and sort the values of xx in this row
      list( 1:n) = xx( AA%ind( k1:k2))
      call sort_ascending( list( 1:n))

      ! Interpolate the bins from the sorted list
      do k = 1, nz
        isc = 1._dp + (real( n,dp) - 1._dp) * (real( k,dp) - 1._dp) / real( nz-1,dp)
        ii0 = floor(   isc)
        ii1 = ceiling( isc)
        w0  = real( ii1,dp) - isc
        yy( i,k) = w0 * list( ii0) + (1._dp - w0) * list( ii1)
      end do

    end do

  end subroutine kernel_CDF_over_row

  ! ===== Memory architecture handling, shared by all operations =====
  ! ==================================================================

  subroutine apply_CSR_row_operation_1D_wrapper( AA, pai_x, xx, pai_y, yy, kernel, &
    buffer_xx_nih, buffer_yy_nih)
    !< Interface between the old, purely distributed memory architecture,
    !< and the new, hybrid distributed/shared memory architecture.

    ! In- and output variables:
    type(type_CSR_matrix_dp),                 intent(in   ) :: AA
    type(type_par_arr_info),                  intent(in   ) :: pai_x
    real(dp), dimension(:), target,           intent(in   ) :: xx
    type(type_par_arr_info),                  intent(in   ) :: pai_y
    real(dp), dimension(:), target,           intent(  out) :: yy
    procedure(CSR_row_operation_kernel)                     :: kernel
    real(dp), dimension(:), target, optional, intent(inout) :: buffer_xx_nih, buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter  :: routine_name = 'apply_CSR_row_operation_1D_wrapper'
    real(dp), dimension(:), pointer :: xx_nih => null()
    real(dp), dimension(:), pointer :: yy_nih => null()
    type(MPI_WIN)                   :: wxx_nih, wyy_nih

    ! Add routine to path
    call init_routine( routine_name)

    ! Make sure all processes on this node are done writing to the (shared) input
    ! before anyone starts reading it
    call sync_node

    call prepare_xx_nih_1D( pai_x, xx, xx_nih, wxx_nih, buffer_xx_nih)
    call prepare_yy_nih_1D( pai_y, yy, yy_nih, wyy_nih, buffer_yy_nih)

    call apply_CSR_row_operation_1D( AA, pai_x, xx_nih, pai_y, yy_nih, kernel)

    call release_xx_nih_1D( pai_x, xx, xx_nih, wxx_nih, buffer_xx_nih)
    call finalise_yy_nih_1D( pai_y, yy, yy_nih, wyy_nih, buffer_yy_nih)

    ! Make sure all processes on this node are done reading the shared buffers
    ! before anyone leaves (and possibly overwrites them in the next call)
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_CSR_row_operation_1D_wrapper

  subroutine apply_CSR_row_operation_2D_wrapper( AA, pai_x, xx, pai_y, yy, kernel, &
    buffer_xx_nih, buffer_yy_nih)
    !< Interface between the old, purely distributed memory architecture,
    !< and the new, hybrid distributed/shared memory architecture.

    ! In- and output variables:
    type(type_CSR_matrix_dp),                   intent(in   ) :: AA
    type(type_par_arr_info),                    intent(in   ) :: pai_x
    real(dp), dimension(:,:), target,           intent(in   ) :: xx
    type(type_par_arr_info),                    intent(in   ) :: pai_y
    real(dp), dimension(:,:), target,           intent(  out) :: yy
    procedure(CSR_row_operation_kernel)                       :: kernel
    real(dp), dimension(:,:), target, optional, intent(inout) :: buffer_xx_nih, buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter    :: routine_name = 'apply_CSR_row_operation_2D_wrapper'
    real(dp), dimension(:,:), pointer :: xx_nih => null()
    real(dp), dimension(:,:), pointer :: yy_nih => null()
    type(MPI_WIN)                     :: wxx_nih, wyy_nih
    integer                           :: nz

    ! Add routine to path
    call init_routine( routine_name)

    nz = size( xx,2)

    ! Make sure all processes on this node are done writing to the (shared) input
    ! before anyone starts reading it
    call sync_node

    call prepare_xx_nih_2D( pai_x, nz, xx, xx_nih, wxx_nih, buffer_xx_nih)
    call prepare_yy_nih_2D( pai_y, nz, yy, yy_nih, wyy_nih, buffer_yy_nih)

    call apply_CSR_row_operation_2D( AA, pai_x, xx_nih, pai_y, yy_nih, nz, kernel)

    call release_xx_nih_2D( pai_x, xx, xx_nih, wxx_nih, buffer_xx_nih)
    call finalise_yy_nih_2D( pai_y, nz, yy, yy_nih, wyy_nih, buffer_yy_nih)

    ! Make sure all processes on this node are done reading the shared buffers
    ! before anyone leaves (and possibly overwrites them in the next call)
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_CSR_row_operation_2D_wrapper

  subroutine apply_CSR_row_operation_1D_to_2D_wrapper( AA, pai_x, xx, pai_y, yy, kernel)
    !< Interface between the old, purely distributed memory architecture,
    !< and the new, hybrid distributed/shared memory architecture.

    ! In- and output variables:
    type(type_CSR_matrix_dp),               intent(in   ) :: AA
    type(type_par_arr_info),                intent(in   ) :: pai_x
    real(dp), dimension(:),   target,       intent(in   ) :: xx
    type(type_par_arr_info),                intent(in   ) :: pai_y
    real(dp), dimension(:,:), target,       intent(  out) :: yy
    procedure(CSR_row_operation_kernel_multi)             :: kernel

    ! Local variables:
    character(len=1024), parameter    :: routine_name = 'apply_CSR_row_operation_1D_to_2D_wrapper'
    real(dp), dimension(:),   pointer :: xx_nih => null()
    real(dp), dimension(:,:), pointer :: yy_nih => null()
    type(MPI_WIN)                     :: wxx_nih, wyy_nih
    integer                           :: nz

    ! Add routine to path
    call init_routine( routine_name)

    nz = size( yy,2)

    ! Make sure all processes on this node are done writing to the (shared) input
    ! before anyone starts reading it
    call sync_node

    call prepare_xx_nih_1D( pai_x, xx, xx_nih, wxx_nih)
    call prepare_yy_nih_2D( pai_y, nz, yy, yy_nih, wyy_nih)

    call apply_CSR_row_operation_1D_to_2D( AA, pai_x, xx_nih, pai_y, yy_nih, nz, kernel)

    call release_xx_nih_1D( pai_x, xx, xx_nih, wxx_nih)
    call finalise_yy_nih_2D( pai_y, nz, yy, yy_nih, wyy_nih)

    ! Make sure all processes on this node are done reading the shared buffers
    ! before anyone leaves (and possibly overwrites them in the next call)
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_CSR_row_operation_1D_to_2D_wrapper

  ! ===== Conversion between distributed and hybrid vectors, for the wrappers =====
  ! ===============================================================================
  !
  ! For an input vector xx (distributed or hybrid):
  !   - prepare_xx_nih_*: point xx_nih to a hybrid version of xx with filled halos:
  !       xx itself if it is already hybrid; otherwise buffer_xx_nih if provided,
  !       or else newly allocated shared memory, into which xx is copied.
  !   - release_xx_nih_*: undo prepare_xx_nih_* (deallocate only what it allocated).
  !
  ! For an output vector yy (distributed or hybrid):
  !   - prepare_yy_nih_*: point yy_nih to a hybrid version of yy, as above. No data are
  !       copied in: the kernels overwrite every row owned by this process, and only
  !       those are copied back.
  !   - finalise_yy_nih_*: if yy is distributed, copy the result from yy_nih
  !       back to yy, then undo prepare_yy_nih_*.
  !
  ! The *_2D versions treat the second dimension (of size nz) as independent layers.

  subroutine prepare_xx_nih_1D( pai_x, xx, xx_nih, wxx_nih, buffer_xx_nih)

    ! In- and output variables:
    type(type_par_arr_info),                  intent(in   ) :: pai_x
    real(dp), dimension(:), target,           intent(in   ) :: xx
    real(dp), dimension(:), pointer,          intent(inout) :: xx_nih
    type(MPI_WIN),                            intent(inout) :: wxx_nih
    real(dp), dimension(:), target, optional, intent(inout) :: buffer_xx_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'prepare_xx_nih_1D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_x%is_hybrid( xx)) then
      xx_nih => xx
    else
      if (present( buffer_xx_nih)) then
        ! Safety: writing into a buffer of the wrong size silently corrupts shared memory
        if (size( buffer_xx_nih,1) /= pai_x%n_nih) call crash('buffer_xx_nih has the wrong size')
        xx_nih => buffer_xx_nih
      else
        call allocate_dist_shared( xx_nih, wxx_nih, [1, pai_x%n_nih])
      end if
      call dist_to_hybrid( pai_x, xx, xx_nih)
      call basic_halo_exchange( pai_x, xx_nih)
    end if

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = &
      merge( 1, 0, .not. (pai_x%is_hybrid( xx) .or. present( buffer_xx_nih))))

  end subroutine prepare_xx_nih_1D

  subroutine release_xx_nih_1D( pai_x, xx, xx_nih, wxx_nih, buffer_xx_nih)

    ! In- and output variables:
    type(type_par_arr_info),                  intent(in   ) :: pai_x
    real(dp), dimension(:), target,           intent(in   ) :: xx
    real(dp), dimension(:), pointer,          intent(inout) :: xx_nih
    type(MPI_WIN),                            intent(inout) :: wxx_nih
    real(dp), dimension(:), target, optional, intent(in   ) :: buffer_xx_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'release_xx_nih_1D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_x%is_hybrid( xx) .or. present( buffer_xx_nih)) then
      nullify( xx_nih)
    else
      call deallocate_dist_shared( xx_nih, wxx_nih)
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine release_xx_nih_1D

  subroutine prepare_yy_nih_1D( pai_y, yy, yy_nih, wyy_nih, buffer_yy_nih)

    ! In- and output variables:
    type(type_par_arr_info),                  intent(in   ) :: pai_y
    real(dp), dimension(:), target,           intent(inout) :: yy
    real(dp), dimension(:), pointer,          intent(inout) :: yy_nih
    type(MPI_WIN),                            intent(inout) :: wyy_nih
    real(dp), dimension(:), target, optional, intent(inout) :: buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'prepare_yy_nih_1D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_y%is_hybrid( yy)) then
      yy_nih => yy
    else
      if (present( buffer_yy_nih)) then
        ! Safety: writing into a buffer of the wrong size silently corrupts shared memory
        if (size( buffer_yy_nih,1) /= pai_y%n_nih) call crash('buffer_yy_nih has the wrong size')
        yy_nih => buffer_yy_nih
      else
        call allocate_dist_shared( yy_nih, wyy_nih, [1, pai_y%n_nih])
      end if
    end if

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = &
      merge( 1, 0, .not. (pai_y%is_hybrid( yy) .or. present( buffer_yy_nih))))

  end subroutine prepare_yy_nih_1D

  subroutine finalise_yy_nih_1D( pai_y, yy, yy_nih, wyy_nih, buffer_yy_nih)

    ! In- and output variables:
    type(type_par_arr_info),                  intent(in   ) :: pai_y
    real(dp), dimension(:), target,           intent(inout) :: yy
    real(dp), dimension(:), pointer,          intent(inout) :: yy_nih
    type(MPI_WIN),                            intent(inout) :: wyy_nih
    real(dp), dimension(:), target, optional, intent(in   ) :: buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'finalise_yy_nih_1D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_y%is_hybrid( yy)) then
      nullify( yy_nih)
    else
      call hybrid_to_dist( pai_y, yy_nih, yy)
      if (present( buffer_yy_nih)) then
        nullify( yy_nih)
      else
        call deallocate_dist_shared( yy_nih, wyy_nih)
      end if
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine finalise_yy_nih_1D

  subroutine prepare_xx_nih_2D( pai_x, nz, xx, xx_nih, wxx_nih, buffer_xx_nih)

    ! In- and output variables:
    type(type_par_arr_info),                    intent(in   ) :: pai_x
    integer,                                    intent(in   ) :: nz
    real(dp), dimension(:,:), target,           intent(in   ) :: xx
    real(dp), dimension(:,:), pointer,          intent(inout) :: xx_nih
    type(MPI_WIN),                              intent(inout) :: wxx_nih
    real(dp), dimension(:,:), target, optional, intent(inout) :: buffer_xx_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'prepare_xx_nih_2D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_x%is_hybrid( xx)) then
      xx_nih => xx
    else
      if (present( buffer_xx_nih)) then
        ! Safety: writing into a buffer of the wrong shape silently corrupts shared memory
        if (size( buffer_xx_nih,1) /= pai_x%n_nih .or. size( buffer_xx_nih,2) /= nz) &
          call crash('buffer_xx_nih has the wrong shape')
        xx_nih => buffer_xx_nih
      else
        call allocate_dist_shared( xx_nih, wxx_nih, [1, pai_x%n_nih], [1, nz])
      end if
      call dist_to_hybrid( pai_x, nz, xx, xx_nih)
      call basic_halo_exchange( pai_x, nz, xx_nih)
    end if

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = &
      merge( 1, 0, .not. (pai_x%is_hybrid( xx) .or. present( buffer_xx_nih))))

  end subroutine prepare_xx_nih_2D

  subroutine release_xx_nih_2D( pai_x, xx, xx_nih, wxx_nih, buffer_xx_nih)

    ! In- and output variables:
    type(type_par_arr_info),                    intent(in   ) :: pai_x
    real(dp), dimension(:,:), target,           intent(in   ) :: xx
    real(dp), dimension(:,:), pointer,          intent(inout) :: xx_nih
    type(MPI_WIN),                              intent(inout) :: wxx_nih
    real(dp), dimension(:,:), target, optional, intent(in   ) :: buffer_xx_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'release_xx_nih_2D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_x%is_hybrid( xx) .or. present( buffer_xx_nih)) then
      nullify( xx_nih)
    else
      call deallocate_dist_shared( xx_nih, wxx_nih)
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine release_xx_nih_2D

  subroutine prepare_yy_nih_2D( pai_y, nz, yy, yy_nih, wyy_nih, buffer_yy_nih)

    ! In- and output variables:
    type(type_par_arr_info),                    intent(in   ) :: pai_y
    integer,                                    intent(in   ) :: nz
    real(dp), dimension(:,:), target,           intent(inout) :: yy
    real(dp), dimension(:,:), pointer,          intent(inout) :: yy_nih
    type(MPI_WIN),                              intent(inout) :: wyy_nih
    real(dp), dimension(:,:), target, optional, intent(inout) :: buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'prepare_yy_nih_2D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_y%is_hybrid( yy)) then
      yy_nih => yy
    else
      if (present( buffer_yy_nih)) then
        ! Safety: writing into a buffer of the wrong shape silently corrupts shared memory
        if (size( buffer_yy_nih,1) /= pai_y%n_nih .or. size( buffer_yy_nih,2) /= nz) &
          call crash('buffer_yy_nih has the wrong shape')
        yy_nih => buffer_yy_nih
      else
        call allocate_dist_shared( yy_nih, wyy_nih, [1, pai_y%n_nih], [1, nz])
      end if
    end if

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = &
      merge( 1, 0, .not. (pai_y%is_hybrid( yy) .or. present( buffer_yy_nih))))

  end subroutine prepare_yy_nih_2D

  subroutine finalise_yy_nih_2D( pai_y, nz, yy, yy_nih, wyy_nih, buffer_yy_nih)

    ! In- and output variables:
    type(type_par_arr_info),                    intent(in   ) :: pai_y
    integer,                                    intent(in   ) :: nz
    real(dp), dimension(:,:), target,           intent(inout) :: yy
    real(dp), dimension(:,:), pointer,          intent(inout) :: yy_nih
    type(MPI_WIN),                              intent(inout) :: wyy_nih
    real(dp), dimension(:,:), target, optional, intent(in   ) :: buffer_yy_nih

    ! Local variables:
    character(len=1024), parameter :: routine_name = 'finalise_yy_nih_2D'

    ! Add routine to path
    call init_routine( routine_name)

    if (pai_y%is_hybrid( yy)) then
      nullify( yy_nih)
    else
      call hybrid_to_dist( pai_y, nz, yy_nih, yy)
      if (present( buffer_yy_nih)) then
        nullify( yy_nih)
      else
        call deallocate_dist_shared( yy_nih, wyy_nih)
      end if
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine finalise_yy_nih_2D

  subroutine apply_CSR_row_operation_1D( AA, pai_x, xx_nih, pai_y, yy_nih, kernel)
    !< Apply a row operation to hybrid distributed/shared memory vectors

    ! In- and output variables:
    type(type_CSR_matrix_dp),                       intent(in   ) :: AA
    type(type_par_arr_info),                        intent(in   ) :: pai_x
    real(dp), dimension(pai_x%i1_nih:pai_x%i2_nih), intent(in   ) :: xx_nih
    type(type_par_arr_info),                        intent(in   ) :: pai_y
    real(dp), dimension(pai_y%i1_nih:pai_y%i2_nih), intent(  out) :: yy_nih
    procedure(CSR_row_operation_kernel)                           :: kernel

    ! Local variables:
    character(len=1024), parameter  :: routine_name = 'apply_CSR_row_operation_1D'
    real(dp), dimension(:), pointer :: xx_tot => null()
    type(MPI_WIN)                   :: wxx_tot

    ! Add routine to path
    call init_routine( routine_name)

    call check_CSR_matrix_matches_vectors( AA, pai_x, pai_y)

    if (AA%needs_x_tot == 1) then
      call allocate_dist_shared( xx_tot, wxx_tot, [1, AA%n])
      call gather_dist_shared_to_all( pai_x, xx_nih, xx_tot)
      call kernel( AA, 1, AA%n, xx_tot, pai_y%i1_nih, pai_y%i2_nih, yy_nih)
      call deallocate_dist_shared( xx_tot, wxx_tot)
    elseif (AA%needs_x_tot == 0) then
      call kernel( AA, pai_x%i1_nih, pai_x%i2_nih, xx_nih, pai_y%i1_nih, pai_y%i2_nih, yy_nih)
    else
      call crash('needs_x_tot not initialised')
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_CSR_row_operation_1D

  subroutine apply_CSR_row_operation_2D( AA, pai_x, xx_nih, pai_y, yy_nih, nz, kernel)
    !< Apply a row operation to hybrid distributed/shared memory vectors, layer by layer

    ! In- and output variables:
    type(type_CSR_matrix_dp),                                    intent(in   ) :: AA
    type(type_par_arr_info),                                     intent(in   ) :: pai_x
    real(dp), dimension(pai_x%i1_nih:pai_x%i2_nih,1:nz), target, intent(in   ) :: xx_nih
    type(type_par_arr_info),                                     intent(in   ) :: pai_y
    real(dp), dimension(pai_y%i1_nih:pai_y%i2_nih,1:nz), target, intent(  out) :: yy_nih
    integer,                                                     intent(in   ) :: nz
    procedure(CSR_row_operation_kernel)                                        :: kernel

    ! Local variables:
    character(len=1024), parameter  :: routine_name = 'apply_CSR_row_operation_2D'
    real(dp), dimension(:), pointer :: xx_1D_nih, yy_1D_nih
    integer                         :: k

    ! Add routine to path
    call init_routine( routine_name)

    do k = 1, nz
      xx_1D_nih => xx_nih( :,k)
      yy_1D_nih => yy_nih( :,k)
      call apply_CSR_row_operation_1D( AA, pai_x, xx_1D_nih, pai_y, yy_1D_nih, kernel)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_CSR_row_operation_2D

  subroutine apply_CSR_row_operation_1D_to_2D( AA, pai_x, xx_nih, pai_y, yy_nih, nz, kernel)
    !< Apply a row operation with nz outputs per row to a hybrid distributed/shared
    !< memory vector xx, writing to a hybrid distributed/shared memory array yy

    ! In- and output variables:
    type(type_CSR_matrix_dp),                            intent(in   ) :: AA
    type(type_par_arr_info),                             intent(in   ) :: pai_x
    real(dp), dimension(pai_x%i1_nih:pai_x%i2_nih),      intent(in   ) :: xx_nih
    type(type_par_arr_info),                             intent(in   ) :: pai_y
    real(dp), dimension(pai_y%i1_nih:pai_y%i2_nih,1:nz), intent(  out) :: yy_nih
    integer,                                             intent(in   ) :: nz
    procedure(CSR_row_operation_kernel_multi)                          :: kernel

    ! Local variables:
    character(len=1024), parameter  :: routine_name = 'apply_CSR_row_operation_1D_to_2D'
    real(dp), dimension(:), pointer :: xx_tot => null()
    type(MPI_WIN)                   :: wxx_tot

    ! Add routine to path
    call init_routine( routine_name)

    call check_CSR_matrix_matches_vectors( AA, pai_x, pai_y)

    if (AA%needs_x_tot == 1) then
      call allocate_dist_shared( xx_tot, wxx_tot, [1, AA%n])
      call gather_dist_shared_to_all( pai_x, xx_nih, xx_tot)
      call kernel( AA, 1, AA%n, xx_tot, pai_y%i1_nih, pai_y%i2_nih, nz, yy_nih)
      call deallocate_dist_shared( xx_tot, wxx_tot)
    elseif (AA%needs_x_tot == 0) then
      call kernel( AA, pai_x%i1_nih, pai_x%i2_nih, xx_nih, pai_y%i1_nih, pai_y%i2_nih, nz, yy_nih)
    else
      call crash('needs_x_tot not initialised')
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_CSR_row_operation_1D_to_2D

  subroutine check_CSR_matrix_matches_vectors( AA, pai_x, pai_y)
    !< Check that AA is finalised, and that its dimensions and parallelisation
    !< match those of the vectors x and y in y = A*x

    ! In- and output variables:
    type(type_CSR_matrix_dp), intent(in   ) :: AA
    type(type_par_arr_info),  intent(in   ) :: pai_x
    type(type_par_arr_info),  intent(in   ) :: pai_y

    if (.not. AA%is_finalised) call crash('A is not finalised')

    call assert( &
      (AA%m == pai_y%n) .and. &
      same_range( AA%i1, AA%i2, pai_y%i1, pai_y%i2) .and. &
      same_range( AA%i1_node, AA%i2_node, pai_y%i1_node, pai_y%i2_node) .and. &
      (AA%n == pai_x%n) .and.  &
      same_range( AA%j1, AA%j2, pai_x%i1, pai_x%i2) .and. &
      same_range( AA%j1_node, AA%j2_node, pai_x%i1_node, pai_x%i2_node), &
      'size of x doesnt meet expectations of A')

  end subroutine check_CSR_matrix_matches_vectors

  pure function same_range( i1a, i2a, i1b, i2b) result( res)
    !< Whether ranges i1a:i2a and i1b:i2b are the same; all empty ranges are the same,
    !< regardless of how they are written (e.g. 1:0 or 5:4, for a process that owns nothing)
    integer, intent(in) :: i1a, i2a, i1b, i2b
    logical             :: res
    if (i2a < i1a .and. i2b < i1b) then
      res = .true.
    else
      res = (i1a == i1b) .and. (i2a == i2b)
    end if
  end function same_range

end module CSR_matrix_vector_multiplication
