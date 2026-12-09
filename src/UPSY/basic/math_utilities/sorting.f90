module sorting

  ! Sorting routines

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine

  implicit none

contains

  subroutine quick_n_dirty_sort( f, ii)
    ! Inefficient but simple sorting algorithm
    ! Sort f ascending and return list of new indices

    ! In/output variables:
    real(dp), dimension(:), intent(inout) :: f
    integer,  dimension(:), intent(inout) :: ii

    ! Local variables:
    character(len=256), parameter :: routine_name = 'quick_n_dirty_sort'
    integer                       :: n, i, j, iia, iib
    real(dp)                      :: a, b

    ! Add routine to path
    call init_routine( routine_name)

    ! Number of elements
    n = size( f,1)

    ! Initialise current indices
    do i = 1, n
      ii( i) = i
    end do

    ! Sort
    do i = 1, n-1
      do j = i+1, n
        if (f( i) > f( j)) then

          a   = f(  i)
          b   = f(  j)
          iia = ii( i)
          iib = ii( j)

          f(  i) = b
          f(  j) = a
          ii( i) = iib
          ii( j) = iia

        end if
      end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine quick_n_dirty_sort

  pure subroutine sort_ascending( f)
    !< Sort f ascending, in place (heapsort; O(n log n), non-recursive)
    !<
    !< NOTE: no init_routine/finalise_routine here, as this is meant to be
    !< called inside loops (e.g. once for every row of a matrix).
    !< NOTE: the order is undefined if f contains NaN.

    ! In/output variables:
    real(dp), dimension(:), intent(inout) :: f

    ! Local variables:
    integer  :: n, i
    real(dp) :: tmp

    n = size( f,1)

    ! Arrange f into a max-heap
    do i = n/2, 1, -1
      call sift_down( f, i, n)
    end do

    ! Repeatedly move the largest remaining element to the end
    do i = n, 2, -1
      tmp    = f( 1)
      f( 1)  = f( i)
      f( i)  = tmp
      call sift_down( f, 1, i-1)
    end do

  end subroutine sort_ascending

  pure subroutine sift_down( f, i_start, n)
    !< Restore the max-heap property of f(1:n), for the subtree rooted at i_start

    ! In/output variables:
    real(dp), dimension(:), intent(inout) :: f
    integer,                intent(in   ) :: i_start, n

    ! Local variables:
    integer  :: i, j
    real(dp) :: tmp

    i = i_start
    do while (2*i <= n)
      ! j = the larger of the two children of i
      j = 2*i
      if (j < n) then
        if (f( j+1) > f( j)) j = j+1
      end if
      if (f( i) >= f( j)) exit
      tmp   = f( i)
      f( i) = f( j)
      f( j) = tmp
      i = j
    end do

  end subroutine sift_down

end module sorting
