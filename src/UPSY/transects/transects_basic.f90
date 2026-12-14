module transects_basic

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mpi_basic, only: par
  use mpi_distributed_memory, only: partition_list

  implicit none

  private

  public :: atype_transect

  type, abstract :: atype_transect

      ! Transect geometry
      character(len=1024)                   :: name
      real(dp)                              :: dx
      integer                               :: nV, vi1, vi2, nV_loc
      real(dp), dimension(:,:), allocatable :: V

    contains

      procedure, public :: calc_vertices_from_waypoints => calc_transect_vertices_from_waypoints

  end type atype_transect

contains

  subroutine calc_transect_vertices_from_waypoints( self, waypoints, dx)
    !< Generate transect vertices spaced dx apart along waypoints

    ! In/output variables:
    class(atype_transect),    intent(inout) :: self
    real(dp), dimension(:,:), intent(in   ) :: waypoints
    real(dp),                 intent(in   ) :: dx

    ! Local variables:
    character(len=*), parameter            :: routine_name = 'calc_transect_vertices_from_waypoints'
    real(dp), dimension(size(waypoints,1)) :: wp_dist_along_transect
    integer                                :: i_wp, n_wp
    integer                                :: i
    real(dp)                               :: dist_along_transect, dist_between_waypoints, w

    ! Add routine to path
    call init_routine( routine_name)

    n_wp = size( waypoints,1)

    ! Calculate distance along transect for all the waypoints
    wp_dist_along_transect(1) = 0._dp
    do i_wp = 2, n_wp
      wp_dist_along_transect( i_wp) = wp_dist_along_transect( i_wp-1) + &
        norm2( waypoints( i_wp,:) - waypoints( i_wp-1,:))
    end do

    ! Calculate number of transect vertices
    self%nV = floor( wp_dist_along_transect( n_wp) / dx)
    allocate( self%V( self%nV,2))

    ! Create transect vertices
    do i = 1, self%nV

      dist_along_transect = real(i-1,dp) * dx
      i_wp = 2
      do while (wp_dist_along_transect( i_wp) < dist_along_transect)
        i_wp = i_wp + 1
      end do

      dist_between_waypoints = dist_along_transect - wp_dist_along_transect( i_wp-1)
      w = dist_between_waypoints / (wp_dist_along_transect( i_wp) - wp_dist_along_transect( i_wp-1))
      self%V( i,:) = (1._dp - w) * waypoints( i_wp-1,:) + w * waypoints( i_wp,:)

    end do

    ! Parallelisation
    call partition_list( self%nV, par%i, par%n, self%vi1, self%vi2)
    self%nV_loc = self%vi2 + 1 - self%vi1

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_transect_vertices_from_waypoints

end module transects_basic