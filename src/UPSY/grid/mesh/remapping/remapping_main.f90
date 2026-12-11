module remapping_main

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mesh_basic, only: type_mesh
  use interpolation, only: remap_cons_2nd_order_1D
  use apply_maps, only: Atlas
  use parameters, only: NaN

  implicit none

  private

  public :: Atlas
  public :: map_from_vertical_to_vertical_2D_ocean

contains

  ! From a vertical grid to another within the same mesh
  subroutine map_from_vertical_to_vertical_2D_ocean( mesh, vert_src, vert_dst, d_src_partial, d_dst_partial)
    ! Map mesh data between vertical grids

    ! Input variables:
    type(type_mesh),                                       intent(in)  :: mesh
    real(dp), dimension(:),                                intent(in)  :: vert_src
    real(dp), dimension(:),                                intent(in)  :: vert_dst
    real(dp), dimension(mesh%vi1:mesh%vi2,size(vert_src)), intent(in)  :: d_src_partial
    real(dp), dimension(mesh%vi1:mesh%vi2,size(vert_dst)), intent(out) :: d_dst_partial

    ! Local variables:
    character(len=1024), parameter     :: routine_name = 'map_from_vertical_to_vertical_2D_ocean'
    integer                            :: vi, k
    logical                            :: got_ocean
    integer, dimension(:), allocatable :: z_mask_old, z_mask_new
    real(dp)                           :: z_floor, z_ceil

    ! Add routine to path
    call init_routine( routine_name)

    ! allocate mask for valid points in a data column
    allocate( z_mask_old( size( vert_src)))
    allocate( z_mask_new( size( vert_dst)))

    do vi = mesh%vi1, mesh%vi2

      ! Initialise logical to check whether any ocean values available
      got_ocean = .false.

      ! Check whether ocean present
      do k = 1, size(vert_src)
        if (.not. isnan(d_src_partial( vi, k))) then
          got_ocean = .true.
        end if
      end do

      if (got_ocean) then

        ! Initialise full column as available ocean
        z_mask_old = 1

        ! Check depth of ocean floor and set mask to 0 below bedrock
        if (.not. isnan(d_src_partial( vi, size( vert_src)))) then

          ! Ocean floor lies below vertical limit of provided data
          z_floor = vert_src( size( vert_src)) + (vert_src( 2) - vert_src( 1))

        else

          ! Track from bottom upwards until ocean data found
          k = size( vert_src)

          do while (isnan(d_src_partial( vi,k)))
            ! Set level to bedrock (unavailable ocean)
            z_mask_old( k) = 0
            z_floor = vert_src( k)
            k = k - 1
          end do

        end if

        ! Check depth of ocean ceil and set mask to 0 above ice shelf draft
        if (.not. isnan(d_src_partial( vi, 1))) then

          ! Ocean ceil is at surface
          z_ceil = -1._dp

        else

          ! Track from top downards until ocean data found
          k = 1

          do while (isnan(d_src_partial( vi,k)))
            ! Set level to ice shelf (unavailable ocean)
            z_mask_old( k) = 0
            z_ceil = vert_src( k)
            k = k + 1
          end do

        end if

        ! Determine new vertical mask
        z_mask_new = 0

        do k = 1, size(vert_dst)
          if ((vert_dst( k) < z_floor) .and. (vert_dst( k) > z_ceil)) then
            z_mask_new( k) = 1
          end if
        end do

        ! Regrid vertical column
        call remap_cons_2nd_order_1D( vert_src, z_mask_old, d_src_partial( vi,:), &
                                      vert_dst, z_mask_new, d_dst_partial( vi,:))

      else

        ! This grid cell isn't ocean at all
        z_mask_new = 0

      end if

      ! Fill masked values with NaN
      do k = 1, size( vert_dst)
        if (z_mask_new( k) == 0) then
          d_dst_partial( vi,k) = NaN
        end if
      end do

    end do

    ! Clean up after yourself
    deallocate( z_mask_old)
    deallocate( z_mask_new)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine map_from_vertical_to_vertical_2D_ocean

end module remapping_main
