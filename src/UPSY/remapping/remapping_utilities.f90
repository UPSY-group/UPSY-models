module remapping_utilities

  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use ugrid_basic, only: type_ugrid
  use CSR_matrix_mod, only: type_CSR_matrix_dp
  use floodfill_basics, only: type_floodfill
  use plane_geometry, only: calc_convex_polygon_intersection
  use line_integrals, only: calc_line_integrals_around_polygon
  use checksum_mod, only: checksum
  use crash_mod, only: crash

  implicit none

  private

  public :: allocate_remapping_CSR_matrix, calc_line_integral_matrices

contains

  subroutine allocate_remapping_CSR_matrix( ugrid_src, ugrid_dst, M)

    ! In/output variables:
    type(type_ugrid),         intent(in   ) :: ugrid_src
    type(type_ugrid),         intent(in   ) :: ugrid_dst
    type(type_CSR_matrix_dp), intent(inout) :: M

    ! Local variables:
    character(len=*), parameter :: routine_name = 'allocate_remapping_CSR_matrix'

    ! Add routine to path
    call init_routine( routine_name)

    call M%allocate( &
      ugrid_dst%pai%n, &
      ugrid_src%pai%n, &
      ugrid_dst%pai%n_loc, &
      ugrid_src%pai%n_loc, &
      1, &
      ugrid_src%pai, &
      ugrid_dst%pai)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine allocate_remapping_CSR_matrix

  subroutine calc_line_integral_matrices( ugrid_src, ugrid_dst, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      M_xdy, M_mxydx, M_xydy)

    ! Calculate the three line integral matrices M_xdy, M_mxydx, M_xydy, where:
    !
    ! M_xdy(i,j) = [the line integral of [x dy] around the intersection of destination
    !               ugrid face i and source ugrid face j]
    !
    ! ... and similarly for M_mxydx and M_xydy

    ! In/output variables:
    type(type_ugrid),         intent(inout) :: ugrid_src
    type(type_ugrid),         intent(inout) :: ugrid_dst
    integer, dimension(:),    intent(in   ) :: i_ugrid_to_i_grid_src
    integer, dimension(:),    intent(in   ) :: i_grid_to_i_ugrid_src
    integer, dimension(:),    intent(in   ) :: i_ugrid_to_i_grid_dst
    integer, dimension(:),    intent(in   ) :: i_grid_to_i_ugrid_dst
    type(type_CSR_matrix_dp), intent(inout) :: M_xdy
    type(type_CSR_matrix_dp), intent(inout) :: M_mxydx
    type(type_CSR_matrix_dp), intent(inout) :: M_xydy

    ! Local variables:
    character(len=*), parameter           :: routine_name = 'calc_line_integral_matrices'
    integer                               :: face_index_src, i_src
    integer                               :: face_index_dst, i_dst
    real(dp), dimension(:,:), allocatable :: poly_src
    real(dp), dimension(:,:), allocatable :: poly_dst
    real(dp), dimension(:,:), allocatable :: poly_box_src
    logical                               :: do_skip
    type(type_floodfill)                  :: floodfill_src
    real(dp), dimension(2)                :: p
    integer                               :: ncycles
    real(dp), dimension(:,:), allocatable :: poly_intersect
    real(dp)                              :: LI_xdy, LI_mxydx, LI_xydy
    logical                               :: found_any_intersection

    ! Add routine to path
    call init_routine( routine_name)

    ! Bounding box of the source ugrid as a polygon
    allocate( poly_box_src( 4,2))
    poly_box_src( 1,:) = [ugrid_src%xmin, ugrid_src%ymin]
    poly_box_src( 2,:) = [ugrid_src%xmax, ugrid_src%ymin]
    poly_box_src( 3,:) = [ugrid_src%xmax, ugrid_src%ymax]
    poly_box_src( 4,:) = [ugrid_src%xmin, ugrid_src%ymax]

    call allocate_remapping_CSR_matrix( ugrid_src, ugrid_dst, M_xdy)
    call allocate_remapping_CSR_matrix( ugrid_src, ugrid_dst, M_mxydx)
    call allocate_remapping_CSR_matrix( ugrid_src, ugrid_dst, M_xydy)

    call floodfill_src%create( &
      ugrid_src%nFaces, ugrid_src%face_face_connectivity_n, ugrid_src%face_face_connectivity)

    face_index_src = 1
    do i_dst = ugrid_dst%pai%i1, ugrid_dst%pai%i2

      ! The destination ugrid face corresponding to this destination grid cell; for
      ! lon/lat-grids, the ugrid only contains the cells overlapping the bounding box,
      ! so the other rows remain empty
      face_index_dst = i_grid_to_i_ugrid_dst( i_dst)
      if (face_index_dst == 0) then
        call M_xdy%add_empty_row  ( i_dst)
        call M_mxydx%add_empty_row( i_dst)
        call M_xydy%add_empty_row ( i_dst)
        cycle
      end if

      ! The polygon describing this destination mesh Voronoi cell
      call ugrid_dst%get_face_as_polygon( face_index_dst, poly_dst)

      ! Assign NaN to destination ugrid faces lying completely outside of the source ugrid bounding box
      call calc_convex_polygon_intersection( poly_box_src, poly_dst, poly_intersect)
      if (.not. allocated( poly_intersect)) then
        call M_xdy%add_empty_row  ( i_dst)
        call M_mxydx%add_empty_row( i_dst)
        call M_xydy%add_empty_row ( i_dst)
        cycle
      end if

      ! Initialise map and stack with the source face
      ! containing the centroid of the destination face
      call approximate_polygon_centroid( poly_intersect, p)
      call ugrid_src%find_containing_face( p, face_index_src)

      call floodfill_src%initialise_floodfill_at_single_node( face_index_src)

      ncycles = 0
      found_any_intersection = .false.
      do while (floodfill_src%stack_front_ii2 >= floodfill_src%stack_front_ii1)

        ! Safety
        ncycles = ncycles + 1
        if (ncycles > ugrid_src%nFaces) call crash('floodfill-style outward search got stuck')

        ! Take the first source vertex from the stack
        call floodfill_src%take_first_element_from_front_stack( face_index_src)

        ! Get this source grid face as a polygon
        call ugrid_src%get_face_as_polygon( face_index_src, poly_src)

        ! Calculate intersection
        call calc_convex_polygon_intersection( poly_src, poly_dst, poly_intersect)

        if (.not. allocated( poly_intersect)) then
          if (ncycles == 1) then
            ! If the first source ugrid face we try doesn't intersect
            ! the destination ugrid face, we must still try its neighbours
            call floodfill_src%add_unchecked_neighbours_to_front_stack( face_index_src)
          end if
          cycle
        else
          found_any_intersection = .true.
        end if

        ! Calculate the three line integrals around the perimeter of the intersection
        call calc_line_integrals_around_polygon( poly_intersect, &
          LI_xdy, LI_mxydx, LI_xydy)

        ! Add line integrals to sparse matrices
        i_src = i_ugrid_to_i_grid_src( face_index_src)
        call M_xdy%add_entry  ( i_dst, i_src, LI_xdy)
        call M_mxydx%add_entry( i_dst, i_src, LI_mxydx)
        call M_xydy%add_entry ( i_dst, i_src, LI_xydy)

        ! Add non-checked neighbours to the stack to continue the floodfill-style outward expansion
        call floodfill_src%add_unchecked_neighbours_to_front_stack( face_index_src)

      end do

      ! Safety
      if (.not. found_any_intersection) call crash('could not find any intersecting source ugrid faces ' // &
        'for destination ugrid face {int_01}', int_01 = face_index_dst)

    end do

    call M_xdy%finalise()
    call M_mxydx%finalise()
    call M_xydy%finalise()

    call checksum( M_xdy  , 'M_xdy'  )
    call checksum( M_mxydx, 'M_mxydx')
    call checksum( M_xydy , 'M_xydy' )

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_line_integral_matrices

  pure subroutine approximate_polygon_centroid( poly, p)
    real(dp), dimension(:,:), intent(in   ) :: poly
    real(dp), dimension(2),   intent(  out) :: p
    integer :: i, n
    real(dp) :: n_dp
    n = size( poly,1)
    n_dp = real( n,dp)
    p = 0._dp
    do i = 1, n
      p = p + poly( i,:) / n_dp
    end do
  end subroutine approximate_polygon_centroid

end module remapping_utilities