submodule( ugrid_basic) build_from_lonlat_grid_mod

use projections_main, only: projections, atype_projection

contains

  subroutine build_from_lonlat_grid( ugrid, lonlat_grid, lonlat_grid_Arakawa_grid, &
    i_ugrid_to_i_grid, i_grid_to_i_ugrid, choice_projection, xmin, xmax, ymin, ymax)

    ! In/output variables:
    type(type_ugrid),                   intent(inout) :: ugrid
    type(type_lonlat_grid),             intent(in   ) :: lonlat_grid
    type(type_Arakawa_grid),            intent(in   ) :: lonlat_grid_Arakawa_grid
    integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid
    integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid
    character(len=*),         optional, intent(in   ) :: choice_projection
    real(dp),                 optional, intent(in   ) :: xmin, xmax, ymin, ymax

    ! Local variables:
    character(len=*), parameter          :: routine_name = 'build_from_lonlat_grid'
    class(atype_projection), allocatable :: projection
    logical, dimension(:,:), allocatable :: is_in_bounding_box
    logical                              :: contains_south_pole
    logical                              :: contains_north_pole
    integer, dimension(:,:), allocatable :: agrid_to_face_index
    integer, dimension(:,:), allocatable :: bgrid_to_node_index
    integer, dimension(:,:), allocatable :: face_index_to_agrid
    integer, dimension(:,:), allocatable :: node_index_to_bgrid
    integer                              :: node_index_south_pole
    integer                              :: node_index_north_pole
    integer                              :: i,j,n,fi

    ! Add routine to path
    call init_routine( routine_name)

    call check_nonoptional_optionals( choice_projection, xmin, xmax, ymin, ymax)

    if (.not. lonlat_grid_Arakawa_grid == Arakawa_grid%a()) &
      call crash('only defined for Arakawa a grid')

    ! Bounding box
    ugrid%xmin = xmin
    ugrid%xmax = xmax
    ugrid%ymin = ymin
    ugrid%ymax = ymax

    ugrid%tol_dist = 1._dp

    ! Projection
    projection = projections%create_from_str( choice_projection)

    call mark_cells_intersecting_bounding_box( lonlat_grid, &
      projection, xmin, xmax, ymin, ymax, is_in_bounding_box, &
      contains_south_pole, contains_north_pole)

    call calc_grid_to_face_node_index_translation_tables( ugrid, lonlat_grid, &
      is_in_bounding_box, contains_south_pole, contains_north_pole, &
      agrid_to_face_index, bgrid_to_node_index, face_index_to_agrid, node_index_to_bgrid, &
      node_index_south_pole, node_index_north_pole)

    call calc_face_node_coordinates( ugrid, lonlat_grid, &
      projection, face_index_to_agrid, node_index_to_bgrid, &
      node_index_south_pole, node_index_north_pole)

    call calc_face_node_connectivity( ugrid, lonlat_grid, face_index_to_agrid, bgrid_to_node_index)
    call calc_face_face_connectivity( ugrid, lonlat_grid, &
      is_in_bounding_box, agrid_to_face_index, face_index_to_agrid)

    ! Parallelisation info
    ugrid%pai = lonlat_grid%pai

    ! Translation tables
    allocate( i_ugrid_to_i_grid( ugrid%nFaces), source = 0)
    allocate( i_grid_to_i_ugrid( lonlat_grid%n), source = 0)
    do fi = 1, ugrid%nFaces
      i = face_index_to_agrid( fi,1)
      j = face_index_to_agrid( fi,2)
      n = lonlat_grid%ij2n( i,j)
      if (is_in_bounding_box( i,j)) then
        i_ugrid_to_i_grid( fi) = n
        i_grid_to_i_ugrid( n ) = fi
      else
        call crash('programming error - mismatch between face_index_to_agrid and is_in_bounding_box')
      end if
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine build_from_lonlat_grid

  subroutine check_nonoptional_optionals( choice_projection, xmin, xmax, ymin, ymax)

    ! In/output variables:
    character(len=*), optional, intent(in) :: choice_projection
    real(dp),         optional, intent(in) :: xmin, xmax, ymin, ymax

    ! Local variables:
    character(len=*), parameter :: routine_name = 'check_nonoptional_optionals'

    ! Add routine to path
    call init_routine( routine_name)

    if (.not. present( choice_projection)) call crash('needs argument choice_projection')
    if (.not. present( xmin             )) call crash('needs argument xmin')
    if (.not. present( xmax             )) call crash('needs argument xmax')
    if (.not. present( ymin             )) call crash('needs argument ymin')
    if (.not. present( ymax             )) call crash('needs argument ymax')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine check_nonoptional_optionals

  subroutine mark_cells_intersecting_bounding_box( lonlat_grid, &
    projection, xmin, xmax, ymin, ymax, is_in_bounding_box, &
    contains_south_pole, contains_north_pole)
    ! Mark all lon/lat cells that intersect the x/y bounding box

    ! In/output variables:
    type(type_lonlat_grid),               intent(in   ) :: lonlat_grid
    class(atype_projection),              intent(in   ) :: projection
    real(dp), optional,                   intent(in   ) :: xmin, xmax, ymin, ymax
    logical, dimension(:,:), allocatable, intent(  out) :: is_in_bounding_box
    logical,                              intent(  out) :: contains_south_pole
    logical,                              intent(  out) :: contains_north_pole

    ! Local variables:
    character(len=*), parameter          :: routine_name = 'mark_cells_intersecting_bounding_box'
    integer                              :: i,j
    real(dp)                             :: lon1, lon2, lat1, lat2
    real(dp)                             :: x1, x2, x3, x4
    real(dp)                             :: y1, y2, y3, y4
    real(dp)                             :: x, y

    ! Add routine to path
    call init_routine( routine_name)

    allocate( is_in_bounding_box( lonlat_grid%nlon, lonlat_grid%nlat), source = .false.)

    do i = 1, lonlat_grid%nlon
    do j = 1, lonlat_grid%nlat

      lon1 = lonlat_grid%lon( i) - lonlat_grid%dlon / 2._dp
      lon2 = lonlat_grid%lon( i) + lonlat_grid%dlon / 2._dp
      lat1 = min( 180._dp, max( -180._dp, lonlat_grid%lat( j) - lonlat_grid%dlat / 2._dp ))
      lat2 = min( 180._dp, max( -180._dp, lonlat_grid%lat( j) + lonlat_grid%dlat / 2._dp ))

      x1 = projection%x( lon1, lat1)
      y1 = projection%y( lon1, lat1)
      x2 = projection%x( lon1, lat2)
      y2 = projection%y( lon1, lat2)
      x3 = projection%x( lon2, lat1)
      y3 = projection%y( lon2, lat1)
      x4 = projection%x( lon2, lat2)
      y4 = projection%y( lon2, lat2)

      is_in_bounding_box( i,j) = &
        (x1 >= xmin .and. x1 <= xmax .and. y1 >= ymin .and. y1 <= ymax) .or. &
        (x2 >= xmin .and. x2 <= xmax .and. y2 >= ymin .and. y2 <= ymax) .or. &
        (x3 >= xmin .and. x3 <= xmax .and. y3 >= ymin .and. y3 <= ymax) .or. &
        (x4 >= xmin .and. x4 <= xmax .and. y4 >= ymin .and. y4 <= ymax)

    end do
    end do

    ! Check if the bounding box contains the south pole
    x = projection%x( 0._dp, -90._dp)
    y = projection%y( 0._dp, -90._dp)
    contains_south_pole = (x >= xmin .and. x <= xmax .and. y >= ymin .and. y <= ymax)

    ! Check if the bounding box contains the north pole
    x = projection%x( 0._dp, 90._dp)
    y = projection%y( 0._dp, 90._dp)
    contains_north_pole = (x >= xmin .and. x <= xmax .and. y >= ymin .and. y <= ymax)

    ! Safety
    if (contains_south_pole .and. contains_north_pole) &
      call crash('bounding box somehow contains both the south pole and the north pole')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine mark_cells_intersecting_bounding_box

  subroutine calc_grid_to_face_node_index_translation_tables( ugrid, lonlat_grid, &
    is_in_bounding_box, contains_south_pole, contains_north_pole, &
    agrid_to_face_index, bgrid_to_node_index, face_index_to_agrid, node_index_to_bgrid, &
    node_index_south_pole, node_index_north_pole)
    ! Map lon/lat-grid a- and b-grid points to ugrid faces and nodes

    ! In/output variables:
    type(type_ugrid),                     intent(inout) :: ugrid
    type(type_lonlat_grid),               intent(in   ) :: lonlat_grid
    logical, dimension(:,:),              intent(in   ) :: is_in_bounding_box
    logical,                              intent(in   ) :: contains_south_pole
    logical,                              intent(in   ) :: contains_north_pole
    integer, dimension(:,:), allocatable, intent(  out) :: agrid_to_face_index
    integer, dimension(:,:), allocatable, intent(  out) :: bgrid_to_node_index
    integer, dimension(:,:), allocatable, intent(  out) :: face_index_to_agrid
    integer, dimension(:,:), allocatable, intent(  out) :: node_index_to_bgrid
    integer,                              intent(  out) :: node_index_south_pole
    integer,                              intent(  out) :: node_index_north_pole

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_grid_to_face_node_index_translation_tables'
    integer                     :: i,j,ip1

    ! Add routine to path
    call init_routine( routine_name)

    allocate( agrid_to_face_index( lonlat_grid%nlon ,  lonlat_grid%nlat      ), source = 0)
    allocate( bgrid_to_node_index( lonlat_grid%nlon ,  lonlat_grid%nlat+1    ), source = 0)
    allocate( face_index_to_agrid( lonlat_grid%nlon *  lonlat_grid%nlat   , 2), source = 0)
    allocate( node_index_to_bgrid( lonlat_grid%nlon * (lonlat_grid%nlat+1), 2), source = 0)

    ! Number of nodes and faces in the ugrid
    ugrid%nFaces = 0
    ugrid%nNodes = 0

    ! Start with the pole if needed
    if (contains_south_pole) then
      ugrid%nNodes = 1
      node_index_south_pole = 1
    elseif (contains_north_pole) then
      ugrid%nNodes = 1
      node_index_north_pole = 1
    end if

    do i = 1, lonlat_grid%nlon
    do j = 1, lonlat_grid%nlat

      if (i < lonlat_grid%nlon) then
        ip1 = i+1
      else
        ip1 = 1
      end if

      if (is_in_bounding_box( i,j)) then

        ugrid%nFaces = ugrid%nFaces + 1
        agrid_to_face_index( i,j) = ugrid%nFaces
        face_index_to_agrid( ugrid%nFaces,:) = [i,j]

        ! Southwest node [i,j]
        if (bgrid_to_node_index( i,j) == 0) then
          if (j == 1) then
            ! This node is the south pole
            bgrid_to_node_index( i,j) = node_index_south_pole
            node_index_to_bgrid( node_index_south_pole,:) = [i,j]
          else
            ugrid%nNodes = ugrid%nNodes + 1
            bgrid_to_node_index( i,j) = ugrid%nNodes
            node_index_to_bgrid( ugrid%nNodes,:) = [i,j]
          end if
        end if

        ! Southeast node [i+1,j]
        if (bgrid_to_node_index( ip1,j) == 0) then
          if (j == 1) then
            ! This node is the south pole
            bgrid_to_node_index( ip1,j) = node_index_south_pole
            node_index_to_bgrid( node_index_south_pole,:) = [ip1,j]
          else
            ugrid%nNodes = ugrid%nNodes + 1
            bgrid_to_node_index( ip1,j) = ugrid%nNodes
            node_index_to_bgrid( ugrid%nNodes,:) = [ip1,j]
          end if
        end if

        ! Northeast node [i+1,j+1]
        if (bgrid_to_node_index( ip1,j+1) == 0) then
          if (j == lonlat_grid%nlat) then
            ! This node is the north pole
            bgrid_to_node_index( ip1,j+1) = node_index_north_pole
            node_index_to_bgrid( node_index_north_pole,:) = [ip1,j+1]
          else
            ugrid%nNodes = ugrid%nNodes + 1
            bgrid_to_node_index( ip1,j+1) = ugrid%nNodes
            node_index_to_bgrid( ugrid%nNodes,:) = [ip1,j+1]
          end if
        end if

        ! Northwest node [i,j+1]
        if (bgrid_to_node_index( i,j+1) == 0) then
          if (j == lonlat_grid%nlat) then
            ! This node is the north pole
            bgrid_to_node_index( i,j+1) = node_index_north_pole
            node_index_to_bgrid( node_index_north_pole,:) = [i,j+1]
          else
            ugrid%nNodes = ugrid%nNodes + 1
            bgrid_to_node_index( i,j+1) = ugrid%nNodes
            node_index_to_bgrid( ugrid%nNodes,:) = [i,j+1]
          end if
        end if

      end if

    end do
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_grid_to_face_node_index_translation_tables

  subroutine calc_face_node_coordinates( ugrid, lonlat_grid, &
    projection, face_index_to_agrid, node_index_to_bgrid, &
    node_index_south_pole, node_index_north_pole)

    ! In/output variables:
    type(type_ugrid),        intent(inout) :: ugrid
    type(type_lonlat_grid),  intent(in   ) :: lonlat_grid
    class(atype_projection), intent(in   ) :: projection
    integer, dimension(:,:), intent(in   ) :: face_index_to_agrid
    integer, dimension(:,:), intent(in   ) :: node_index_to_bgrid
    integer,                 intent(in   ) :: node_index_south_pole
    integer,                 intent(in   ) :: node_index_north_pole

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_face_node_coordinates'
    integer                     :: fi, ni, ii, jj, i, j
    real(dp)                    :: lon, lat, x, y

    ! Add routine to path
    call init_routine( routine_name)

    ! Node coordinates
    call allocate_dist_shared( ugrid%node_coordinates, ugrid%wnode_coordinates, [1, ugrid%nNodes], [1, 2])
    if (par%node_primary) then
      do ni = 1, ugrid%nNodes

        ii = node_index_to_bgrid( ni,1)
        jj = node_index_to_bgrid( ni,2)

        lon = lonlat_grid%lon( ii) - lonlat_grid%dlon / 2._dp

        if (ni == node_index_south_pole) then
          lat = -90._dp
        elseif (ni == node_index_north_pole) then
          lat = 90._dp
        else
          lat = lonlat_grid%lat( jj) - lonlat_grid%dlat / 2._dp
        end if

        x = projection%x( lon, lat)
        y = projection%y( lon, lat)
        ugrid%node_coordinates( ni,:) = [x,y]

      end do
    end if
    call sync_node

    ! Face coordinates
    call allocate_dist_shared( ugrid%face_coordinates, ugrid%wface_coordinates, [1, ugrid%nFaces], [1, 2])
    if (par%node_primary) then
      do fi = 1, ugrid%nFaces

        i = face_index_to_agrid( fi,1)
        j = face_index_to_agrid( fi,2)

        lon = lonlat_grid%lon( i)
        lat = lonlat_grid%lat( j)

        x = projection%x( lon, lat)
        y = projection%y( lon, lat)
        ugrid%face_coordinates( fi,:) = [x,y]

      end do
    end if
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_face_node_coordinates

  subroutine calc_face_node_connectivity( ugrid, lonlat_grid, &
    face_index_to_agrid, bgrid_to_node_index)

    ! In/output variables:
    type(type_ugrid),        intent(inout) :: ugrid
    type(type_lonlat_grid),  intent(in   ) :: lonlat_grid
    integer, dimension(:,:), intent(in   ) :: face_index_to_agrid
    integer, dimension(:,:), intent(in   ) :: bgrid_to_node_index

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_face_node_connectivity'
    integer                     :: fi, i, j, ip1, ni_sw, ni_se, ni_nw, ni_ne

    ! Add routine to path
    call init_routine( routine_name)

    ! Face-node connectivity
    ugrid%face_node_connectivity_fill_value = -999
    ugrid%face_node_connectivity_n_max = 4

    call allocate_dist_shared( ugrid%face_node_connectivity_n, ugrid%wface_node_connectivity_n, &
      [1, ugrid%nFaces])
    call allocate_dist_shared( ugrid%face_node_connectivity, ugrid%wface_node_connectivity, &
      [1, ugrid%nFaces], [1, ugrid%face_node_connectivity_n_max])

    if (par%node_primary) then
      do fi = 1, ugrid%nFaces

        i = face_index_to_agrid( fi,1)
        j = face_index_to_agrid( fi,2)

        if (i < lonlat_grid%nlon) then
          ip1 = i+1
        else
          ip1 = 1
        end if

        ni_sw = bgrid_to_node_index( i  , j  )
        ni_se = bgrid_to_node_index( ip1, j  )
        ni_ne = bgrid_to_node_index( ip1, j+1)
        ni_nw = bgrid_to_node_index( i  , j+1)

        if (j==1) then
          ! Faces at the south pole are triangles
          ugrid%face_node_connectivity_n( fi) = 3
          ugrid%face_node_connectivity( fi,:) = [ni_sw, ni_ne, ni_nw, ugrid%face_node_connectivity_fill_value]
        elseif (j == lonlat_grid%nlat) then
          ! Faces at the north pole are triangles
          ugrid%face_node_connectivity_n( fi) = 3
          ugrid%face_node_connectivity( fi,:) = [ni_sw, ni_se, ni_ne, ugrid%face_node_connectivity_fill_value]
        else
          ! All other faces are squares
          ugrid%face_node_connectivity_n( fi) = 4
          ugrid%face_node_connectivity( fi,:) = [ni_sw, ni_se, ni_ne, ni_nw]
        end if

      end do
    end if
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_face_node_connectivity

  subroutine calc_face_face_connectivity( ugrid, lonlat_grid, &
    is_in_bounding_box, agrid_to_face_index, face_index_to_agrid)

    ! In/output variables:
    type(type_ugrid),        intent(inout) :: ugrid
    type(type_lonlat_grid),  intent(in   ) :: lonlat_grid
    logical, dimension(:,:), intent(in   ) :: is_in_bounding_box
    integer, dimension(:,:), intent(in   ) :: agrid_to_face_index
    integer, dimension(:,:), intent(in   ) :: face_index_to_agrid

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_face_face_connectivity'
    integer                     :: fi, i, j
    integer                     :: im1, ip1, jm1, jp1
    integer                     :: fi_w, fi_e, fi_s, fi_n

    ! Add routine to path
    call init_routine( routine_name)

    ! Face-face connectivity
    ugrid%face_face_connectivity_fill_value = -999
    ugrid%face_face_connectivity_n_max = 4

    call allocate_dist_shared( ugrid%face_face_connectivity_n, ugrid%wface_face_connectivity_n, &
      [1, ugrid%nFaces])
    call allocate_dist_shared( ugrid%face_face_connectivity, ugrid%wface_face_connectivity, &
      [1, ugrid%nFaces], [1, ugrid%face_face_connectivity_n_max])

    if (par%node_primary) then
      do fi = 1, ugrid%nFaces

        ugrid%face_face_connectivity_n( fi) = 0
        ugrid%face_face_connectivity( fi,:) = ugrid%face_face_connectivity_fill_value

        i = face_index_to_agrid( fi,1)
        j = face_index_to_agrid( fi,2)

        ! West neighbouring face
        if (i > 1) then
          im1 = i-1
        else
          im1 = lonlat_grid%nlon
        end if
        if (is_in_bounding_box( im1,j)) then
          fi_w = agrid_to_face_index( im1,j)
          ugrid%face_face_connectivity_n( fi) = ugrid%face_face_connectivity_n( fi) + 1
          ugrid%face_face_connectivity( fi, ugrid%face_face_connectivity_n( fi)) = fi_w
        end if

        ! South neighbouring face
        if (j > 1) then
          jm1 = j-1
          if (is_in_bounding_box( i,jm1)) then
            fi_s = agrid_to_face_index( i,jm1)
            ugrid%face_face_connectivity_n( fi) = ugrid%face_face_connectivity_n( fi) + 1
            ugrid%face_face_connectivity( fi, ugrid%face_face_connectivity_n( fi)) = fi_s
          end if
        end if

        ! East neighbouring face
        if (i < lonlat_grid%nlon) then
          ip1 = i+1
        else
          ip1 = 1
        end if
        if (is_in_bounding_box( ip1,j)) then
          fi_e = agrid_to_face_index( ip1,j)
          ugrid%face_face_connectivity_n( fi) = ugrid%face_face_connectivity_n( fi) + 1
          ugrid%face_face_connectivity( fi, ugrid%face_face_connectivity_n( fi)) = fi_e
        end if

        ! North neighbouring face
        if (j < lonlat_grid%nlat) then
          jp1 = j+1
          if (is_in_bounding_box( i,jp1)) then
            fi_n = agrid_to_face_index( i,jp1)
            ugrid%face_face_connectivity_n( fi) = ugrid%face_face_connectivity_n( fi) + 1
            ugrid%face_face_connectivity( fi, ugrid%face_face_connectivity_n( fi)) = fi_n
          end if
        end if

      end do
    end if
    call sync_node

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_face_face_connectivity

end submodule build_from_lonlat_grid_mod
