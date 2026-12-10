submodule( remapping_basic) remapping_nearest_neighbour

contains

  subroutine calc_CSR_remapping_operator_nearest_neighbour( self)

    ! In/output variables:
    class(type_map), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'calc_CSR_remapping_operator_nearest_neighbour'
    type(type_ugrid)                   :: ugrid_src
    type(type_ugrid)                   :: ugrid_dst
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst
    integer                            :: face_index_src, i_src, face_index_dst, i_dst
    real(dp), dimension(2)             :: p

    ! Add routine to path
    call init_routine( routine_name)

    ! Create ugrids from source and destination grids
    call ugrid_src%build_from_grid( self%ct%grid_src, self%ct%Arakawa_grid_src, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)
    call ugrid_dst%build_from_grid( self%ct%grid_dst, self%ct%Arakawa_grid_dst, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)

    call allocate_remapping_CSR_matrix( ugrid_src, ugrid_dst, self%M)

    face_index_src = 1
    do i_dst = ugrid_dst%pai%i1, ugrid_dst%pai%i2

      ! The destination ugrid face corresponding to this destination grid cell; for
      ! lon/lat-grids, the ugrid only contains the cells overlapping the bounding box,
      ! so the other rows remain empty
      face_index_dst = i_grid_to_i_ugrid_dst( i_dst)
      if (face_index_dst == 0) then
        call self%M%add_empty_row( i_dst)
        cycle
      end if

      p = ugrid_dst%face_coordinates( face_index_dst,:)

      ! Assign NaN to destination ugrid faces lying outside of the source ugrid bounding box
      if (p(1) < ugrid_src%xmin + ugrid_src%tol_dist .or. &
          p(1) > ugrid_src%xmax - ugrid_src%tol_dist .or. &
          p(2) < ugrid_src%ymin + ugrid_src%tol_dist .or. &
          p(2) > ugrid_src%ymax - ugrid_src%tol_dist) then
        call self%M%add_empty_row( i_dst)
        cycle
      end if

      call ugrid_src%find_containing_face( p, face_index_src)

      ! Translate the source ugrid face index to a source grid cell index
      i_src = i_ugrid_to_i_grid_src( face_index_src)

      call self%M%add_entry( i_dst, i_src, 1._dp)

    end do

    call self%M%finalise()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_CSR_remapping_operator_nearest_neighbour

end submodule remapping_nearest_neighbour