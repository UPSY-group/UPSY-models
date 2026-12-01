submodule( remapping_basic) remapping_nearest_neighbour

contains

  subroutine calc_CSR_remapping_operator_nearest_neighbour( self)

    ! In/output variables:
    class(type_map), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_CSR_remapping_operator_nearest_neighbour'
    type(type_ugrid)            :: ugrid_src
    type(type_ugrid)            :: ugrid_dst
    integer                     :: face_index_src, face_index_dst
    real(dp), dimension(2)      :: p

    ! Add routine to path
    call init_routine( routine_name)

    ! Create ugrids from source and destination grids
    call ugrid_src%build_from_grid( self%ct%grid_src, self%ct%Arakawa_grid_src)
    call ugrid_dst%build_from_grid( self%ct%grid_dst, self%ct%Arakawa_grid_dst)

    call allocate_remapping_CSR_matrix( ugrid_src, ugrid_dst, self%M)

    face_index_src = 1
    do face_index_dst = ugrid_dst%pai%i1, ugrid_dst%pai%i2

      p = ugrid_dst%face_coordinates( face_index_dst,:)

      ! Assign NaN to destination ugrid faces lying outside of the source ugrid bounding box
      if (p(1) < ugrid_src%xmin + ugrid_src%tol_dist .or. &
          p(1) > ugrid_src%xmax - ugrid_src%tol_dist .or. &
          p(2) < ugrid_src%ymin + ugrid_src%tol_dist .or. &
          p(2) > ugrid_src%ymax - ugrid_src%tol_dist) then
        call self%M%add_empty_row( face_index_dst)
        cycle
      end if

      call ugrid_src%find_containing_face( p, face_index_src)
      call self%M%add_entry( face_index_dst, face_index_src, 1._dp)

    end do

    call self%M%finalise()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_CSR_remapping_operator_nearest_neighbour

end submodule remapping_nearest_neighbour