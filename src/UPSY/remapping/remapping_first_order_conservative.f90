submodule( remapping_basic) remapping_first_order_conservative

contains

  subroutine calc_CSR_remapping_operator_first_order_conservative( self)

    ! In/output variables:
    class(type_map), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'calc_CSR_remapping_operator_first_order_conservative'
    type(type_ugrid)                   :: ugrid_src
    type(type_ugrid)                   :: ugrid_dst
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst
    type(type_CSR_matrix_dp)           :: M_xdy
    type(type_CSR_matrix_dp)           :: M_mxydx
    type(type_CSR_matrix_dp)           :: M_xydy
    integer                            :: face_index_dst, k1, k2, k
    real(dp)                           :: A_overlap_tot

    ! Add routine to path
    call init_routine( routine_name)

    ! Create ugrids from source and destination grids
    call ugrid_src%build_from_grid( self%ct%grid_src, self%ct%Arakawa_grid_src, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)
    call ugrid_dst%build_from_grid( self%ct%grid_dst, self%ct%Arakawa_grid_dst, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)

    call calc_line_integral_matrices( ugrid_src, ugrid_dst, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      M_xdy, M_mxydx, M_xydy)

    self%M = M_xdy

    do face_index_dst = ugrid_dst%pai%i1, ugrid_dst%pai%i2

      ! Calculate total area of overlap for this dst face
      A_overlap_tot = 0._dp
      k1 = M_xdy%ptr( face_index_dst)
      k2 = M_xdy%ptr( face_index_dst+1) - 1
      do k = k1, k2
        A_overlap_tot = A_overlap_tot + M_xdy%val( k)
      end do

      ! Scale LI_xdy to find remapping weights
      do k = k1, k2
        self%M%val( k) = self%M%val( k) / A_overlap_tot
      end do

    end do

    ! Clean up after yourself
    call ugrid_src%deallocate()
    call ugrid_dst%deallocate()

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_CSR_remapping_operator_first_order_conservative

end submodule remapping_first_order_conservative