submodule( remapping_basic) remapping_overlap_pattern

contains

  subroutine calc_CSR_remapping_operator_overlap_pattern( self)
    ! Return a CSR matrix that only lists the source grid cells intersecting
    ! with each destination grid cell; set the actual weights to NaN
    ! (they are not, and should not be, used).
    !
    ! Used by the methods that operate on the set of source values in each
    ! destination cell, rather than on a weighted sum of them:
    ! minval_over_cell, maxval_over_cell, and cdf_over_cell

    ! In/output variables:
    class(type_map), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_CSR_remapping_operator_overlap_pattern'
    integer                     :: i

    ! Add routine to path
    call init_routine( routine_name)

    ! The first-order conservative operator lists those and only
    ! those source grid cells that intersect each destination grid cell
    call self%calc_CSR_remapping_operator_first_order_conservative()

    ! Set the actual weights to NaN
    do i = self%M%i1, self%M%i2
      call self%M%set_row_to_value( i, NaN)
    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_CSR_remapping_operator_overlap_pattern

end submodule remapping_overlap_pattern