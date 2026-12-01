submodule( remapping_basic) remapping_minmax_over_cell

contains

  subroutine calc_CSR_remapping_operator_minmax_over_cell( self)
    ! Return a CSR matrix that only lists the source grid cells intersecting
    ! with each destination grid cell; set the actual weights to NaN
    ! (they are not, and should not be, used)

    ! In/output variables:
    class(type_map), intent(inout) :: self

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_CSR_remapping_operator_minmax_over_cell'
    integer                     :: i, k1, k2, k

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

  end subroutine calc_CSR_remapping_operator_minmax_over_cell

end submodule remapping_minmax_over_cell