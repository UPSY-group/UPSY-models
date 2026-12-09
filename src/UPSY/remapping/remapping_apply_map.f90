submodule( remapping_basic) remapping_apply_map

contains

  subroutine apply_map_2D( self, d_src, d_dst)
    ! Apply a remapping object as a sparse matrix multiplication

    ! In/output variables:
    class(type_map),        intent(in   ) :: self
    real(dp), dimension(:), intent(in   ) :: d_src
    real(dp), dimension(:), intent(  out) :: d_dst

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_2D'

    ! Add routine to path
    call init_routine( routine_name)

    if     (self%ct%method == remapping_method%reallocate()) then
      ! No need to do anything
    elseif (self%ct%method == remapping_method%nearest_neighbour() .or. &
            self%ct%method == remapping_method%first_order_conservative() .or. &
            self%ct%method == remapping_method%second_order_conservative()) then
      ! These methods are represented by simple matrix-vector multiplications

      call multiply_CSR_matrix_with_vector_1D_wrapper( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    elseif (self%ct%method == remapping_method%minval_over_cell()) then

      call CSR_matrix_vector_min_over_row( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    elseif (self%ct%method == remapping_method%maxval_over_cell()) then

      call CSR_matrix_vector_max_over_row( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    elseif (self%ct%method == remapping_method%cdf_over_cell()) then

      call crash("remapping method 'cdf_over_cell' adds a dimension to the field; " // &
        "use apply_map_2D_to_3D (a 1-D source and a 2-D destination array)")

    else
      call crash("unsupported remapping method '" // self%ct%method%str() // "'")
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_2D

  subroutine apply_map_3D( self, d_src, d_dst)
    ! Apply a remapping object as a sparse matrix multiplication

    ! In/output variables:
    class(type_map),          intent(in   ) :: self
    real(dp), dimension(:,:), intent(in   ) :: d_src
    real(dp), dimension(:,:), intent(  out) :: d_dst

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_3D'

    ! Add routine to path
    call init_routine( routine_name)

    if     (self%ct%method == remapping_method%reallocate()) then
      ! No need to do anything
    elseif (self%ct%method == remapping_method%nearest_neighbour() .or. &
            self%ct%method == remapping_method%first_order_conservative() .or. &
            self%ct%method == remapping_method%second_order_conservative()) then
      ! These methods are represented by simple matrix-vector multiplications

      call multiply_CSR_matrix_with_vector_2D_wrapper( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    elseif (self%ct%method == remapping_method%minval_over_cell()) then

      call CSR_matrix_vector_min_over_row( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    elseif (self%ct%method == remapping_method%maxval_over_cell()) then

      call CSR_matrix_vector_max_over_row( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    elseif (self%ct%method == remapping_method%cdf_over_cell()) then

      call crash("remapping method 'cdf_over_cell' adds a dimension to the field; " // &
        "use apply_map_2D_to_3D (a 1-D source and a 2-D destination array)")

    else
      call crash("unsupported remapping method '" // self%ct%method%str() // "'")
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_3D

  subroutine apply_map_2D_to_3D( self, d_src, d_dst)
    ! Apply a remapping object that turns a 2-D field into a 3-D field
    ! (currently only cdf_over_cell: d_dst(i,1:nbins) is the cumulative density
    ! function of all d_src(j) in destination cell i, with nbins = size( d_dst,2))

    ! In/output variables:
    class(type_map),          intent(in   ) :: self
    real(dp), dimension(:),   intent(in   ) :: d_src
    real(dp), dimension(:,:), intent(  out) :: d_dst

    ! Local variables:
    character(len=*), parameter :: routine_name = 'apply_map_2D_to_3D'

    ! Add routine to path
    call init_routine( routine_name)

    if (self%ct%method == remapping_method%cdf_over_cell()) then

      call CSR_matrix_vector_CDF_over_row( self%M, &
        self%ct%pai_src, d_src, self%ct%pai_dst, d_dst)

    else
      call crash("remapping method '" // self%ct%method%str() // &
        "' does not add a dimension to the field; use apply_map_2D or apply_map_3D")
    end if

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine apply_map_2D_to_3D

end submodule remapping_apply_map