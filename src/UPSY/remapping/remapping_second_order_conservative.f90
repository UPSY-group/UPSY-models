submodule( remapping_basic) remapping_second_order_conservative

#include <petsc/finclude/petscsys.h>

contains

  subroutine calc_CSR_remapping_operator_second_order_conservative( self)

    ! In/output variables:
    class(type_map),  intent(inout) :: self

    ! Local variables:
    character(len=*), parameter        :: routine_name = 'calc_CSR_remapping_operator_second_order_conservative'
    type(type_ugrid)                   :: ugrid_src
    type(type_ugrid)                   :: ugrid_dst
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src
    integer, dimension(:), allocatable :: i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst
    type(type_CSR_matrix_dp)           :: M0_CSR, M_ddx_CSR, M_ddy_CSR
    type(type_CSR_matrix_dp)           :: M_xdy_CSR, M_mxydx_CSR, M_xydy_CSR
    type(tMat)                         :: w0, w1x, w1y
    type(tMat)                         :: M
    integer                            :: ierr

    ! Add routine to path
    call init_routine( routine_name)

    call calc_2nd_ord_cons_ugrids_and_map_gradient_matrices( self, ugrid_src, ugrid_dst, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      M0_CSR, M_ddx_CSR, M_ddy_CSR)
    call calc_line_integral_matrices( ugrid_src, ugrid_dst, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      M_xdy_CSR, M_mxydx_CSR, M_xydy_CSR)
    call calc_2nd_ord_cons_w_matrices( ugrid_src, &
      i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      M_xdy_CSR, M_mxydx_CSR, M_xydy_CSR, w0, w1x, w1y)
    call calc_2nd_ord_cons_remapping_matrix( M0_CSR, M_ddx_CSR, M_ddy_CSR, w0, w1x, w1y, M)
    call mat_petsc2CSR( M, self%M)

    select type (mesh_src => self%ct%grid_src)
    class is (type_mesh)

      select type (mesh_dst => self%ct%grid_dst)
      class is (type_mesh)

        if (self%ct%Arakawa_grid_src == Arakawa_grid%a() .and. self%ct%Arakawa_grid_dst == Arakawa_grid%a()) then
          call direct_copying_for_identical_cells( self, mesh_src, mesh_dst)
        end if

      end select
    end select

    ! Clean up after yourself
    PetscCall( MatDestroy( w0, ierr))
    PetscCall( MatDestroy( w1x, ierr))
    PetscCall( MatDestroy( w1y, ierr))
    PetscCall( MatDestroy( M, ierr))

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = 12)

  end subroutine calc_CSR_remapping_operator_second_order_conservative

  subroutine calc_2nd_ord_cons_ugrids_and_map_gradient_matrices( self, ugrid_src, ugrid_dst, &
    i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
    i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
    M0_CSR, M_ddx_CSR, M_ddy_CSR)
    ! Calculate the mapping matrix M0 and the gradient matrices M_ddx, M_ddy

    ! In/output variables:
    class(type_map),                    intent(inout) :: self
    type(type_ugrid)        ,           intent(  out) :: ugrid_src
    type(type_ugrid)        ,           intent(  out) :: ugrid_dst
    integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid_src
    integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid_src
    integer, dimension(:), allocatable, intent(  out) :: i_ugrid_to_i_grid_dst
    integer, dimension(:), allocatable, intent(  out) :: i_grid_to_i_ugrid_dst
    type(type_CSR_matrix_dp),           intent(  out) :: M0_CSR
    type(type_CSR_matrix_dp),           intent(  out) :: M_ddx_CSR
    type(type_CSR_matrix_dp),           intent(  out) :: M_ddy_CSR

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_2nd_ord_cons_ugrids_and_map_gradient_matrices'

    ! Add routine to path
    call init_routine( routine_name)

    ! Destination grid is always the same
    call ugrid_dst%build_from_grid( self%ct%grid_dst, self%ct%Arakawa_grid_dst, &
      i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
      self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)

    select type (g => self%ct%grid_src)
      class default
        call crash('unsupported grid type')
      class is (type_mesh)

        if     (self%ct%Arakawa_grid_src == Arakawa_grid%a()) then
          call ugrid_src%build_from_grid( self%ct%grid_src, Arakawa_grid%b(), &
            i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
            self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)
          call mat_petsc2CSR( g%M_map_a_b, M0_CSR   )
          call mat_petsc2CSR( g%M_ddx_a_b, M_ddx_CSR)
          call mat_petsc2CSR( g%M_ddy_a_b, M_ddy_CSR)
        elseif (self%ct%Arakawa_grid_src == Arakawa_grid%b()) then
          call ugrid_src%build_from_grid( self%ct%grid_src, Arakawa_grid%b(), &
            i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
            self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)
          call M0_CSR%identity( g%nTri, g%nTri_loc, g%pai_Tri, g%pai_Tri)
          call mat_petsc2CSR( g%M_ddx_b_b, M_ddx_CSR)
          call mat_petsc2CSR( g%M_ddy_b_b, M_ddy_CSR)
        elseif (self%ct%Arakawa_grid_src == Arakawa_grid%c()) then
          call crash('remapping from mesh edges not (yet) supported')
        else
          call crash('unsupported Arakawa grid')
        end if

      class is (type_xy_grid)

        call ugrid_src%build_from_grid( self%ct%grid_src, self%ct%Arakawa_grid_src, &
            i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
            self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)
        call M0_CSR%identity( g%n, g%n_loc, g%pai, g%pai)
        call g%calc_matrix_operators( M_ddx_CSR, M_ddy_CSR)

      class is (type_lonlat_grid)

        call ugrid_src%build_from_grid( self%ct%grid_src, self%ct%Arakawa_grid_src, &
            i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
            self%ct%projection%name(), self%ct%xmin, self%ct%xmax, self%ct%ymin, self%ct%ymax)
        call M0_CSR%identity( g%n, g%n_loc, g%pai, g%pai)
        call calc_gradient_matrices_for_lonlat_grid( g, self%ct%projection, M_ddx_CSR, M_ddy_CSR)

    end select

    call checksum( M0_CSR   , 'M0_CSR'   )
    call checksum( M_ddx_CSR, 'M_ddx_CSR')
    call checksum( M_ddy_CSR, 'M_ddy_CSR')

    ! Finalise routine path
    call finalise_routine( routine_name, n_extra_MPI_windows_expected = 12)

  end subroutine calc_2nd_ord_cons_ugrids_and_map_gradient_matrices

  subroutine calc_gradient_matrices_for_lonlat_grid( lonlat_grid, projection, M_ddx_CSR, M_ddy_CSR)
    !< Calculate matrix operators for the partial derivatives d/dx, d/dy (in the projected
    !< x/y-coordinates) of a field on a lon/lat-grid
    !<
    !< The derivatives are first discretised in the longitude and latitude directions,
    !< with finite differences across the neighbouring cells: central in the interior,
    !< one-sided at the edges of the grid (longitude is periodic if the grid covers the
    !< entire globe). These are then converted to d/dx, d/dy with the chain rule, where
    !< the Jacobian of the projection is also approximated with finite differences across
    !< the same cells, using their (projected) centroids, which are also the face
    !< coordinates of the ugrid. For a stencil spanning e1 = c(ip,j) - c(im,j) in the
    !< longitude direction and e2 = c(i,jp) - c(i,jm) in the latitude direction, this means
    !< solving
    !<
    !<   [e1(1) e1(2)] [df/dx]   [f(ip,j) - f(im,j)]
    !<   [e2(1) e2(2)] [df/dy] = [f(i,jp) - f(i,jm)]
    !<
    !< which is exact for fields that are linear in x and y. Since the centroids never lie
    !< exactly on the pole, this also works for the first and last row of the grid. Where
    !< this system is singular (or the projection is not finite, e.g. near its antipode),
    !< the gradients are set to zero, so that second-order conservative remapping falls
    !< back to first-order conservative remapping there.

    ! In/output variables:
    type(type_lonlat_grid),   intent(in   ) :: lonlat_grid
    class(atype_projection),  intent(in   ) :: projection
    type(type_CSR_matrix_dp), intent(  out) :: M_ddx_CSR
    type(type_CSR_matrix_dp), intent(  out) :: M_ddy_CSR

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_gradient_matrices_for_lonlat_grid'
    logical                     :: is_global
    integer                     :: row, i, j, im, ip, jm, jp
    real(dp), dimension(2)      :: c_im, c_ip, c_jm, c_jp, e1, e2
    real(dp)                    :: detE
    integer,  dimension(4)      :: cols

    ! Add routine to path
    call init_routine( routine_name)

    ! Longitude is periodic if the grid covers the entire globe
    is_global = abs( real( lonlat_grid%nlon, dp) * lonlat_grid%dlon - 360._dp) < 1e-6_dp * lonlat_grid%dlon

    call M_ddx_CSR%allocate( lonlat_grid%n, lonlat_grid%n, lonlat_grid%n_loc, lonlat_grid%n_loc, &
      4 * lonlat_grid%n_loc, lonlat_grid%pai, lonlat_grid%pai)
    call M_ddy_CSR%allocate( lonlat_grid%n, lonlat_grid%n, lonlat_grid%n_loc, lonlat_grid%n_loc, &
      4 * lonlat_grid%n_loc, lonlat_grid%pai, lonlat_grid%pai)

    do row = lonlat_grid%n1, lonlat_grid%n2

      i = lonlat_grid%n2ij( row,1)
      j = lonlat_grid%n2ij( row,2)

      ! Grids that are only a single cell wide/high have no gradients
      if (lonlat_grid%nlon < 2 .or. lonlat_grid%nlat < 2) then
        call M_ddx_CSR%add_empty_row( row)
        call M_ddy_CSR%add_empty_row( row)
        cycle
      end if

      ! == Finite-difference stencils in the longitude and latitude directions

      if (is_global) then
        im = i - 1
        ip = i + 1
        if (im < 1               ) im = lonlat_grid%nlon
        if (ip > lonlat_grid%nlon) ip = 1
      else
        im = max( 1               , i - 1)
        ip = min( lonlat_grid%nlon, i + 1)
      end if

      jm = max( 1               , j - 1)
      jp = min( lonlat_grid%nlat, j + 1)

      ! == Projected positions of the stencil cells

      c_im = lonlat_grid%calc_projected_cell_centroid( projection, im, j )
      c_ip = lonlat_grid%calc_projected_cell_centroid( projection, ip, j )
      c_jm = lonlat_grid%calc_projected_cell_centroid( projection, i , jm)
      c_jp = lonlat_grid%calc_projected_cell_centroid( projection, i , jp)

      e1 = c_ip - c_im
      e2 = c_jp - c_jm

      detE = e1( 1) * e2( 2) - e1( 2) * e2( 1)

      ! Singular (or non-finite) system
      if (.not. (abs( detE) > 1e-9_dp * norm2( e1) * norm2( e2) .and. &
                 abs( detE) < huge( detE))) then
        call M_ddx_CSR%add_empty_row( row)
        call M_ddy_CSR%add_empty_row( row)
        cycle
      end if

      ! == Solve for d/dx and d/dy

      cols = [lonlat_grid%ij2n( im,j), lonlat_grid%ij2n( ip,j), lonlat_grid%ij2n( i,jm), lonlat_grid%ij2n( i,jp)]

      call add_lonlat_gradient_row( M_ddx_CSR, row, cols, &
        [-e2( 2), e2( 2),  e1( 2), -e1( 2)] / detE)
      call add_lonlat_gradient_row( M_ddy_CSR, row, cols, &
        [ e2( 1), -e2( 1), -e1( 1), e1( 1)] / detE)

    end do

    call M_ddx_CSR%finalise
    call M_ddy_CSR%finalise

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_gradient_matrices_for_lonlat_grid

  subroutine add_lonlat_gradient_row( A, row, cols, vals)
    !< Add a row to A, merging duplicate columns (which occur in the one-sided
    !< stencils at the edges of the grid) and leaving out zeros, in ascending column order

    ! In/output variables:
    type(type_CSR_matrix_dp), intent(inout) :: A
    integer,                  intent(in   ) :: row
    integer,  dimension(:),   intent(in   ) :: cols
    real(dp), dimension(:),   intent(in   ) :: vals

    ! Local variables:
    integer,  dimension(size( cols)) :: cols_merged
    real(dp), dimension(size( cols)) :: vals_merged
    integer                          :: n, k, kk
    logical                          :: found
    integer                          :: col_tmp
    real(dp)                         :: val_tmp

    ! Merge duplicate columns
    n = 0
    do k = 1, size( cols)
      found = .false.
      do kk = 1, n
        if (cols_merged( kk) == cols( k)) then
          vals_merged( kk) = vals_merged( kk) + vals( k)
          found = .true.
          exit
        end if
      end do
      if (.not. found) then
        n = n + 1
        cols_merged( n) = cols( k)
        vals_merged( n) = vals( k)
      end if
    end do

    ! Sort by column (insertion sort; n <= 4)
    do k = 2, n
      col_tmp = cols_merged( k)
      val_tmp = vals_merged( k)
      kk = k - 1
      do while (kk >= 1)
        if (cols_merged( kk) <= col_tmp) exit
        cols_merged( kk+1) = cols_merged( kk)
        vals_merged( kk+1) = vals_merged( kk)
        kk = kk - 1
      end do
      cols_merged( kk+1) = col_tmp
      vals_merged( kk+1) = val_tmp
    end do

    ! Add non-zero entries to the matrix
    found = .false.
    do k = 1, n
      if (vals_merged( k) /= 0._dp) then
        call A%add_entry( row, cols_merged( k), vals_merged( k))
        found = .true.
      end if
    end do
    if (.not. found) call A%add_empty_row( row)

  end subroutine add_lonlat_gradient_row

  subroutine calc_2nd_ord_cons_w_matrices( ugrid_src, &
    i_ugrid_to_i_grid_src, i_grid_to_i_ugrid_src, &
    i_ugrid_to_i_grid_dst, i_grid_to_i_ugrid_dst, &
    M_xdy_CSR, M_mxydx_CSR, M_xydy_CSR, w0, w1x, w1y)

    ! In/output variables
    type(type_ugrid)        , intent(in   ) :: ugrid_src
    integer, dimension(:),    intent(in   ) :: i_ugrid_to_i_grid_src
    integer, dimension(:),    intent(in   ) :: i_grid_to_i_ugrid_src
    integer, dimension(:),    intent(in   ) :: i_ugrid_to_i_grid_dst
    integer, dimension(:),    intent(in   ) :: i_grid_to_i_ugrid_dst
    type(type_CSR_matrix_dp), intent(in   ) :: M_xdy_CSR
    type(type_CSR_matrix_dp), intent(in   ) :: M_mxydx_CSR
    type(type_CSR_matrix_dp), intent(in   ) :: M_xydy_CSR
    type(tMat),               intent(  out) :: w0, w1x, w1y

    ! Local variables:
    character(len=*), parameter                 :: routine_name = 'calc_2nd_ord_cons_w_matrices'
    type(tMat)                                  :: M_xdy, M_mxydx, M_xydy
    integer                                     :: ierr
    integer                                     :: nnz_per_row_max
    integer                                     :: istart, iend, n, k, face_index
    integer                                     :: ncols
    integer,  dimension(:), allocatable, target :: cols
    real(dp), dimension(:), allocatable, target :: vals, w0_row, w1x_row, w1y_row
    integer,  dimension(:), pointer             :: cols_
    real(dp), dimension(:), pointer             :: vals_, w0_row_, w1x_row_, w1y_row_
    real(dp)                                    :: A_overlap_tot, x_src, y_src

    ! Add routine to path
    call init_routine( routine_name)

    ! Convert matrices from UPSY-CSR to PETSc types
    call mat_CSR2petsc( M_xdy_CSR  , M_xdy  )
    call mat_CSR2petsc( M_mxydx_CSR, M_mxydx)
    call mat_CSR2petsc( M_xydy_CSR , M_xydy )

    ! Calculate w0, w1x, w1y for the mesh-to-grid remapping operator
    PetscCall( MatConvert( M_xdy, MATAIJ, MAT_INITIAL_MATRIX, w0, ierr))
    PetscCall( MatConvert( M_xdy, MATAIJ, MAT_INITIAL_MATRIX, w1x, ierr))
    PetscCall( MatConvert( M_xdy, MATAIJ, MAT_INITIAL_MATRIX, w1y, ierr))

    ! Find maximum number of non-zeros per row
    nnz_per_row_max = M_xdy_CSR%nnz_per_row_max()

    ! allocate memory for a single matrix row
    allocate( cols(    nnz_per_row_max))
    allocate( vals(    nnz_per_row_max))
    allocate( w0_row(  nnz_per_row_max))
    allocate( w1x_row( nnz_per_row_max))
    allocate( w1y_row( nnz_per_row_max))

    cols_    => cols
    vals_    => vals
    w0_row_  => w0_row
    w1x_row_ => w1x_row
    w1y_row_ => w1y_row

    call MatGetOwnershipRange( M_xdy, istart, iend, ierr)

    do n = istart+1, iend ! +1 because PETSc indexes from 0

      ! Calculate area of overlap
      PetscCall( MatGetRow( M_xdy, n-1, ncols, cols_, vals_, ierr))
      A_overlap_tot = sum( vals_( 1:ncols))
      PetscCall( MatRestoreRow( M_xdy, n-1, ncols, cols_, vals_, ierr))

      ! w0
      PetscCall( MatGetRow( M_xdy, n-1, ncols, cols_, vals_, ierr))
      do k = 1, ncols
        w0_row_( k) = vals_( k) / A_overlap_tot
        PetscCall( MatSetValues( w0, 1, [n-1], 1, [cols_( k)], [w0_row_( k)], INSERT_VALUES, ierr))
      end do
      PetscCall( MatRestoreRow( M_xdy, n-1, ncols, cols_, vals_, ierr))

      ! w1x
      PetscCall( MatGetRow( M_mxydx, n-1, ncols, cols_, vals_, ierr))
      do k = 1, ncols
        face_index = cols_( k)+1
        x_src = ugrid_src%face_coordinates( i_grid_to_i_ugrid_src( face_index),1)
        w1x_row_( k) = (vals_( k) / A_overlap_tot) - (x_src * w0_row( k))
        PetscCall( MatSetValues( w1x, 1, [n-1], 1, [cols_( k)], [w1x_row_( k)], INSERT_VALUES, ierr))
      end do
      PetscCall( MatRestoreRow( M_mxydx, n-1, ncols, cols_, vals_, ierr))

      ! w1y
      PetscCall( MatGetRow( M_xydy, n-1, ncols, cols_, vals_, ierr))
      do k = 1, ncols
        face_index = cols_( k)+1
        y_src = ugrid_src%face_coordinates( i_grid_to_i_ugrid_src( face_index),2)
        w1y_row_( k) = (vals_( k) / A_overlap_tot) - (y_src * w0_row( k))
        PetscCall( MatSetValues( w1y, 1, [n-1], 1, [cols_( k)], [w1y_row_( k)], INSERT_VALUES, ierr))
      end do
      PetscCall( MatRestoreRow( M_xydy, n-1, ncols, cols_, vals_, ierr))

    end do

    PetscCall( MatAssemblyBegin( w0 , MAT_FINAL_ASSEMBLY, ierr))
    PetscCall( MatAssemblyEnd(   w0 , MAT_FINAL_ASSEMBLY, ierr))
    PetscCall( MatAssemblyBegin( w1x, MAT_FINAL_ASSEMBLY, ierr))
    PetscCall( MatAssemblyEnd(   w1x, MAT_FINAL_ASSEMBLY, ierr))
    PetscCall( MatAssemblyBegin( w1y, MAT_FINAL_ASSEMBLY, ierr))
    PetscCall( MatAssemblyEnd(   w1y, MAT_FINAL_ASSEMBLY, ierr))

    ! Clean up after yourself
    PetscCall( MatDestroy( M_xdy  , ierr))
    PetscCall( MatDestroy( M_mxydx, ierr))
    PetscCall( MatDestroy( M_xydy , ierr))

    call checksum( w0 , 'w0' )
    call checksum( w1x, 'w1x')
    call checksum( w1y, 'w1y')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_2nd_ord_cons_w_matrices

  subroutine calc_2nd_ord_cons_remapping_matrix( M0_CSR, M_ddx_CSR, M_ddy_CSR, w0, w1x, w1y, M)
    !< Calculate the remapping matrix M

    ! In/output variables
    type(type_CSR_matrix_dp), intent(in   ) :: M0_CSR, M_ddx_CSR, M_ddy_CSR
    type(tMat),               intent(in   ) :: w0, w1x, w1y
    type(tMat),               intent(  out) :: M

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_2nd_ord_cons_remapping_matrix'
    type(tMat)                  :: M0, M_ddx, M_ddy
    integer                     :: ierr
    type(tMat)                  :: M_cons_1st_order
    type(tMat)                  :: M1, M2

    ! Add routine to path
    call init_routine( routine_name)

    ! Convert matrices from UPSY-CSR to PETSc types
    call mat_CSR2petsc( M0_CSR   , M0   )
    call mat_CSR2petsc( M_ddx_CSR, M_ddx)
    call mat_CSR2petsc( M_ddy_CSR, M_ddy)

    ! 1st-order = w0 * M0
    PetscCall( MatMatMult( w0 , M0, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, M_cons_1st_order, ierr))

    ! 2nd-order = 1st-order + w1x * M_ddx + w1y * M_ddy
    PetscCall( MatMatMult( w1x, M_ddx, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, M1, ierr))  ! This can be done more efficiently now that the non-zero structure is known...
    PetscCall( MatMatMult( w1y, M_ddy, MAT_INITIAL_MATRIX, PETSC_DEFAULT_REAL, M2, ierr))

    PetscCall( MatConvert( M_cons_1st_order, MATAIJ, MAT_INITIAL_MATRIX, M, ierr))
    PetscCall( MatAXPY( M, 1._dp, M1, DIFFERENT_NONZERO_PATTERN, ierr))
    PetscCall( MatAXPY( M, 1._dp, M2, DIFFERENT_NONZERO_PATTERN, ierr))

    ! Clean up after yourself
    PetscCall( MatDestroy( M0, ierr))
    PetscCall( MatDestroy( M_ddx, ierr))
    PetscCall( MatDestroy( M_ddy, ierr))
    PetscCall( MatDestroy( M_cons_1st_order, ierr))
    PetscCall( MatDestroy( M1, ierr))
    PetscCall( MatDestroy( M2, ierr))

    call checksum( M, 'M')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_2nd_ord_cons_remapping_matrix

  subroutine direct_copying_for_identical_cells( self, mesh_src, mesh_dst)
    ! In UPSY's mesh generation code, often after a mesh update, many vertices/triangles
    ! of the new mesh are identical to those of the old one. Since the extremum-conserving
    ! vertices-to-triangles-to-vertices scheme is slightly diffusive, better to just
    ! directly copy the old values here.

    ! In/output variables:
    class(type_map), intent(inout) :: self
    type(type_mesh), intent(in   ) :: mesh_src
    type(type_mesh), intent(in   ) :: mesh_dst

    ! Local variables:
    character(len=*), parameter :: routine_name = 'direct_copying_for_identical_cells'
    integer                     :: vi_dst, k1, k2, k, vi_src, vi_src_copy
    logical                     :: do_direct_copy

    ! Add routine to path
    call init_routine( routine_name)

    do vi_dst = self%M%i1, self%M%i2

      do_direct_copy = .false.
      vi_src_copy    = 0

      ! Loop over all src vertices contributing to this dst vertex
      k1 = self%M%ptr( vi_dst)
      k2 = self%M%ptr( vi_dst+1) - 1
      do k = k1, k2
        vi_src = self%M%ind( k)
        if (Voronoi_cells_are_identical( mesh_src, vi_src, mesh_dst, vi_dst)) then
          ! These two vertices have identical Voronoi cells; use direct copying
          do_direct_copy = .true.
          vi_src_copy    = vi_src
          exit
        end if
      end do

      if (do_direct_copy) then
        ! Loop over all src vertices contributing to this dst vertex; set all
        ! contributions to zero except the one we're copying (which is set to 1)
        do k = k1, k2
          vi_src = self%M%ind( k)
          if (vi_src == vi_src_copy) then
            self%M%val( k) = 1._dp
          else
            self%M%val( k) = 0._dp
          end if
        end do
      end if

    end do

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine direct_copying_for_identical_cells

  function Voronoi_cells_are_identical( mesh_a, vi_a, mesh_b, vi_b) result( isso)
    ! Check if the Voronoi cell of vertex vi_a of mesh_a is identical
    ! to that of vertex vi_b of mesh_b

    ! In/output variables:
    type(type_mesh), intent(in) :: mesh_a
    integer,         intent(in) :: vi_a
    type(type_mesh), intent(in) :: mesh_b
    integer,         intent(in) :: vi_b
    logical                     :: isso

    ! Local variables:
    real(dp), dimension( mesh_a%nC_mem,2) :: Vor_a
    integer,  dimension( mesh_a%nC_mem  ) :: Vor_a_vi
    integer,  dimension( mesh_a%nC_mem  ) :: Vor_a_ti
    integer                               :: nVor_a
    real(dp), dimension( mesh_b%nC_mem,2) :: Vor_b
    integer,  dimension( mesh_b%nC_mem  ) :: Vor_b_vi
    integer,  dimension( mesh_b%nC_mem  ) :: Vor_b_ti
    integer                               :: nVor_b
    integer                               :: vori

    if (hypot( mesh_a%V( vi_a,1) - mesh_b%V( vi_b,1), mesh_a%V( vi_a,2) - mesh_b%V( vi_b,2)) > mesh_a%tol_dist) then
      ! These vertices do not coincide, so their Voronoi cells cannot be identical
      isso = .false.
      return
    end if

    call calc_Voronoi_cell( mesh_a, vi_a, 0._dp, Vor_a, Vor_a_vi, Vor_a_ti, nVor_a)
    call calc_Voronoi_cell( mesh_b, vi_b, 0._dp, Vor_b, Vor_b_vi, Vor_b_ti, nVor_b)

    if (nVor_a /= nVor_b) then
      isso = .false.
    else
      isso = .true.
      do vori = 1, nVor_a
        if (hypot( Vor_a( vori,1) - Vor_b( vori,1), Vor_a( vori,2) - Vor_b( vori,2)) > mesh_b%tol_dist) then
          isso = .false.
        end if
      end do
    end if

  end function Voronoi_cells_are_identical

end submodule remapping_second_order_conservative