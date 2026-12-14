module ut_mesh_line_tracing

  use ut_basic, only: unit_test
  use precisions, only: dp
  use call_stack_and_comp_time_tracking, only: init_routine, finalise_routine
  use mesh_basic, only: type_mesh
  use trace_line_through_Voronoi_cells_mod, only: trace_line_through_Voronoi_cells
  use mesh_utilities, only: find_containing_vertex
  use parameters, only: pi
  use mesh_memory, only: allocate_mesh_primary
  use mesh_dummy_meshes, only: initialise_dummy_mesh_5
  use mesh_refinement_basic, only: refine_mesh_uniform
  use mesh_secondary, only: calc_all_secondary_mesh_data
  use ut_mesh_line_tracing_ei, only: test_line_tracing_ei
  use ut_mesh_line_tracing_vi, only: test_line_tracing_vi
  use ut_mesh_line_tracing_ti, only: test_line_tracing_ti
  use ut_mesh_line_tracing_start, only: test_line_tracing_start

  implicit none

  private

  public :: test_line_tracing

contains

  subroutine test_line_tracing( test_name_parent)

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'test_line_tracing'
    character(len=*), parameter   :: test_name_local = 'line_tracing'
    character(len=:), allocatable :: test_name
    real(dp)                      :: xmin, xmax, ymin, ymax, alpha_min, res_max
    character(len=:), allocatable :: name
    type(type_mesh)               :: mesh

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    ! Create a simple test mesh
    name = 'test_mesh'
    xmin = 0._dp
    xmax = pi
    ymin = 0._dp
    ymax = pi
    alpha_min = 25._dp * pi / 180._dp
    res_max = pi / 20._dp

    call allocate_mesh_primary( mesh, name, 100, 200, 'none')
    call initialise_dummy_mesh_5( mesh, xmin, xmax, ymin, ymax)
    call refine_mesh_uniform( mesh, res_max, alpha_min)
    call calc_all_secondary_mesh_data( mesh)

    ! Run unit tests on this mesh
    call test_line_tracing_start  ( test_name, mesh)
    call test_line_tracing_vi     ( test_name, mesh)
    call test_line_tracing_ti     ( test_name, mesh)
    call test_line_tracing_ei     ( test_name, mesh)
    call test_line_tracing_lines_x( test_name, mesh)
    call test_line_tracing_lines_y( test_name, mesh)

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_line_tracing

  subroutine test_line_tracing_lines_x( test_name_parent, mesh)

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent
    type(type_mesh), intent(in ) :: mesh

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'test_line_tracing_lines_x'
    character(len=*), parameter   :: test_name_local = 'lines_x'
    character(len=:), allocatable :: test_name
    integer                       :: n_sub,iip,iiq
    real(dp)                      :: xp,yp,xq,yq
    real(dp), dimension(2)        :: p,q
    integer                       :: vi_hint
    integer,  dimension(mesh%nV)  :: vi_crossed
    integer                       :: nvi_crossed
    integer                       :: n_sub2,ii
    real(dp)                      :: w
    real(dp), dimension(2)        :: pp
    integer                       :: vi_left
    logical                       :: verified_lines_x

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    verified_lines_x = .true.

    vi_hint = 1
    n_sub = 50
    do iip = 2, n_sub-1

      xp = mesh%xmin
      yp = mesh%ymin + (mesh%ymax - mesh%ymin) * real( iip-1,dp) / real( n_sub-1,dp)
      p = [xp,yp]

      do iiq = 2, n_sub-1

        xq = mesh%xmax
        yq = mesh%ymin + (mesh%ymax - mesh%ymin) * real( iiq-1,dp) / real( n_sub-1,dp)
        q = [xq,yq]

        nvi_crossed = 0
        call trace_line_through_Voronoi_cells( mesh, p, q, vi_hint, vi_crossed, nvi_crossed)

        ! Do a rough brute-force apperoximation
        vi_left = vi_hint
        n_sub2 = 1000
        do ii = 1, n_sub2
          w = real( ii-1,dp) / real( n_sub2-1,dp)
          pp = w * p + (1._dp - w) * q
          pp(2) = pp(2) + 2._dp * mesh%tol_dist
          call find_containing_vertex( mesh, pp, vi_left)
          verified_lines_x = verified_lines_x .and. any( vi_crossed( 1:nvi_crossed) == vi_left)
        end do

      end do

    end do

    call unit_test( verified_lines_x, trim(test_name))

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_line_tracing_lines_x

  subroutine test_line_tracing_lines_y( test_name_parent, mesh)

    ! In/output variables:
    character(len=*), intent(in) :: test_name_parent
    type(type_mesh), intent(in ) :: mesh

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'test_line_tracing_lines_y'
    character(len=*), parameter   :: test_name_local = 'lines_y'
    character(len=:), allocatable :: test_name
    integer                       :: n_sub,iip,iiq
    real(dp)                      :: xp,yp,xq,yq
    real(dp), dimension(2)        :: p,q
    integer                       :: vi_hint
    integer,  dimension(mesh%nV)  :: vi_crossed
    integer                       :: nvi_crossed
    integer                       :: n_sub2,ii
    real(dp)                      :: w
    real(dp), dimension(2)        :: pp
    integer                       :: vi_left
    logical                       :: verified_lines_y

    ! Add routine to call stack
    call init_routine( routine_name)

    ! Add test name to list
    test_name = trim( test_name_parent) // '/' // trim( test_name_local)

    verified_lines_y = .true.

    vi_hint = 1
    n_sub = 50
    do iip = 2, n_sub-1

      xp = mesh%xmin + (mesh%xmax - mesh%xmin) * real( iip-1,dp) / real( n_sub-1,dp)
      yp = mesh%ymin
      p = [xp,yp]

      do iiq = 2, n_sub-1

        xq = mesh%xmin + (mesh%xmax - mesh%xmin) * real( iiq-1,dp) / real( n_sub-1,dp)
        yq = mesh%ymax
        q = [xq,yq]

        nvi_crossed = 0
        call trace_line_through_Voronoi_cells( mesh, p, q, vi_hint, vi_crossed, nvi_crossed)

        ! Do a rough brute-force apperoximation
        vi_left = vi_hint
        n_sub2 = 1000
        do ii = 1, n_sub2
          w = real( ii-1,dp) / real( n_sub2-1,dp)
          pp = w * p + (1._dp - w) * q
          pp(1) = pp(1) - 2._dp * mesh%tol_dist
          call find_containing_vertex( mesh, pp, vi_left)
          verified_lines_y = verified_lines_y .and. any( vi_crossed == vi_left)
        end do

      end do

    end do

    call unit_test( verified_lines_y, trim(test_name))

    ! Remove routine from call stack
    call finalise_routine( routine_name)

  end subroutine test_line_tracing_lines_y

end module ut_mesh_line_tracing