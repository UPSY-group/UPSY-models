MODULE mesh_parallel_creation

  ! Routines used to create a mesh using parallel processes.

! ===== Preamble =====
! ====================

  use mpi_f08, only: MPI_COMM_WORLD, MPI_BCAST, MPI_INTEGER, MPI_SEND, MPI_RECV, MPI_STATUS, &
    MPI_DOUBLE_PRECISION, MPI_CHAR, MPI_ANY_TAG
  USE precisions                                             , ONLY: dp
  USE mpi_basic                                              , ONLY: par, sync
  USE call_stack_and_comp_time_tracking                  , ONLY: warning, crash, happy, init_routine, finalise_routine, colour_string
  USE parameters
  USE reallocate_mod                                         , ONLY: reallocate
  use plane_geometry, only: cross2
  use mesh_basic                                             , ONLY: type_mesh
  USE mesh_memory                                            , ONLY: allocate_mesh_primary, extend_mesh_primary, crop_mesh_primary
  USE mesh_utilities                                         , ONLY: list_border_vertices_west, list_border_vertices_east, list_border_vertices_south, &
                                                                     list_border_vertices_north, find_containing_triangle
  use split_border_edges, only: split_border_edge
  use flip_triangles, only: add_triangle_pairs_around_vertex_to_Delaunay_check_stack, flip_triangles_until_Delaunay
  use move_vertices, only: move_vertex
  use switch_vertices_triangles, only: switch_vertices

  IMPLICIT NONE

CONTAINS

! ===== Subroutines =====
! =======================

  SUBROUTINE broadcast_mesh( mesh)
    ! Broadcast the merged mesh from the primary to all other processes

    IMPLICIT NONE

    ! Input variables
    TYPE(type_mesh),            INTENT(INOUT)     :: mesh

    ! Local variables:
    CHARACTER(LEN=256), PARAMETER                 :: routine_name = 'broadcast_mesh'
    INTEGER                                       :: nV_mem, nTri_mem, ierr

    ! Add routine to path
    CALL init_routine( routine_name)

    ! Crop primary mesh just to be sure
    IF (par%primary) CALL crop_mesh_primary( mesh)

    ! Broadcast mesh size

    IF (par%primary) THEN
      nV_mem    = mesh%nV_mem
      nTri_mem  = mesh%nTri_mem
    END IF

    CALL MPI_BCAST( nV_mem          , 1                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( nTri_mem        , 1                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%name       , len( mesh%name)  , MPI_CHAR            , 0, MPI_COMM_WORLD, ierr)

    ! Allocate memory on non-primary processes
    IF (.NOT. par%primary) THEN
      CALL allocate_mesh_primary( mesh, mesh%name, nV_mem, nTri_mem)
    END IF

    ! Broadcast mesh data

    ! Metadata
    CALL MPI_BCAST( mesh%nV         , 1                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%nTri       , 1                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%name       , 256              , MPI_CHAR            , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%xmin       , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%xmax       , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%ymin       , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%ymax       , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%tol_dist   , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%lambda_M   , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%phi_M      , 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%beta_stereo, 1                , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

    ! Vertex data
    CALL MPI_BCAST( mesh%V(:,:)          , nV_mem   * 2          , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%nC(:  )         , nV_mem                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%C(:,:)          , nV_mem   * mesh%nC_mem, MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%niTri(:  )      , nV_mem                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%iTri(:,:)       , nV_mem   * mesh%nC_mem, MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%VBI(:  )        , nV_mem                , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)

    ! Triangle data
    CALL MPI_BCAST( mesh%Tri(:,:)        , nTri_mem * 3     , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%TriC(:,:)       , nTri_mem * 3     , MPI_INTEGER         , 0, MPI_COMM_WORLD, ierr)
    CALL MPI_BCAST( mesh%Tricc(:,:)      , nTri_mem * 2     , MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, ierr)

    ! Finalise routine path
    CALL finalise_routine( routine_name)

  END SUBROUTINE broadcast_mesh

END MODULE mesh_parallel_creation
