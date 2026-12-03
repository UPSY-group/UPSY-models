submodule(ice_geometry_model_basic) bedrock_cumulative_density_functions
  !< Routines for calculating sub-grid bedrock cumulative density functions

  ! The cumulative density function (CDF) tells you for a (configurable)
  ! number of bins, which fraction of the high-resolution bedrock data
  ! inside a Voronoi cell/triangle lies below the value of that bin.
  !
  ! E.g., suppose we use 5 bins. Suppose that, for a certain vertex, the CDF is:
  !
  !   bedrock_CDF( vi,:) = [-1252.0, -1231.6, -1211.5, -1188.5, -1183.4]
  !
  ! The value in the first bin indicates the lowest bedrock elevation encountered
  ! within this Voronoi cell, i.e. 0% of the bedrock is below -1252.0 m. The value
  ! in the next bin then indicates the next interval, i.e. 25% of the bedrock is
  ! below -1231.6. and so on until the last, which indicates the highest bedrock
  ! elevation encountered within this Voronoi cell, i.e. 100% of the bedrock is
  ! below -1183.4.
  !
  ! This can then be used to calculate grounded fractions from ice thicknesses. Suppose
  ! we have an ice thickness in this Voronoi cell of 1378.2 m. The bedrock elevation
  ! where this amount of ice would start to float is equal to:
  !
  !   Hb_float = -Hi * ice_density / seawater_density = ... = -1220.0 m
  !
  ! By looking at the CDF, we can determine that 39.4% of the bedrock in this Voronoi
  ! cell is below this elevation, yielding a grounded fraction of 60.6%.
  !
  ! The bedrock CDF is found by scanning all the high-resolution grid cells (of the
  ! original ice geometry dataset, e.g. BedMachine) that overlap with the Voronoi cell.
  ! The bedrock elevations of all these grid cells are listed, and then sorted
  ! ascendingly. For the example of 5 bins (so intervals of 25%), we'd walk through the
  ! list of elevations until we've passed 25% of the numbers; the elevation we're at
  ! by then goes into the second bin. We move forward again until we've passed 50% of
  ! the numbers; the elevation we're at by that goes into the third bin. Et cetera until
  ! all the bins are filled. Clever, eh?

contains

  subroutine initialise_bedrock_CDFs( self, mesh, refgeo, region_name)
    !< Initialise the sub-grid bedrock cumulative density functions

    ! In/output variables:
    class(type_ice_geometry_model), intent(inout) :: self
    type(type_mesh),                intent(in   ) :: mesh
    type(type_reference_geometry),  intent(in   ) :: refgeo
    character(len=3),               intent(in   ) :: region_name

    ! Local variables:
    character(len=*), parameter :: routine_name = 'initialise_bedrock_CDFs'

    ! Add routine to path
    call init_routine( routine_name)

    if (.not. C%choice_subgrid_grounded_fraction == 'bedrock_CDF' .and. &
        .not. C%choice_subgrid_grounded_fraction == 'bilin_interp_TAF+bedrock_CDF') then
      ! Finalise routine path
      call finalise_routine( routine_name)
      return
    end if

    if (par%primary) then
      write(*,"(A)") '     Initialising the sub-grid bedrock cumulative density functions...'
    end if

    if (C%do_read_bedrock_cdf_from_file) then
      ! Read them from the corresponding mesh file
      call self%initialise_bedrock_CDFs_from_file( mesh, region_name)
    else
      ! Compute them from scratch
      call self%calc_bedrock_CDFs( mesh, refgeo)
    end if

    call checksum( mesh%pai_V  , self%bedrock_cdf  , 'geom%bedrock_cdf'  )
    call checksum( mesh%pai_Tri, self%bedrock_cdf_b, 'geom%bedrock_cdf_b')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_bedrock_CDFs

  subroutine initialise_bedrock_CDFs_from_file( self, mesh, region_name)
    !< Initialise the sub-grid bedrock cumulative density functions from a NetCDF file

    ! In/output variables:
    class(type_ice_geometry_model), intent(inout) :: self
    type(type_mesh),                intent(in   ) :: mesh
    character(len=3),               intent(in   ) :: region_name

    ! Local variables:
    character(len=*), parameter   :: routine_name = 'initialise_bedrock_CDFs_from_file'
    character(len=:), allocatable :: filename, check

    ! Add routine to path
    call init_routine( routine_name)

    ! Determine the filename to read for this model region
    select case (region_name)
    case default
      call crash('unknown model region "' // region_name // '"!')
    case ('NAM')
      filename  = C%filename_initial_mesh_NAM
      check = C%choice_initial_mesh_NAM
    case ('EAS')
      filename  = C%filename_initial_mesh_EAS
      check = C%choice_initial_mesh_EAS
    case ('GRL')
      filename  = C%filename_initial_mesh_GRL
      check = C%choice_initial_mesh_GRL
    case ('ANT')
      filename  = C%filename_initial_mesh_ANT
      check = C%choice_initial_mesh_ANT
    end select

    ! Write to terminal
    if (par%primary) write(0,*) '      Reading CDF functions from file "' // &
      UPSY%stru%colour_string( trim( filename),'light blue') // '"...'

    if (.not. check == 'read_from_file') then
      call crash('The initial mesh was not read from a file. Reading a bedrock CDF this way makes no sense!')
    end if

    ! Read meshed data
    call read_field_from_mesh_file_CDF(   mesh, filename, 'bedrock_cdf',   self%bedrock_cdf   )
    call read_field_from_mesh_file_CDF_b( mesh, filename, 'bedrock_cdf_b', self%bedrock_cdf_b )

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine initialise_bedrock_CDFs_from_file

  subroutine calc_bedrock_CDFs( self, mesh, refgeo)
    !< Calculate the sub-grid bedrock cumulative density functions
    !<
    !< For each Voronoi cell (a-grid) and triangle (b-grid), the CDF is calculated from the
    !< bedrock elevations of all grid cells of the raw reference geometry grid that overlap
    !< with it, using the cdf_over_cell remapping method.

    ! In/output variables:
    class(type_ice_geometry_model), intent(inout) :: self
    type(type_mesh),                intent(in   ) :: mesh
    type(type_reference_geometry),  intent(in   ) :: refgeo

    ! Local variables:
    character(len=*), parameter :: routine_name = 'calc_bedrock_CDFs'

    ! Add routine to path
    call init_routine( routine_name)

    if (.not. C%choice_subgrid_grounded_fraction == 'bedrock_CDF' .and. &
        .not. C%choice_subgrid_grounded_fraction == 'bilin_interp_TAF+bedrock_CDF') then
      ! Finalise routine path
      call finalise_routine( routine_name)
      return
    end if

    if (par%primary) write(*,"(A)") '       Calculating bedrock CDFs from initial geometry...'

    ! Vertices (a-grid)
    call UPSY%remapping%remap( &
      refgeo%grid_raw, UPSY%Arakawa_grid%a(), refgeo%Hb_grid_raw, &
      mesh,            UPSY%Arakawa_grid%a(), self%bedrock_cdf, &
      UPSY%remapping%method%cdf_over_cell())

    ! Triangles (b-grid)
    call UPSY%remapping%remap( &
      refgeo%grid_raw, UPSY%Arakawa_grid%a(), refgeo%Hb_grid_raw, &
      mesh,            UPSY%Arakawa_grid%b(), self%bedrock_cdf_b, &
      UPSY%remapping%method%cdf_over_cell())

    ! Safety: a cell that does not overlap with any grid cell gets a NaN CDF, which
    ! would silently propagate into the grounded fractions
    if (any( isnan( self%bedrock_cdf( mesh%vi1:mesh%vi2,1)))) &
      call crash('found vertices without overlapping grid cells!')
    if (any( isnan( self%bedrock_cdf_b( mesh%ti1:mesh%ti2,1)))) &
      call crash('found triangles without overlapping grid cells!')

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine calc_bedrock_CDFs

  subroutine read_field_from_mesh_file_CDF( mesh, filename, field_name_options, &
    d_mesh_partial)
    !< Read a cumulative density function field from a NetCDF file on a mesh

    ! NOTE: the mesh should be read before, and memory allocated for d_mesh_partial!

    ! In/output variables:
    type(type_mesh),                    intent(in   ) :: mesh
    character(len=*),                   intent(in   ) :: filename
    character(len=*),                   intent(in   ) :: field_name_options
    real(dp), dimension(:,:),           intent(  out) :: d_mesh_partial

    ! Local variables:
    character(len=1024), parameter        :: routine_name = 'read_field_from_mesh_file_CDF'
    integer                               :: ncid
    integer                               :: id_dim_vi, id_var, id_dim_bins, nbins_loc, nV_loc
    character(len=1024)                   :: var_name
    real(dp), dimension(:,:), allocatable :: d_mesh

    ! Add routine to path
    call init_routine( routine_name)

    ! == Read grid and data from file
    ! ===============================

    ! Open the NetCDF file
    call open_existing_netcdf_file_for_reading( filename, ncid)

    ! Get number of mesh vertices
    call inquire_dim_multopt( filename, ncid, field_name_options_dim_nV, id_dim_vi, dim_length = nV_loc)

    ! Check that number of bins in file match the ones in the config file
    call inquire_dim_multopt( filename, ncid, 'bin', id_dim_bins, dim_length = nbins_loc)
    if (nbins_loc /= C%subgrid_bedrock_cdf_nbins) then
      call crash('number of CDF bins in external file ({int_01}) does not match subgrid_bedrock_cdf_nbins in config file!', int_01 = nbins_loc)
    end if

    ! Look for the specified variable in the file
    call inquire_var_multopt( filename, ncid, field_name_options, id_var, var_name = var_name)
    if (id_var == -1) call crash('couldnt find any of the options "' // trim( field_name_options) // '" in file "' // trim( filename)  // '"!')

    ! allocate memory
    if (par%primary) allocate( d_mesh( nV_loc, C%subgrid_bedrock_cdf_nbins))

    ! Read data from file
    call read_var_primary( filename, ncid, id_var, d_mesh)

    ! Close the NetCDF file
    call close_netcdf_file( ncid)

    ! == Distribute gridded data from the primary to all processes in partial vector form
    ! ==================================================================================

    ! Distribute data
    call distribute_dist_shared_from_primary( mesh%pai_V, C%subgrid_bedrock_cdf_nbins, d_mesh_partial, d_mesh)

    ! Clean up after yourself
    if (par%primary) deallocate( d_mesh)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine read_field_from_mesh_file_CDF

  subroutine read_field_from_mesh_file_CDF_b( mesh, filename, field_name_options, &
    d_mesh_partial)
    !< Read a cumulative density function field from a NetCDF file on a mesh b-grid

    ! NOTE: the mesh should be read before, and memory allocated for d_mesh_partial!

    ! In/output variables:
    type(type_mesh),                    intent(in   ) :: mesh
    character(len=*),                   intent(in   ) :: filename
    character(len=*),                   intent(in   ) :: field_name_options
    real(dp), dimension(:,:),           intent(  out) :: d_mesh_partial

    ! Local variables:
    character(len=1024), parameter          :: routine_name = 'read_field_from_mesh_file_CDF_b'
    integer                                 :: ncid
    integer                                 :: id_dim_ti, id_var, id_dim_bins, nbins_loc, nTri_loc
    character(len=1024)                     :: var_name
    real(dp), dimension(:,:  ), allocatable :: d_mesh

    ! Add routine to path
    call init_routine( routine_name)

    ! == Read grid and data from file
    ! ===============================

    ! Open the NetCDF file
    call open_existing_netcdf_file_for_reading( filename, ncid)

    ! Get number of mesh triangles
    call inquire_dim_multopt( filename, ncid, field_name_options_dim_nTri, id_dim_ti, dim_length = nTri_loc)

    ! Check that number of bins in file match the ones in the config file
    call inquire_dim_multopt( filename, ncid, 'bin', id_dim_bins, dim_length = nbins_loc)
    if (nbins_loc /= C%subgrid_bedrock_cdf_nbins) then
      call crash('number of CDF bins in external file ({int_01}) does not match subgrid_bedrock_cdf_nbins in config file!', int_01 = nbins_loc)
    end if

    ! Look for the specified variable in the file
    call inquire_var_multopt( filename, ncid, field_name_options, id_var, var_name = var_name)
    if (id_var == -1) call crash('couldnt find any of the options "' // trim( field_name_options) // '" in file "' // trim( filename)  // '"!')

    ! allocate memory
    if (par%primary) allocate( d_mesh( nTri_loc, C%subgrid_bedrock_cdf_nbins))

    ! Read data from file
    call read_var_primary( filename, ncid, id_var, d_mesh)

    ! Close the NetCDF file
    call close_netcdf_file( ncid)

    ! == Distribute gridded data from the primary to all processes in partial vector form
    ! ==================================================================================

    ! Distribute data
    call distribute_dist_shared_from_primary( mesh%pai_Tri, C%subgrid_bedrock_cdf_nbins, d_mesh_partial, d_mesh)

    ! Clean up after yourself
    if (par%primary) deallocate( d_mesh)

    ! Finalise routine path
    call finalise_routine( routine_name)

  end subroutine read_field_from_mesh_file_CDF_b

end submodule bedrock_cumulative_density_functions
