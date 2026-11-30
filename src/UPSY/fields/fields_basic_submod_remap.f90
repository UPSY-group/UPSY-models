submodule (fields_basic) fields_basic_submod_remap

contains

    subroutine remap_dp_2D( self, mesh_new, d_nih)

      ! In/output variables:
      class(atype_field),                          intent(inout) :: self
      type(type_mesh),                             intent(in   ) :: mesh_new
      real(dp), dimension(:), contiguous, pointer, intent(inout) :: d_nih

      ! Local variables:
      character(len=1024), parameter :: routine_name = 'atype_field_remap_dp_2D'

      ! Add routine to call stack
      call init_routine( routine_name)

      if (self%remap_method() == remapping_method%reallocate()) then
        call self%reallocate( mesh_new, d_nih)
        call finalise_routine( routine_name)
        return
      end if

      ! Downcast field and grid
      select type (f => self)
      class default
        call crash('invalid field type')
      class is (type_field_dp_2D)

        select type (g => self%grid())
        class default
          call crash('invalid field%grid type')
        class is (type_mesh)

          if (f%Arakawa_grid() == Arakawa_grid%a()) then
            call remap_dp_2D_a( f, g, mesh_new, d_nih)
          elseif (f%Arakawa_grid() == Arakawa_grid%b()) then
            call remap_dp_2D_b( f, g, mesh_new, d_nih)
          else
            call crash('invalid Arakawa grid')
          end if

        end select

      end select

      call self%checksum()

      ! Remove routine from call stack
      call finalise_routine( routine_name)

    end subroutine remap_dp_2D

    subroutine remap_dp_2D_a( field, mesh_old, mesh_new, d_nih)

      ! In/output variables:
      type(type_field_dp_2D),                      intent(inout) :: field
      type(type_mesh),                             intent(in   ) :: mesh_old
      type(type_mesh),                             intent(in   ) :: mesh_new
      real(dp), dimension(:), contiguous, pointer, intent(inout) :: d_nih

      ! Local variables:
      character(len=*), parameter :: routine_name = 'remap_dp_2D_a'

      ! Add routine to call stack
      call init_routine( routine_name)

      call remap_and_reallocate( mesh_old, field%Arakawa_grid(), mesh_new, field%Arakawa_grid(), &
        field%remap_method(), d_nih, field%w)

      ! Update field pointer
      field%d_nih( mesh_new%pai_V%i1_nih: mesh_new%pai_V%i2_nih) => d_nih

      ! Update field grid and parallel array info
      call field%set_grid( mesh_new)
      call field%set_pai ( mesh_new%pai_V)

      ! Remove routine from call stack
      call finalise_routine( routine_name)

    end subroutine remap_dp_2D_a

    subroutine remap_dp_2D_b( field, mesh_old, mesh_new, d_nih)

      ! In/output variables:
      type(type_field_dp_2D),                      intent(inout) :: field
      type(type_mesh),                             intent(in   ) :: mesh_old
      type(type_mesh),                             intent(in   ) :: mesh_new
      real(dp), dimension(:), contiguous, pointer, intent(inout) :: d_nih

      ! Local variables:
      character(len=*), parameter :: routine_name = 'remap_dp_2D_b'

      ! Add routine to call stack
      call init_routine( routine_name)

      call remap_and_reallocate( mesh_old, field%Arakawa_grid(), mesh_new, field%Arakawa_grid(), &
        field%remap_method(), d_nih, field%w)

      ! Update field pointer
      field%d_nih( mesh_new%pai_Tri%i1_nih: mesh_new%pai_Tri%i2_nih) => d_nih

      ! Update field grid and parallel array info
      call field%set_grid( mesh_new)
      call field%set_pai ( mesh_new%pai_Tri)

      ! Remove routine from call stack
      call finalise_routine( routine_name)

    end subroutine remap_dp_2D_b

    subroutine remap_dp_3D( self, mesh_new, d_nih)

      ! In/output variables:
      class(atype_field),                            intent(inout) :: self
      type(type_mesh),                               intent(in   ) :: mesh_new
      real(dp), dimension(:,:), contiguous, pointer, intent(inout) :: d_nih

      ! Local variables:
      character(len=1024), parameter :: routine_name = 'atype_field_remap_dp_3D'

      ! Add routine to call stack
      call init_routine( routine_name)

      if (self%remap_method() == remapping_method%reallocate()) then
        call self%reallocate( mesh_new, d_nih)
        call finalise_routine( routine_name)
        return
      end if

      ! Downcast field and grid
      select type (f => self)
      class default
        call crash('invalid field type')
      class is (type_field_dp_3D)

        select type (g => self%grid())
        class default
          call crash('invalid field%grid type')
        class is (type_mesh)

          if (f%Arakawa_grid() == Arakawa_grid%a()) then
            call remap_dp_3D_a( f, g, mesh_new, d_nih)
          elseif (f%Arakawa_grid() == Arakawa_grid%b()) then
            call remap_dp_3D_b( f, g, mesh_new, d_nih)
          else
            call crash('invalid Arakawa grid')
          end if

        end select

      end select

      call self%checksum()

      ! Remove routine from call stack
      call finalise_routine( routine_name)

    end subroutine remap_dp_3D

    subroutine remap_dp_3D_a( field, mesh_old, mesh_new, d_nih)

      ! In/output variables:
      type(type_field_dp_3D),                        intent(inout) :: field
      type(type_mesh),                               intent(in   ) :: mesh_old
      type(type_mesh),                               intent(in   ) :: mesh_new
      real(dp), dimension(:,:), contiguous, pointer, intent(inout) :: d_nih

      ! Local variables:
      character(len=*), parameter :: routine_name = 'remap_dp_3D_a'
      integer                     :: nz

      ! Add routine to call stack
      call init_routine( routine_name)

      nz = size( d_nih,2)

      call remap_and_reallocate( mesh_old, field%Arakawa_grid(), mesh_new, field%Arakawa_grid(), &
        field%remap_method(), d_nih, field%w)

      ! Update field pointer
      field%d_nih( mesh_new%pai_V%i1_nih: mesh_new%pai_V%i2_nih, 1:nz) => d_nih

      ! Update field grid and parallel array info
      call field%set_grid( mesh_new)
      call field%set_pai ( mesh_new%pai_V)

      ! Remove routine from call stack
      call finalise_routine( routine_name)

    end subroutine remap_dp_3D_a

    subroutine remap_dp_3D_b( field, mesh_old, mesh_new, d_nih)

      ! In/output variables:
      type(type_field_dp_3D),                        intent(inout) :: field
      type(type_mesh),                               intent(in   ) :: mesh_old
      type(type_mesh),                               intent(in   ) :: mesh_new
      real(dp), dimension(:,:), contiguous, pointer, intent(inout) :: d_nih

      ! Local variables:
      character(len=*), parameter :: routine_name = 'remap_dp_3D_b'
      integer                     :: nz

      ! Add routine to call stack
      call init_routine( routine_name)

      nz = size( d_nih,2)

      call remap_and_reallocate( mesh_old, field%Arakawa_grid(), mesh_new, field%Arakawa_grid(), &
        field%remap_method(), d_nih, field%w)

      ! Update field pointer
      field%d_nih( mesh_new%pai_Tri%i1_nih: mesh_new%pai_Tri%i2_nih, 1:nz) => d_nih

      ! Update field grid and parallel array info
      call field%set_grid( mesh_new)
      call field%set_pai ( mesh_new%pai_Tri)

      ! Remove routine from call stack
      call finalise_routine( routine_name)

    end subroutine remap_dp_3D_b

end submodule fields_basic_submod_remap