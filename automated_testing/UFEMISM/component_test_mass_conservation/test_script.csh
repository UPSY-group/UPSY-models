#! /bin/csh -f

set test_dir = automated_testing/UFEMISM/component_test_mass_conservation

mpiexec  -n 2  build/src/UFEMISM/UFEMISM_component_test_program_mass_conservation  automated_testing/test_meshes_and_grids  ${test_dir}/results

python3 automated_testing/reduce_all_netcdfs_in_folder_to_checksum.py ${test_dir}
