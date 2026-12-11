#!/bin/csh

# Define colors
set RED = "\033[0;31m"
set GREEN = "\033[0;32m"
set BLUE = "\033[0;34m"
set RESET = "\033[0m"

set os_name = `uname -s`
if ("$os_name" == "Darwin") then
  set reference_dir = "reference_macos"
else if ("$os_name" == "Linux") then
  set reference_dir = "reference_linux"
else
  printf "${RED}Error: unsupported OS \"${os_name}\".${RESET}\n"
  exit 1
endif

# Force single-threaded BLAS/OpenMP, so that results are reproducible across machines
# with different core counts (threaded BLAS reductions change the floating-point
# summation order). Only applies to test runs, not to regular simulations.
setenv OMP_NUM_THREADS 1
setenv OPENBLAS_NUM_THREADS 1

set all_tests = ( \
  component_test_mesh_creation \
  component_test_mesh_discretisation \
  component_test_mesh_focussing \
  component_test_mesh_remapping_grid_grid \
  component_test_mesh_remapping_mesh_grid \
  component_test_mesh_remapping_mesh_mesh \
  component_test_ugrid \
  component_test_remapping_xy_grid_to_xy_grid \
  component_test_remapping_xy_grid_to_mesh \
  component_test_remapping_mesh_to_xy_grid \
  component_test_remapping_mesh_vertices_to_mesh_vertices \
  component_test_remapping_mesh_vertices_to_mesh_triangles \
  component_test_remapping_mesh_triangles_to_mesh_vertices \
  component_test_remapping_mesh_triangles_to_mesh_triangles \
  component_test_remapping_lonlat_grid_to_mesh \
  component_test_remapping_mesh_to_lonlat_grid \
  component_test_remapping_lonlat_grid_to_xy_grid \
  component_test_remapping_xy_grid_to_lonlat_grid \
  )

foreach test_name ($all_tests)

  printf "${GREEN}Starting UPSY test ${BLUE}${test_name}${GREEN} (updating ${reference_dir})... ${RESET}\n"

  csh automated_testing/UPSY/${test_name}/test_script.csh
  rm -rf automated_testing/UPSY/${test_name}/${reference_dir}
  mv automated_testing/UPSY/${test_name}/results_checksum   automated_testing/UPSY/${test_name}/${reference_dir}
  find automated_testing/UPSY/${test_name}/results -type f -name '*.txt' -exec cp {} automated_testing/UPSY/${test_name}/${reference_dir} \;

  if ($status != 0) then
      printf "${RED}Error: UPSY test ${BLUE}${test_name}${RED} failed with status $status ${RESET}\n"
      exit 1
  else
      printf "${GREEN}UPSY test ${BLUE}${test_name}${GREEN} completed successfully.${RESET}\n"
  endif
end
