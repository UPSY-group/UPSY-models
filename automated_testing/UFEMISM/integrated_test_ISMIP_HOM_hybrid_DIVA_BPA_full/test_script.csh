#! /bin/csh -f

set test_dir = automated_testing/UFEMISM/integrated_test_ISMIP_HOM_hybrid_DIVA_BPA_full

rm -rf ${test_dir}/results*

mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_80_DIVA.cfg
mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_80_BPA.cfg
mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_80_hybrid_DIVA_BPA.cfg
mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_20_DIVA.cfg
mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_20_BPA.cfg
mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_20_hybrid_DIVA_BPA.cfg
