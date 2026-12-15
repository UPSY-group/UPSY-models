#! /bin/csh -f

set test_dir = automated_testing/UFEMISM/integrated_test_ISMIP_HOM_hybrid_DIVA_BPA_small

rm -rf ${test_dir}/results*
mpiexec  -n 2  UFEMISM_program  ${test_dir}/config_ISMIP_HOM_A_20_hybrid_DIVA_BPA.cfg

python3 automated_testing/reduce_all_netcdfs_in_folder_to_checksum.py ${test_dir}