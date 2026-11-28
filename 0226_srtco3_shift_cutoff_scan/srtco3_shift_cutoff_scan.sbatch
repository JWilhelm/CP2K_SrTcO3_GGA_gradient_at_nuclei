#!/bin/bash
#SBATCH -N 1
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --mem=0
# 0226_srtco3_shift_cutoff_scan: SrTcO3 G-AFM, energy against rigid shift and CUTOFF (inputs/make_srtco3_shift_cutoff_scan.py).
# Folders *_master: GitHub master e70887f5ca (0000_build_kernelfix/runtime_master); folders *_rule: master + density-hole
# rule (0000_build_holerule/runtime_holerule). Runs of list_$LIST.txt, 8 at a time, 4 MPI x 4 OMP each (as 0224).
module load DefaultModules toolchain/foss/2025b >/dev/null 2>&1
P=/scratch/hpc-prf-metdyn/eprop2d1_Jan/54_Claude/cp2k_magnetic_scf
export OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=256M
for d in $(cat list_$LIST.txt); do [ -e $d/run.out ] && continue
  case $d in *_master) B=$P/0000_build_kernelfix; rt=$B/runtime_master;; *_rule) B=$P/0000_build_holerule; rt=$B/runtime_holerule;; esac
  (cd $d && CP2K_DATA_DIR=$B/source/data LD_LIBRARY_PATH=$rt:$LD_LIBRARY_PATH srun --exact --mem-per-cpu=1875M -n 4 -c 4 --cpu-bind=cores \
     $rt/cp2k.psmp -i run.inp -o run.out < /dev/null; echo "$(date +%T) done $d") &
  while [ $(jobs -rp | wc -l) -ge 8 ]; do wait -n; done
done
wait
