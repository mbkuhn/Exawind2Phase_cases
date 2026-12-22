#!/bin/bash
#SBATCH --account=hfm
#SBATCH --nodes=1
#SBATCH --partition=short
#SBATCH --time=00:20:00
#SBATCH --job-name=LC23ref_smoke
#SBATCH --output=%x.%j.out
# Standalone Kynema-SGF (no overset body): checks that the extra level-3 box builds and
# properly nests, and reports the grid summary, before the coupled run is released.
export KYNEMA_MANAGER=/scratch/mkuhn/kynema-manager
source ${KYNEMA_MANAGER}/start.sh && spack-start
spack env activate -d ${KYNEMA_MANAGER}/environments/env_kynema-driver
spack load kynema-sgf
export FI_MR_CACHE_MONITOR=memhooks
export FI_CXI_RX_MATCH_MODE=software
mkdir -p /scratch/mkuhn/smoketest_LC2.3_sgf_refined && cd /scratch/mkuhn/smoketest_LC2.3_sgf_refined
cp ${SLURM_SUBMIT_DIR}/LC2-oc5-amr.inp .
srun -n 72 kynema_sgf LC2-oc5-amr.inp time.max_step=2 time.plot_interval=-1 time.checkpoint_interval=-1 incflo.verbose=1 > smoke.log 2>&1
st=$?; echo "srun exit status: $st"
grep -A10 "Grid summary" smoke.log | head -12
exit $st
