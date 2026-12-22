#!/bin/bash
#SBATCH --account=hfm
#SBATCH --nodes=4
#SBATCH --partition=short
#SBATCH --time=01:00:00
#SBATCH --job-name=LC23fine_smoke
#SBATCH --output=%x.%j.out
# Coupled smoke test of the fine-mesh setup: a few time steps on 4 nodes. Checks that the fine mesh
# (HEX/WEDGE/PYRAMID/TETRA blocks) loads and connects, SGF builds the LC2.3 grid, and forces start like LC2.3.
export KYNEMA_MANAGER=/scratch/mkuhn/kynema-manager
source ${KYNEMA_MANAGER}/start.sh && spack-start
spack env activate -d ${KYNEMA_MANAGER}/environments/env_kynema-driver
spack load kynema-driver
export FI_MR_CACHE_MONITOR=memhooks
export FI_CXI_RX_MATCH_MODE=software
export MPICH_SMP_SINGLE_COPY_MODE=NONE
export MPICH_OFI_NIC_POLICY=NUMA
D=/scratch/mkuhn/smoketest_LC2.3_ugf_fine
rm -rf $D && mkdir -p $D && cd $D
cp ${SLURM_SUBMIT_DIR}/LC2-oc5* .
sed -i 's#^\(\s*max_time:\).*#\1 0.05#' LC2-oc5.yaml
sed -i 's#\.\./HOS_NWT_oc5_pointwise_mesh#/scratch/mkuhn/HOS_NWT_oc5_pointwise_mesh#' LC2-oc5-nalu.yaml
sed -i 's#^time.plot_interval.*#time.plot_interval = -1#; s#^time.checkpoint_interval.*#time.checkpoint_interval = -1#' LC2-oc5-amr.inp
srun -N 4 -n 288 --ntasks-per-node=72 --distribution=block:block --cpu_bind=rank_ldom --kill-on-bad-exit=1 \
  $(which kynema_driver) --sgf 72 --ugf 216 LC2-oc5.yaml > smoke.log 2>&1
st=$?; echo "srun exit status: $st"
grep -i -E "orphan|error|nan" LC2-oc5-nalu.log | grep -v tioga | head -30
grep -E "Level [0-9]|Total cells|dt" LC2-oc5-amr.log | head -20
grep -i -E "timeStepCount|Courant" LC2-oc5-nalu.log | tail -10
cat floater_forces.dat
exit $st
