#!/bin/bash
#SBATCH --account=hfm
#SBATCH --nodes=4
#SBATCH --partition=short
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.out
# usage: sbatch -J name smoke_variant.sh <variant>   A: fine UGF + SGF max_level 2;  B: old UGF + SGF max_level 3
V=$1
export KYNEMA_MANAGER=/scratch/mkuhn/kynema-manager
source ${KYNEMA_MANAGER}/start.sh && spack-start
spack env activate -d ${KYNEMA_MANAGER}/environments/env_kynema-driver
spack load kynema-driver
export FI_MR_CACHE_MONITOR=memhooks FI_CXI_RX_MATCH_MODE=software MPICH_SMP_SINGLE_COPY_MODE=NONE MPICH_OFI_NIC_POLICY=NUMA
D=/scratch/mkuhn/smoketest_LC2.3_ugf_fine_$V
rm -rf $D && mkdir -p $D && cd $D
cp ${SLURM_SUBMIT_DIR}/LC2-oc5* .
sed -i 's#^\(\s*max_time:\).*#\1 0.02#' LC2-oc5.yaml
sed -i 's#\.\./HOS_NWT_oc5_pointwise_mesh#/scratch/mkuhn/HOS_NWT_oc5_pointwise_mesh#' LC2-oc5-nalu.yaml
sed -i 's#^time.plot_interval.*#time.plot_interval = 1#; s#^time.checkpoint_interval.*#time.checkpoint_interval = -1#' LC2-oc5-amr.inp
sed -i 's#output_frequency: 50#output_frequency: 1#' LC2-oc5-nalu.yaml
if [ $V = A ] || [ $V = D ]; then sed -i 's#^amr.max_level = 3#amr.max_level = 2#' LC2-oc5-amr.inp; fi
if [ $V = B ]; then sed -i 's#oc5_nearbody.exo#oc5-pointwise-delaunay.exo#; s#oset-HEX,oset-WEDGE,##' LC2-oc5-nalu.yaml; fi
if [ $V = D ]; then sed -i "/hybrid_factor:/{n;s#velocity: 0.05#velocity: 1.0#}" LC2-oc5-nalu.yaml; grep -A1 hybrid_factor LC2-oc5-nalu.yaml; fi
grep -E "max_level|mesh:|mesh_parts" LC2-oc5-amr.inp LC2-oc5-nalu.yaml
srun -N 4 -n 288 --ntasks-per-node=72 --distribution=block:block --cpu_bind=rank_ldom --kill-on-bad-exit=1 \
  $(which kynema_driver) --sgf 72 --ugf 216 LC2-oc5.yaml > smoke.log 2>&1
echo "srun exit status: $?"
grep -E 'Max Courant' LC2-oc5-nalu.log | head -6
grep -E '^Step|^CFL' LC2-oc5-amr.log | head -12
