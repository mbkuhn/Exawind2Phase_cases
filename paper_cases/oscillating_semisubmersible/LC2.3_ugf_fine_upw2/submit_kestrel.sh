#!/bin/bash
#SBATCH --account=hfm
#SBATCH --nodes=28
#SBATCH --partition=hbw
#SBATCH --time=14:00:00
#SBATCH --job-name=LC2.3v8upw2
#SBATCH --output=%x.%j.out  # %j will be replaced with the job ID

# OC6 Phase Ia LC2.3 (A 9.601 m, T 31.19 s full scale; KC ~2.5 on the 24 m base columns): prescribed surge oscillation of the OC5 semisubmersible
# Diagnostic: near-body resolution. Kynema-UGF uses the fine mesh oc5_nearbody_v8.exo (Wang et al. 2022 resolution,
# 20 prism layers on wet faces, 10.1 M nodes vs 3.75 M). Kynema-SGF grid as LC2.3 (a level-3 free-surface disk diverged, job 20282154).
# Laminar, otherwise identical to LC2.3, run for 6 periods. Ranks scaled ~2.9x for UGF (SGF ranks kept from the level-3 attempt).
# Kynema-Driver (Kynema-SGF background + Kynema-UGF near-body), 1:50 model scale.
# This run: LC2.3_ugf_fine (v8, job 20309278) with second-order upwind momentum (upw_factor velocity 1.0 + velocity limiter) in Kynema-UGF.
# The stored 6-period result is 3 periods plus a restart for periods 4-6 (about 9 h in total).
# Pressure AMG settings are the faster version b_cpu (job 20398925), which did not change the forces there.
# Submit from a directory holding this script and the LC2-oc5* inputs.

export SUBMIT_DIR=${SLURM_SUBMIT_DIR}
export RUN_DIR=/scratch/mkuhn/prescribed_surge_oc5_LC2.3_ugf_fine_upw2
# Kynema-UGF mesh is referenced as ../HOS_NWT_oc5_pointwise_mesh/oc5_nearbody_v8.exo,
# so RUN_DIR must be a sibling of /scratch/mkuhn/HOS_NWT_oc5_pointwise_mesh

export KYNEMA_MANAGER=/scratch/mkuhn/kynema-manager
export ENV_DIR=${KYNEMA_MANAGER}/environments/env_kynema-driver

export FI_MR_CACHE_MONITOR=memhooks
export FI_CXI_RX_MATCH_MODE=software
export MPICH_SMP_SINGLE_COPY_MODE=NONE
export MPICH_OFI_NIC_POLICY=NUMA

source ${KYNEMA_MANAGER}/start.sh && spack-start
spack env activate -d ${ENV_DIR}
spack load kynema-driver
EXE=$(which kynema_driver)
echo "EXE=$EXE"

mkdir -p ${RUN_DIR} && cd ${RUN_DIR}
pwd
if [ -e LC2-oc5.log ]; then echo "LC2-oc5.log already exists in ${RUN_DIR}; refusing to overwrite"; exit 1; fi

# Record exactly what was run
{
  echo "job: ${SLURM_JOB_ID}  date: $(date)"
  echo "exe: ${EXE}"
  echo "kynema-sgf source: $(git -C ${ENV_DIR}/kynema-sgf rev-parse HEAD)"
  git -C ${ENV_DIR}/kynema-sgf status --short
  echo "kynema-ugf source: $(git -C ${ENV_DIR}/kynema-ugf rev-parse HEAD 2>/dev/null || echo installed-from-spack)"
  git -C ${ENV_DIR}/kynema-ugf status --short 2>/dev/null
  spack find -l kynema-driver kynema-sgf kynema-ugf
} > build_info.txt 2>&1

cp ${SUBMIT_DIR}/LC2-oc5* ${SUBMIT_DIR}/submit_kestrel.sh .

srun -N 28 -n 2016 --ntasks-per-node=72 --distribution=block:block --cpu_bind=rank_ldom --kill-on-bad-exit=1 \
  ${EXE} --sgf 288 --ugf 1728 LC2-oc5.yaml > LC2-oc5.log 2>&1
echo "srun exit status: $?"
