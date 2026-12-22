#!/bin/bash
#SBATCH --account=hfm
#SBATCH --nodes=28
#SBATCH --partition=hbw
#SBATCH --time=24:00:00
#SBATCH --job-name=LC2.1v8upw2
#SBATCH --output=%x.%j.out  # %j will be replaced with the job ID

# OC6 Phase Ia LC2.1 (A 40.11 m, T 105 s full scale): prescribed surge oscillation of the OC5 semisubmersible
# Kynema-Driver (Kynema-SGF background + Kynema-UGF near-body), 1:50 model scale.
# Rerun with the settings that fixed LC2.3 (LC2.3_ugf_fine_upw2): fine Kynema-UGF mesh oc5_nearbody_v8.exo,
# second-order upwind momentum (upw_factor velocity 1.0 + velocity limiter), faster pressure AMG (b_cpu), laminar.
# Kynema-SGF grid unchanged. Only period, amplitude, run length and UGF output frequency differ from LC2.3_ugf_fine_upw2,
# plus a 0.001 s first step and 4 MAC smoothing sweeps in Kynema-SGF. 6 periods (about 18 h).
# The stored 6-period result was produced in four pieces: jobs 20425648 (0-3 T), 20434578 (restart, to 47.13 s),
# 20438821 (restart with the MAC smoothing, to 81.59 s) and 20484020 (restart, to 6 T).
# Submit from a directory holding this script and the LC2-oc5* inputs.

export SUBMIT_DIR=${SLURM_SUBMIT_DIR}
export RUN_DIR=/scratch/mkuhn/prescribed_surge_oc5_LC2.1_ugf_fine_upw2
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
