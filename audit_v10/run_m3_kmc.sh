#!/usr/bin/env bash
#SBATCH --job-name=p1_kmc_M3
#SBATCH --partition=main
#SBATCH --cpus-per-task=16
#SBATCH --mem=56G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/logs/kmc_M3_%j.out
#SBATCH --error=/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/logs/kmc_M3_%j.err
set -euo pipefail
S="M3"
FASTP_DIR="/mnt/12T/huyha/Thenus-australiensis_mitogenome_analysis/results/fastp"
OUT_DIR="/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/genomescope_indiv/${S}"
KMC="/home/huyha/micromamba/envs/respect_env/bin/kmc"
KMC_TOOLS="/home/huyha/micromamba/envs/respect_env/bin/kmc_tools"
mkdir -p "${OUT_DIR}"
TMP_DIR="/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/kmc_tmp_${S}_${SLURM_JOB_ID:-$$}"
mkdir -p "${TMP_DIR}"
trap 'rm -rf "${TMP_DIR}"' EXIT
ls "${FASTP_DIR}/trim.${S}_part"*.fq.gz > "${TMP_DIR}/files.lst"
"${KMC}" -k33 -t16 -m32 -ci1 -cs10000 @"${TMP_DIR}/files.lst" "${TMP_DIR}/${S}_k33" "${TMP_DIR}"
"${KMC_TOOLS}" transform "${TMP_DIR}/${S}_k33" histogram "${OUT_DIR}/${S}_k33.histo" -cx10000
echo "[${S}] HISTO DONE!"
