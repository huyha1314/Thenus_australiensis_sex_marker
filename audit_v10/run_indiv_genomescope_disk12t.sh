#!/usr/bin/env bash
#SBATCH --job-name=p1_gs2_12t
#SBATCH --partition=main
#SBATCH --array=1-5%3
#SBATCH --cpus-per-task=16
#SBATCH --mem=56G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/logs/gs212t_%A_%a.out
#SBATCH --error=/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/logs/gs212t_%A_%a.err
set -euo pipefail

SAMPLES=(F1 F2 F3 M1 M2)
S="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"
FASTP_DIR="/mnt/12T/huyha/Thenus-australiensis_mitogenome_analysis/results/fastp"
OUT_DIR="/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/genomescope_indiv/${S}"
KMC="/home/huyha/micromamba/envs/respect_env/bin/kmc"
KMC_TOOLS="/home/huyha/micromamba/envs/respect_env/bin/kmc_tools"
GS2="/home/huyha/micromamba/envs/respect_env/bin/genomescope2"

mkdir -p "${OUT_DIR}"
TMP_DIR="/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/kmc_tmp_${S}_${SLURM_JOB_ID:-$$}"
mkdir -p "${TMP_DIR}"
trap 'rm -rf "${TMP_DIR}"' EXIT

ls "${FASTP_DIR}/trim.${S}_part"*.fq.gz > "${TMP_DIR}/files.lst"
echo "[${S}] Disk-mode KMC k=33 on /mnt/12T (-m32 -t16 -ci1 -cs10000)..."
"${KMC}" -k33 -t16 -m32 -ci1 -cs10000 @"${TMP_DIR}/files.lst" "${TMP_DIR}/${S}_k33" "${TMP_DIR}"
"${KMC_TOOLS}" transform "${TMP_DIR}/${S}_k33" histogram "${OUT_DIR}/${S}_k33.histo" -cx10000

echo "[${S}] Running GenomeScope v2.0 (k=33, p=2)..."
"${GS2}" -i "${OUT_DIR}/${S}_k33.histo" -o "${OUT_DIR}/gs2_k33" -k 33 -p 2 -n "${S}_k33"
echo "[${S}] DONE!"
cat "${OUT_DIR}/gs2_k33/summary.txt"
