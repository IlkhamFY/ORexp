#!/usr/bin/env bash
#SBATCH --job-name=orexp-h3
#SBATCH --account=def-ravh011_cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=/scratch/ilkham/orexp_physics/h3_v1/logs/%x_%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
module load StdEnv/2023 python/3.12 rdkit
source /scratch/ilkham/venvs/orexp_h3/bin/activate
export H3_BIN=/scratch/ilkham/orexp_physics/deps
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_STACKSIZE=500M TMPDIR="${SLURM_TMPDIR:?}" PYTHONDONTWRITEBYTECODE=1
ulimit -s unlimited
python code/h3_array.py --root /scratch/ilkham/orexp_physics/h3_v1 \
    --mode "${1:?pilot, search or response}" --task "${SLURM_ARRAY_TASK_ID:?}"
