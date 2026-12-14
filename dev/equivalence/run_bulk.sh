#!/usr/bin/env bash
#SBATCH --partition=ncpu
#SBATCH --account=u_babs
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
set -euo pipefail
. <WORKSPACE>/bst_work/scripts/preamble.sh
export BST_LIB=${BST_LIB:?} 
$SING Rscript <WORKSPACE>/bst_work/harness/run_bulk.R "${LABEL:?}" "${STAGES:-ABC}"
