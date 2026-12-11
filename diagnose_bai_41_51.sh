#!/bin/bash
# Run on the Alpine login node to diagnose the recurring missing-.bai error
# for the samples given as arguments (originally array tasks 41 and 51):
#   bash diagnose_bai_41_51.sh <sample>_tumor_rnaseq [<sample>_tumor_rnaseq ...]
set -uo pipefail

OUTDIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/ciriquant_py2"
SAMPLES=("$@")
[ ${#SAMPLES[@]} -gt 0 ] || { echo "usage: bash $0 <sample> [<sample> ...]"; exit 1; }

echo "== scratch quota/usage =="
myquota 2>/dev/null || df -h "/scratch/alpine/$USER" 2>/dev/null || echo "(no quota command found, check manually)"
echo

for SM in "${SAMPLES[@]}"; do
    ALIGN_DIR="${OUTDIR}/${SM}/align"
    echo "== ${SM}: ${ALIGN_DIR} =="
    if [[ -d "${ALIGN_DIR}" ]]; then
        ls -la "${ALIGN_DIR}"
    else
        echo "(align/ dir does not exist -- job never got this far)"
    fi
    echo
done

echo "== most recent slurm .err for these two samples (full content) =="
echo "(point this at whatever job id the latest resubmission used, e.g.:)"
echo "  cat /scratch/alpine/\$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/ciriquant_RNaseR_corrected_py2_<JOBID>_41.err"
echo "  cat /scratch/alpine/\$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/ciriquant_RNaseR_corrected_py2_<JOBID>_51.err"
