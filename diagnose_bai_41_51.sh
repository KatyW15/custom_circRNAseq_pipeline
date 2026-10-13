#!/bin/bash
# Run on the Alpine login node to diagnose the recurring missing-.bai error
# for PATIENT_tumor_rnaseq (array 41) and PATIENT_tumor_rnaseq (array 51).
set -uo pipefail

OUTDIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/ciriquant_py2"
SAMPLES=("PATIENT_tumor_rnaseq" "PATIENT_tumor_rnaseq")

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
