#!/bin/bash
#SBATCH -J edgeR_de
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/edgeR_de_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/edgeR_de_%j.err
#SBATCH -t 00:30:00
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 1
#SBATCH --mem=8GB

# ---------------------------------------------------------------------------
# STEP 7b (alternative) of the circRNA-seq pipeline -- see
# circRNA_analysis_pipeline_outline.txt, STEP 7 Downstream.
#
# Standalone edgeR test (circRNA_edgeR_standalone.R) on the SAME matrices
# CIRI_DE_replicate uses (run_ciri_de.sbatch), for both modes from
# build_ciriquant_matrix.sbatch (run that first):
#   corrected    RNase R-adjusted expression -- PRIMARY result.
#   uncorrected  raw circRNA-seq expression  -- SENSITIVITY check.
# Unlike CIRI_DE_replicate, this does NOT fit a gene-level term -- see
# circRNA_edgeR_standalone.R header for the full rationale and normalization.
# Run alongside run_ciri_de.sbatch and compare circRNA_de.tsv vs
# circRNA_de_edgeR.tsv per mode.
#
# Uses the same 'ciriDE' conda env as run_ciri_de.sbatch (R + edgeR); no
# CIRIquant python entry point is needed here, so CIRIquant_github_env is
# never activated.
#
# Input : ${OUTDIR}/<mode>/{library_info.csv, circRNA_bsj.csv}  (from build_ciriquant_matrix.sbatch)
# Output: ${OUTDIR}/<mode>/circRNA_de_edgeR.tsv   per-locus DE test (logFC, F, p-value, FDR)
# ---------------------------------------------------------------------------

set -euo pipefail

###########
# Software setup
###########
module purge
module load miniforge

echo ">> Preflight: checking 'ciriDE' conda env (R + edgeR)"
if ! conda run -n ciriDE Rscript -e 'suppressMessages(library(edgeR)); suppressMessages(library(optparse))' >/dev/null 2>&1; then
    echo "ERROR: conda env 'ciriDE' with R + edgeR + optparse was not found or is broken." >&2
    echo "       Create it with (see run_ciri_de.sbatch header for the channel-order rationale):" >&2
    echo "         conda create -n ciriDE -c conda-forge -c bioconda \\" >&2
    echo "             r-base bioconductor-edger bioconductor-limma r-statmod r-optparse" >&2
    exit 1
fi
conda run -n ciriDE Rscript -e 'cat("edgeR", as.character(packageVersion("edgeR")), "\n")'
echo "   ciriDE env OK"

###########
# Variables
###########
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis"
OUTDIR="${ANALYSIS_DIR}/ciri_de"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RSCRIPT="${SCRIPT_DIR}/circRNA_edgeR_standalone.R"

[[ -s "${RSCRIPT}" ]] || { echo "ERROR: missing ${RSCRIPT}" >&2; exit 1; }

###########
# edgeR per mode
###########
for MODE in corrected uncorrected; do
    MODE_DIR="${OUTDIR}/${MODE}"
    LIB="${MODE_DIR}/library_info.csv"
    BSJ="${MODE_DIR}/circRNA_bsj.csv"

    MISSING=0
    for f in "${LIB}" "${BSJ}"; do
        if [[ ! -s "${f}" ]]; then
            echo "${MODE}: missing ${f} -- run build_ciriquant_matrix.sbatch first, skipping" >&2
            MISSING=1
        fi
    done
    [[ "${MISSING}" -eq 0 ]] || continue

    echo "=== ${MODE}: circRNA_edgeR_standalone.R ==="
    conda run -n ciriDE Rscript "${RSCRIPT}" \
        --lib "${LIB}" \
        --bsj "${BSJ}" \
        --out "${MODE_DIR}/circRNA_de_edgeR.tsv"
done
