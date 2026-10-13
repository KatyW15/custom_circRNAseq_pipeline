#!/bin/bash
# ---------------------------------------------------------------------------
# Estimate RNase R fold enrichment per sample from CIRIquant output.
#
# This is fold enrichment, NOT digestion efficiency. CIRIquant does not
# report a single digestion-efficiency value (e.g. "% of linear RNA
# degraded") and this script does not compute one either -- its gtf headers
# only carry raw read counts (##Mapped_Reads, ##Circular_Reads, and, for the
# corrected run, ##RNaseR_Reads). What follows is a *relative* enrichment
# ratio derived from those counts, comparing each sample's matched RNase R(+)
# circRNA-seq library against its RNase R(-) total RNA-seq library:
#
#   circ_frac       = Circular_Reads / Mapped_Reads   (BSJ reads per million mapped reads)
#   fold_enrichment = circ_frac(RNase R+) / circ_frac(RNase R-)
#
# Rationale: RNase R degrades linear RNA but spares circRNAs, so a bigger
# rise in the BSJ-read fraction after treatment is consistent with more
# effective digestion. But fold_enrichment cannot distinguish "linear RNA
# was heavily degraded" from "this library just had unusually low linear
# content to begin with" -- it is a proxy correlated with digestion
# effectiveness, not a measurement of the fraction of linear RNA degraded.
# Because CIRIquant reports Circular_Reads/Mapped_Reads as raw counts (not
# CPM-mixed like the per-circRNA "bsj"/"fsj" gtf attributes), this ratio is
# safe to compare directly across the two libraries.
#
# Inputs (same layout as run_ciriquant_RNaseR_corrected_py2.sbatch):
#   treated (RNase R+)   : ${CIRC_CIRIQUANT_DIR}/<circrnaseq sample>/<circrnaseq sample>.gtf
#                           (step 5 output, run_ciriquant_circRNA_py2.sbatch)
#   untreated (RNase R-) : ${OUTDIR}/<rnaseq sample>/<rnaseq sample>.gtf
#                           (step 6a output, run_ciriquant_RNaseR_corrected_py2.sbatch --
#                           its own header still reports THIS library's Mapped_Reads /
#                           Circular_Reads, before the --RNaseR correction is applied)
#
# Run interactively on a login node (no sbatch needed):
#     bash estimate_rnaser_fold_enrichment.sh [output.tsv]
#   output.tsv defaults to ${ANALYSIS_DIR}/rnaser_fold_enrichment.tsv
#
# Samples with no matched circRNA-seq CIRIquant result, or no corrected
# rnaseq CIRIquant result yet, are skipped (reported at the end) -- same
# pairing rule as run_ciriquant_RNaseR_corrected_py2.sbatch.
# ---------------------------------------------------------------------------

set -uo pipefail

SAMPLESHEET="/projects/$USER/HNSCC_analysis/scripts/master_samplesheet.csv"
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis"
CIRC_CIRIQUANT_DIR="${ANALYSIS_DIR}/circRNAseq/ciriquant_noRNaseRcorrection_py2"   # RNase R(+), step 5
OUTDIR="${ANALYSIS_DIR}/ciriquant_py2"                                            # RNase R(-), step 6a

CIRC_MODALITY_SUFFIX="_circrnaseq"
RNA_MODALITY_SUFFIX="_rnaseq"

OUT_TSV="${1:-${ANALYSIS_DIR}/rnaser_fold_enrichment.tsv}"
mkdir -p "$(dirname "${OUT_TSV}")"

###########
# Pull every rnaseq sample from the master samplesheet (same filter as
# run_ciriquant_RNaseR_corrected_py2.sbatch)
###########
mapfile -t SAMPLES < <(awk -F',' \
    'NR>1 && $5=="rnaseq" && $7 ~ /\.f(ast)?q\.gz$/ && $8 ~ /\.f(ast)?q\.gz$/ {print $6}' \
    "${SAMPLESHEET}")
echo "== estimating RNase R fold enrichment for ${#SAMPLES[@]} rnaseq samples =="

printf 'rnaseq_sample\tcirc_sample\tmapped_treated\tcircular_treated\tcirc_ppm_treated\tmapped_untreated\tcircular_untreated\tcirc_ppm_untreated\tfold_enrichment\n' \
    > "${OUT_TSV}"

N_OK=0
SKIPPED=()

for SM in "${SAMPLES[@]}"; do
    CIRC_SM="${SM%${RNA_MODALITY_SUFFIX}}${CIRC_MODALITY_SUFFIX}"
    TREATED_GTF="${CIRC_CIRIQUANT_DIR}/${CIRC_SM}/${CIRC_SM}.gtf"
    UNTREATED_GTF="${OUTDIR}/${SM}/${SM}.gtf"

    if [[ ! -s "${TREATED_GTF}" ]]; then
        SKIPPED+=("${SM}: no RNase R(+) result (${TREATED_GTF})")
        continue
    fi
    if [[ ! -s "${UNTREATED_GTF}" ]]; then
        SKIPPED+=("${SM}: no RNase R-corrected result yet (${UNTREATED_GTF})")
        continue
    fi

    MAPPED_T=$(grep -m1 '^##Mapped_Reads:' "${TREATED_GTF}" | awk '{print $2}')
    CIRC_T=$(grep -m1 '^##Circular_Reads:' "${TREATED_GTF}" | awk '{print $2}')
    MAPPED_U=$(grep -m1 '^##Mapped_Reads:' "${UNTREATED_GTF}" | awk '{print $2}')
    CIRC_U=$(grep -m1 '^##Circular_Reads:' "${UNTREATED_GTF}" | awk '{print $2}')

    if [[ -z "${MAPPED_T}" || -z "${CIRC_T}" || -z "${MAPPED_U}" || -z "${CIRC_U}" ]]; then
        SKIPPED+=("${SM}: missing Mapped_Reads/Circular_Reads header in one of the two gtfs")
        continue
    fi

    read -r PPM_T PPM_U FOLD < <(awk -v mt="${MAPPED_T}" -v ct="${CIRC_T}" -v mu="${MAPPED_U}" -v cu="${CIRC_U}" '
        BEGIN {
            ppm_t = (mt > 0) ? (ct / mt * 1e6) : 0
            ppm_u = (mu > 0) ? (cu / mu * 1e6) : 0
            fold  = (ppm_u > 0) ? (ppm_t / ppm_u) : -1   # -1 = undefined (no BSJ signal untreated)
            printf "%.4f %.4f %.4f", ppm_t, ppm_u, fold
        }')

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${SM}" "${CIRC_SM}" "${MAPPED_T}" "${CIRC_T}" "${PPM_T}" "${MAPPED_U}" "${CIRC_U}" "${PPM_U}" "${FOLD}" \
        >> "${OUT_TSV}"
    N_OK=$((N_OK+1))
done

echo "  computed : ${N_OK}"
echo "  skipped  : ${#SKIPPED[@]}"
if [[ ${#SKIPPED[@]} -gt 0 ]]; then
    echo
    echo "Skipped samples:"
    printf '  %s\n' "${SKIPPED[@]}"
fi

if [[ "${N_OK}" -gt 0 ]]; then
    echo
    echo "== cohort summary (fold_enrichment, undefined values excluded) =="
    awk -F'\t' 'NR>1 && $9 != -1 {print $9}' "${OUT_TSV}" | sort -n | awk '
        { a[NR] = $1; sum += $1 }
        END {
            n = NR
            if (n == 0) { print "  no defined fold values"; exit }
            mean = sum / n
            med = (n % 2) ? a[(n+1)/2] : (a[n/2] + a[n/2 + 1]) / 2
            printf "  n=%d  mean=%.2f  median=%.2f  min=%.2f  max=%.2f\n", n, mean, med, a[1], a[n]
        }'
fi

echo
echo "RESULT: -> ${OUT_TSV}"
