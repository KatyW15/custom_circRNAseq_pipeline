#!/bin/bash
#SBATCH -J star_index
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/star_index_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/star_index_%j.err
#SBATCH -t 06:00:00    # D-HH:MM:SS  (human genome + GTF ~1-2 h at 16 threads)
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 16
#SBATCH --mem=64GB     # STAR genomeGenerate peaks ~32-40GB for GRCh38 + GENCODE

# ---------------------------------------------------------------------------
# STEP 4 setup (once) for the CIRCexplorer2 caller -- see
# circRNA_analysis_pipeline_outline.txt
#
# 1. refFlat annotation for `CIRCexplorer2 annotate` (GENCODE GTF -> genePred
#    -> refFlat column order: geneName first). Seconds.
# 2. STAR genome index with the GENCODE splice junctions (--sjdbGTFfile), used
#    by the STAR chimeric alignment that feeds `CIRCexplorer2 parse -t STAR`.
#
# Output:
#   ${REFFLAT}      gencode.v50.refFlat.txt next to the GTF
#   ${STAR_DIR}/    STAR index (~30GB; check /projects quota first)
# ---------------------------------------------------------------------------

set -euo pipefail

###########
# Software setup
###########
module purge
module load miniforge
conda activate circexplorer2

echo ____________________________________
which STAR gtfToGenePred
STAR --version
echo ____________________________________

###########
# Variables
###########
REF="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/GRCh38.primary_assembly.genome.fa"
GTF="/projects/$USER/HNSCC_analysis/reference_genomes/gencode/gencode.v50.annotation.gtf"
STAR_DIR="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/star_2.7.11b_gencode_v50"
REFFLAT="${GTF%.annotation.gtf}.refFlat.txt"
THREADS="${SLURM_CPUS_PER_TASK:-16}"

# Splice-junction overhang = read length - 1 is optimal; 100 is STAR's
# recommended default and works nearly as well for any read length.
SJDB_OVERHANG="${SJDB_OVERHANG:-100}"

[[ -s "${REF}" ]] || { echo "ERROR: missing reference FASTA: ${REF}" >&2; exit 1; }
[[ -s "${GTF}" ]] || { echo "ERROR: missing annotation GTF: ${GTF}" >&2; exit 1; }

###########
# 1. refFlat for CIRCexplorer2 annotate
###########
if [[ -s "${REFFLAT}" ]]; then
    echo "refFlat already present (${REFFLAT}) -- skipping"
else
    echo "Building ${REFFLAT}"
    GP_TMP="${REFFLAT}.genePred.tmp"
    gtfToGenePred -genePredExt -geneNameAsName2 "${GTF}" "${GP_TMP}"
    # refFlat = geneName (genePredExt col 12) + the first 10 genePred columns
    awk 'BEGIN{FS=OFS="\t"} {print $12,$1,$2,$3,$4,$5,$6,$7,$8,$9,$10}' "${GP_TMP}" > "${REFFLAT}"
    rm -f "${GP_TMP}"
    echo "refFlat: $(wc -l < "${REFFLAT}") transcripts"
fi

###########
# 2. STAR index (SAindex is written last, so its presence = finished build)
###########
if [[ -s "${STAR_DIR}/SAindex" ]]; then
    echo "STAR index already present (${STAR_DIR}/SAindex) -- nothing to do."
    exit 0
fi

# clear any half-built index from an earlier failed run
rm -rf "${STAR_DIR}"
mkdir -p "${STAR_DIR}"

echo "Indexing ${REF} with ${GTF} (sjdbOverhang ${SJDB_OVERHANG}, ${THREADS} threads)"
STAR --runMode genomeGenerate \
    --runThreadN "${THREADS}" \
    --genomeDir "${STAR_DIR}" \
    --genomeFastaFiles "${REF}" \
    --sjdbGTFfile "${GTF}" \
    --sjdbOverhang "${SJDB_OVERHANG}" \
    --limitGenomeGenerateRAM 60000000000 \
    --outFileNamePrefix "${STAR_DIR}/"

echo "done: $(du -sh "${STAR_DIR}" | cut -f1) in ${STAR_DIR}"
