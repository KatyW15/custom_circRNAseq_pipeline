#!/bin/bash
#SBATCH -J bowtie2_index
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/bowtie2_index_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/bowtie2_index_%j.err
#SBATCH -t 08:00:00    # D-HH:MM:SS  (human genome ~2-4 h at 8 threads)
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 8
#SBATCH --mem=32GB

# ---------------------------------------------------------------------------
# STEP 4 setup (once) for the find_circ caller -- see
# circRNA_analysis_pipeline_outline.txt
#
# Bowtie2 index of the same GRCh38 FASTA, used twice by find_circ: the
# end-to-end genome alignment (unmapped reads -> anchors) and the anchor
# alignment that find_circ.py scans for back-splices. find_circ.py itself
# reads the FASTA directly (-G), using the existing ${REF}.fai.
#
# Output: ${BT2_DIR}/GRCh38.primary_assembly.{1-4,rev.1-2}.bt2  (~4GB)
# ---------------------------------------------------------------------------

set -euo pipefail

###########
# Software setup
###########
module purge
module load miniforge
# find_circ is a clone of CIRIquant_github_env, whose activate.d hooks
# reference unset variables -- fatal under set -u (see software_requirements.md)
set +u
conda activate find_circ
set -u

echo ____________________________________
which bowtie2-build
bowtie2-build --version | head -n1 || true
echo ____________________________________

###########
# Variables
###########
REF="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/GRCh38.primary_assembly.genome.fa"
BT2_DIR="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/bowtie2"
BT2_PREFIX="${BT2_DIR}/GRCh38.primary_assembly"
THREADS="${SLURM_CPUS_PER_TASK:-8}"

[[ -s "${REF}" ]] || { echo "ERROR: missing reference FASTA: ${REF}" >&2; exit 1; }

###########
# Build the index (rev.2 is written last, so its presence = finished build;
# .bt2l is the large-index variant bowtie2-build switches to for >4Gb genomes)
###########
if [[ -s "${BT2_PREFIX}.rev.2.bt2" || -s "${BT2_PREFIX}.rev.2.bt2l" ]]; then
    echo "Index already present (${BT2_PREFIX}.rev.2.bt2) -- nothing to do."
    exit 0
fi

mkdir -p "${BT2_DIR}"
rm -f "${BT2_PREFIX}".*.bt2 "${BT2_PREFIX}".*.bt2l   # clear any half-built index

echo "Indexing ${REF} -> ${BT2_PREFIX} (${THREADS} threads)"
bowtie2-build --threads "${THREADS}" "${REF}" "${BT2_PREFIX}"

[[ -s "${REF}.fai" ]] || { echo "NOTE: ${REF}.fai missing -- find_circ.py -G needs it; building"; samtools faidx "${REF}"; }

echo "done: $(du -sh "${BT2_DIR}" | cut -f1) in ${BT2_DIR}"
