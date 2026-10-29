#!/bin/bash
#SBATCH -J find_circ_circRNA
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/find_circ_circRNA_%A_%a.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/find_circ_circRNA_%A_%a.err
#SBATCH -t 12:00:00    # per-sample wall time (D-HH:MM:SS); --very-sensitive first pass dominates
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 16      # 16 cores -> bowtie2 -p 16
#SBATCH --mem=32GB
#SBATCH --array=1-57

## hard coded array above, if want to define array in command line see below
## Submit one array task per circRNA sample. Get the count (= array range) with:
#   awk -F',' 'NR>1 && $5=="circrnaseq" && $7 ~ /\.f(ast)?q\.gz$/ && $8 ~ /\.f(ast)?q\.gz$/' \
#       /projects/$USER/HNSCC_analysis/scripts/master_samplesheet.csv | wc -l
#   sbatch --array=1-57 run_find_circ_circRNA.sbatch

# ---------------------------------------------------------------------------
# STEP 4 (find_circ caller) of the circRNA-seq pipeline -- see
# circRNA_analysis_pipeline_outline.txt
#
# find_circ's canonical workflow (README of v1.2), same settings as the
# Nextflow FIND_CIRC module (HNSCC_multiomics_pipeline/modules/local/circrna/find_circ.nf):
# 1. Bowtie2 end-to-end alignment of the trimmed pairs; keep ONLY the unmapped
#    reads (straight from the stream -- no full BAM / sort needed)
# 2. unmapped2anchors.py: take 20 nt anchors from both ends of each unmapped read
# 3. Bowtie2 anchor alignment (--reorder keeps each A/B anchor pair adjacent)
#    piped into find_circ.py, which looks for anchors aligning in back-spliced
#    order and extends them to a splice signal
# 4. README filters: CIRCULAR, no chrM, >= MIN_READS reads, UNAMBIGUOUS_BP,
#    ANCHOR_UNIQUE, length <= 100 kb (maxlength.py)
# 5. Normalise to the BED6 build_bsj_consensus.sbatch reads.
#
# Input : ${TRIMDIR}/${SM}_R{1,2}.fq.gz        from run_fastp_circRNA.sbatch
#         Bowtie2 index                         from run_bowtie2_index.sbatch
# Output: ${OUTDIR}/${SM}/sites.bed             raw find_circ candidates (all categories)
#         ${OUTDIR}/${SM}/sites.filtered.bed    after the README filters
#         ${OUTDIR}/${SM}/*.log                 bowtie2 + find_circ stats
#         ${OUTDIR}/${SM}.find_circ.bsj.bed
#             BED6: chr start(0-based) end chr:start-end bsj_reads strand
#             (strand from the splice signal, GT/AG -> + , CT/AC -> -)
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
which bowtie2 samtools find_circ.py unmapped2anchors.py maxlength.py
bowtie2 --version 2>/dev/null | head -n1 || true
python --version
echo ____________________________________

###########
# Variables
###########
SAMPLESHEET="/projects/$USER/HNSCC_analysis/scripts/master_samplesheet.csv"
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis"
MODALITY_DIR="${ANALYSIS_DIR}/circRNAseq"     # trimmed/find_circ all nest here
TRIMDIR="${MODALITY_DIR}/trimmed"             # trimmed FASTQs from run_fastp_circRNA.sbatch
OUTDIR="${MODALITY_DIR}/find_circ"            # find_circ output
THREADS="${SLURM_CPUS_PER_TASK:-16}"

# Same references as the rest of the HNSCC build (index from run_bowtie2_index.sbatch)
REF="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/GRCh38.primary_assembly.genome.fa"
BT2_PREFIX="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/bowtie2/GRCh38.primary_assembly"

MIN_READS="${MIN_READS:-2}"     # BSJ read minimum, same as CIRI2's .bsj2.bed
MAX_LEN="${MAX_LEN:-100000}"    # max circRNA genomic span (README default)

# Set to 1 to remove the intermediate unmapped BAM / anchors once find_circ succeeds
DELETE_INTERMEDIATE="${DELETE_INTERMEDIATE:-0}"

###########
# Pull this task's sample from the master samplesheet
###########
# Identical filter to run_fastp_circRNA.sbatch / run_bwa_circRNA.sbatch, so
# array index N maps to the same sample across every step.
#   6 sample_id   7 fastq_1   8 fastq_2
line_number=$SLURM_ARRAY_TASK_ID
echo "array number ${SLURM_ARRAY_TASK_ID}"

SM=$(awk -F',' \
    'NR>1 && $5=="circrnaseq" && $7 ~ /\.f(ast)?q\.gz$/ && $8 ~ /\.f(ast)?q\.gz$/ {print $6}' \
    "${SAMPLESHEET}" | sed -n "${line_number}p")

if [[ -z "${SM}" ]]; then
    echo "ERROR: no circRNA row ${line_number} in ${SAMPLESHEET}" >&2
    exit 1
fi
echo "sample ${SM}"

R1="${TRIMDIR}/${SM}_R1.fq.gz"
R2="${TRIMDIR}/${SM}_R2.fq.gz"
[[ -s "${R1}" ]] || { echo "ERROR: missing trimmed R1: ${R1}" >&2; exit 1; }
[[ -s "${R2}" ]] || { echo "ERROR: missing trimmed R2: ${R2}" >&2; exit 1; }
[[ -s "${BT2_PREFIX}.rev.2.bt2" || -s "${BT2_PREFIX}.rev.2.bt2l" ]] \
    || { echo "ERROR: Bowtie2 index not found: ${BT2_PREFIX} (run run_bowtie2_index.sbatch)" >&2; exit 1; }
[[ -s "${REF}.fai" ]] || { echo "ERROR: missing FASTA index: ${REF}.fai (samtools faidx ${REF})" >&2; exit 1; }

SM_OUT="${OUTDIR}/${SM}"
mkdir -p "${SM_OUT}"

UNMAPPED="${SM_OUT}/unmapped.bam"
ANCHORS="${SM_OUT}/anchors.fq.gz"
SITES="${SM_OUT}/sites.bed"
FILTERED="${SM_OUT}/sites.filtered.bed"

###########
# 1. Full alignment -> unmapped reads only
###########
# .done marker: unmapped.bam is written as a stream, so its existence alone
# does not mean bowtie2 finished.
if [[ -f "${UNMAPPED}.done" ]]; then
    echo "${SM}: ${UNMAPPED} already exists, skipping first bowtie2 pass"
else
    bowtie2 -p "${THREADS}" --very-sensitive --mm --score-min=C,-15,0 \
        -x "${BT2_PREFIX}" -1 "${R1}" -2 "${R2}" 2> "${SM_OUT}/bowtie2_genome.log" \
        | samtools view -@ 4 -b -f 4 -o "${UNMAPPED}" -
    touch "${UNMAPPED}.done"
    echo "${SM}: first pass done"
fi
tail -n 1 "${SM_OUT}/bowtie2_genome.log" || true   # overall alignment rate

###########
# 2-3. Anchors -> anchor alignment -> find_circ.py
###########
if [[ -f "${SITES}.done" ]]; then
    echo "${SM}: ${SITES} already exists, skipping find_circ"
else
    unmapped2anchors.py "${UNMAPPED}" | gzip > "${ANCHORS}"
    bowtie2 -p "${THREADS}" --reorder --mm --score-min=C,-15,0 -q \
        -x "${BT2_PREFIX}" -U "${ANCHORS}" 2> "${SM_OUT}/bowtie2_anchors.log" \
        | find_circ.py \
            --genome="${REF}" \
            --prefix="${SM}_" \
            --name="${SM}" \
            --stats="${SM_OUT}/find_circ_stats.log" \
            --reads="${SM_OUT}/spliced_reads.fa" \
        > "${SITES}" 2> "${SM_OUT}/sites.log"
    touch "${SITES}.done"
    echo "${SM}: find_circ done"
fi

###########
# 4. README filters
###########
# sites.bed columns: 1 chrom  2 start  3 end  4 name  5 n_reads  6 strand ...
#   18 category flags (CIRCULAR / LINEAR, UNAMBIGUOUS_BP, ANCHOR_UNIQUE, ...)
# grep exits 1 when nothing matches; that is a valid (empty) result, not an error.
{ grep CIRCULAR "${SITES}" || true; } \
    | { grep -v chrM || true; } \
    | awk -v m="${MIN_READS}" 'BEGIN{FS=OFS="\t"} $5+0 >= m' \
    | { grep UNAMBIGUOUS_BP || true; } \
    | { grep ANCHOR_UNIQUE || true; } \
    | maxlength.py "${MAX_LEN}" \
    > "${FILTERED}"

###########
# 5. BED6 for the consensus step
###########
BED="${OUTDIR}/${SM}.find_circ.bsj.bed"
awk 'BEGIN{FS=OFS="\t"} !/^#/ && NF>=6 {print $1, $2, $3, $1":"$2"-"$3, $5, $6}' "${FILTERED}" \
    | sort -k1,1 -k2,2n > "${BED}"

N_SITES=$(grep -vc '^#' "${SITES}" || true)
N_CIRC=$(grep -c CIRCULAR "${SITES}" || true)
N_BED=$(wc -l < "${BED}")
echo "${SM}: ${N_SITES} junctions (${N_CIRC} circular) -> ${N_BED} passing filters (>=${MIN_READS} reads)"

###########
# Optionally reclaim scratch
###########
if [[ "${DELETE_INTERMEDIATE}" == "1" ]]; then
    echo "${SM}: removing ${UNMAPPED} ${ANCHORS}"
    rm -f "${UNMAPPED}" "${ANCHORS}"
fi

echo "${SM}: done"
