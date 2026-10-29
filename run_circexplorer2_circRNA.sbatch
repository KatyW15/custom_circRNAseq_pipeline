#!/bin/bash
#SBATCH -J circexplorer2_circRNA
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/circexplorer2_circRNA_%A_%a.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/circexplorer2_circRNA_%A_%a.err
#SBATCH -t 12:00:00    # per-sample wall time (D-HH:MM:SS); STAR two-pass dominates
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 16      # 16 cores -> STAR --runThreadN 16
#SBATCH --mem=64GB      # STAR loads the ~30GB index, plus on-the-fly junction insertion for pass 2
#SBATCH --array=1-57

## hard coded array above, if want to define array in command line see below
## Submit one array task per circRNA sample. Get the count (= array range) with:
#   awk -F',' 'NR>1 && $5=="circrnaseq" && $7 ~ /\.f(ast)?q\.gz$/ && $8 ~ /\.f(ast)?q\.gz$/' \
#       /projects/$USER/HNSCC_analysis/scripts/master_samplesheet.csv | wc -l
#   sbatch --array=1-57 run_circexplorer2_circRNA.sbatch

# ---------------------------------------------------------------------------
# STEP 4 (CIRCexplorer2 caller) of the circRNA-seq pipeline -- see
# circRNA_analysis_pipeline_outline.txt
#
# 1. STAR two-pass alignment of the trimmed reads with chimeric detection on,
#    writing Chimeric.out.junction only (no BAM -- nothing downstream here
#    needs it). Chimeric settings match the Nextflow STAR_ALIGN_CIRC module
#    (HNSCC_multiomics_pipeline/modules/local/circrna/star_align.nf), open
#    item #23 -- override with STAR_CHIM_ARGS="..." at submit time.
# 2. CIRCexplorer2 parse -t STAR  -> back-spliced junction BED
# 3. CIRCexplorer2 annotate       -> circularRNA_known.txt (annotated BSJs only:
#    CIRCexplorer2 keeps back-splices that land on GENCODE splice sites, so
#    intergenic / unannotated-site circRNAs are not reported by this tool)
# 4. First-pass filter (readNumber >= 2, same as CIRI2's .bsj2.bed) and
#    normalise to the BED6 build_bsj_consensus.sbatch reads.
#
# Input : ${TRIMDIR}/${SM}_R{1,2}.fq.gz        from run_fastp_circRNA.sbatch
#         STAR index + refFlat                  from run_star_index.sbatch
# Output: ${STARDIR}/${SM}/Chimeric.out.junction, Log.final.out (mapping QC)
#         ${OUTDIR}/${SM}/back_spliced_junction.bed, circularRNA_known.txt
#         ${OUTDIR}/${SM}.circexplorer2.bsj.bed
#             BED6: chr start(0-based) end chr:start-end bsj_reads strand
#             (strand comes from the matching GENCODE transcript)
# ---------------------------------------------------------------------------

set -euo pipefail

###########
# Software setup
###########
module purge
module load miniforge
conda activate circexplorer2

echo ____________________________________
which STAR CIRCexplorer2
STAR --version
CIRCexplorer2 --version
echo ____________________________________

###########
# Variables
###########
SAMPLESHEET="/projects/$USER/HNSCC_analysis/scripts/master_samplesheet.csv"
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis"
MODALITY_DIR="${ANALYSIS_DIR}/circRNAseq"     # trimmed/star_mapped/circexplorer2 all nest here
TRIMDIR="${MODALITY_DIR}/trimmed"             # trimmed FASTQs from run_fastp_circRNA.sbatch
STARDIR="${MODALITY_DIR}/star_mapped"         # STAR chimeric junctions + logs
OUTDIR="${MODALITY_DIR}/circexplorer2"        # CIRCexplorer2 output
THREADS="${SLURM_CPUS_PER_TASK:-16}"

# Same references as the rest of the HNSCC build (index/refFlat from run_star_index.sbatch)
REF="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/GRCh38.primary_assembly.genome.fa"
STAR_INDEX="/projects/$USER/HNSCC_analysis/reference_genomes/hg38/star_2.7.11b_gencode_v50"
REFFLAT="/projects/$USER/HNSCC_analysis/reference_genomes/gencode/gencode.v50.refFlat.txt"

STAR_CHIM_ARGS="${STAR_CHIM_ARGS:---chimSegmentMin 12 --chimJunctionOverhangMin 12 --chimScoreMin 1 --chimScoreDropMax 20 --chimScoreSeparation 10 --chimOutType Junctions}"
MIN_READS="${MIN_READS:-2}"    # BSJ read minimum, same as CIRI2's .bsj2.bed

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
[[ -s "${STAR_INDEX}/SAindex" ]] || { echo "ERROR: STAR index not found: ${STAR_INDEX} (run run_star_index.sbatch)" >&2; exit 1; }
[[ -s "${REFFLAT}" ]] || { echo "ERROR: missing refFlat: ${REFFLAT} (run run_star_index.sbatch)" >&2; exit 1; }
[[ -s "${REF}.fai" ]] || { echo "ERROR: missing FASTA index: ${REF}.fai (samtools faidx ${REF})" >&2; exit 1; }

SM_STAR="${STARDIR}/${SM}"
SM_OUT="${OUTDIR}/${SM}"
mkdir -p "${SM_STAR}" "${SM_OUT}"

###########
# 1. STAR chimeric alignment (Log.final.out is written last = finished run)
###########
CHIM="${SM_STAR}/Chimeric.out.junction"
if [[ -s "${SM_STAR}/Log.final.out" && -f "${CHIM}" ]]; then
    echo "${SM}: STAR already finished (${SM_STAR}/Log.final.out), skipping"
else
    rm -rf "${SM_STAR}/_STARtmp" "${SM_STAR}/_STARpass1"   # leftovers from a killed run make STAR refuse to start
    # shellcheck disable=SC2086  # STAR_CHIM_ARGS is intentionally word-split
    STAR \
        --runMode alignReads \
        --genomeDir "${STAR_INDEX}" \
        --readFilesIn "${R1}" "${R2}" \
        --readFilesCommand zcat \
        --runThreadN "${THREADS}" \
        --twopassMode Basic \
        --outSAMtype None \
        ${STAR_CHIM_ARGS} \
        --outFileNamePrefix "${SM_STAR}/"
    echo "${SM}: STAR done"
fi
grep -E 'Uniquely mapped reads %|Number of chimeric reads|% of chimeric reads' "${SM_STAR}/Log.final.out" || true

###########
# 2-3. CIRCexplorer2 parse + annotate
###########
BSJ_RAW="${SM_OUT}/back_spliced_junction.bed"
KNOWN="${SM_OUT}/circularRNA_known.txt"

if [[ -s "${KNOWN}" ]]; then
    echo "${SM}: ${KNOWN} already exists, skipping CIRCexplorer2"
else
    cd "${SM_OUT}"   # CIRCexplorer2 writes its log/temp files to the working dir
    CIRCexplorer2 parse -t STAR "${CHIM}" -b "${BSJ_RAW}" > "${SM_OUT}/parse.log" 2>&1
    CIRCexplorer2 annotate \
        -r "${REFFLAT}" \
        -g "${REF}" \
        -b "${BSJ_RAW}" \
        -o "${KNOWN}" > "${SM_OUT}/annotate.log" 2>&1
fi

###########
# 4. First-pass filter + BED6 for the consensus step
###########
# circularRNA_known.txt columns: 1 chrom  2 start(0-based)  3 end  4 name
#   5 score  6 strand  ...  13 readNumber  14 circType  15 geneName
BED="${OUTDIR}/${SM}.circexplorer2.bsj.bed"
awk -v m="${MIN_READS}" 'BEGIN{FS=OFS="\t"} !/^#/ && NF>=13 && $13+0 >= m {print $1, $2, $3, $1":"$2"-"$3, $13, $6}' "${KNOWN}" \
    | sort -k1,1 -k2,2n > "${BED}"

N_RAW=$(wc -l < "${BSJ_RAW}")
N_KNOWN=$(grep -vc '^#' "${KNOWN}" || true)
N_BED=$(wc -l < "${BED}")
echo "${SM}: ${N_RAW} back-spliced junctions -> ${N_KNOWN} annotated circRNAs -> ${N_BED} with >=${MIN_READS} reads"
echo "${SM}: done"
