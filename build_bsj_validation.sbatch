#!/bin/bash
#SBATCH -J bsj_validation
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/bsj_validation_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/bsj_validation_%j.err
#SBATCH -t 00:30:00    # whole cohort, seconds of real work
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 1
#SBATCH --mem=4GB

#
# NOT part of job_inchain_totalRNAseq.sh -- run this after both
# build_bsj_consensus.sbatch (circRNA branch) and run_ciri2_totalRNAseq.sbatch.

# ---------------------------------------------------------------------------
# STEP 6b (orthogonal validation) -- see circRNA_analysis_pipeline_outline.txt
#
# Intersect the circRNA-seq consensus BSJ set with circRNAs detected de novo in
# the matched RNase R(-) total RNA-seq libraries. A consensus circRNA that is
# ALSO found in non-enriched data is much less likely to be an RNase R artifact
# (rolling-circle / template switching) -> per-circRNA confidence flag alongside
# the STEP 6a --RNaseR expression correction.
#
# Matching is by BSJ COORDINATES, same rule as annotate_ciri_de.sbatch: same
# chr, compatible strand ('.'/unknown matches either), and start AND end each
# within +/- SLOP bp. When several candidates qualify, the nearest one
# (smallest |d start| + |d end|) wins. Both ends must agree because a BSJ is
# defined by its two splice sites -- two circRNAs that merely overlap (nested
# circles, alternative back-splicing in one gene) are different circRNAs and
# must not validate each other.
#
# Cohort table: consensus loci from all samples are grouped into cohort loci
# by the same rule, anchored on the first (lowest start) member, so a group
# cannot drift beyond SLOP of its anchor by chaining. Each total RNA-seq BSJ
# is then matched to its nearest cohort locus.
#
# Input:
#   circRNA-seq per-sample consensus  ${ANALYSIS_DIR}/circRNAseq/consensus/<circ sample>.consensus.bed
#                                       (BED6+2: chr start end name reads strand n_tools tools_csv)
#   total RNA-seq CIRI2 loci          ${ANALYSIS_DIR}/total_RNAseq/ciri2/<rnaseq sample>.bsj2.bed
#                                       (BED6: chr start end name reads strand)
#
# Pairing (sample_id = <patient>_<tissue>_<modality>):
#   TP#####_tumor_rnaseq   <->   TP#####_tumor_circrnaseq
#
# Output (${ANALYSIS_DIR}/validation):
#   <circ sample>.validation.bed     per matched pair, one row per consensus locus:
#       chr start end locus circseq_bsj strand found_in_totalRNA(0/1) totalRNA_bsj
#   pair_overview.tsv                per pair: n_consensus, n_validated, pct
#   cohort.circRNA_vs_totalRNA.tsv   per consensus locus across the cohort:
#       chr start end locus strand n_circseq_samples n_totalRNA_samples validated(yes/no)
# ---------------------------------------------------------------------------

set -euo pipefail

###########
# Software setup
###########
module purge
module load miniforge
conda activate circrna     # any python3 works; stdlib only

echo ____________________________________
which python3; python3 --version
echo ____________________________________

###########
# Variables
###########
SAMPLESHEET="/projects/$USER/HNSCC_analysis/scripts/master_samplesheet.csv"
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis"
CONSENSUS_DIR="${ANALYSIS_DIR}/circRNAseq/consensus"   # from build_bsj_consensus.sbatch (its ANALYSIS_DIR is .../circRNAseq)
CIRI2_RNA_DIR="${ANALYSIS_DIR}/total_RNAseq/ciri2"     # from run_ciri2_totalRNAseq.sbatch
OUTDIR="${ANALYSIS_DIR}/validation"

SLOP="${SLOP:-5}"                       # bp margin for matching BSJs (match build_bsj_consensus / annotate_ciri_de)
RNA_MODALITY_SUFFIX="_rnaseq"
CIRC_MODALITY_SUFFIX="_circrnaseq"

mkdir -p "${OUTDIR}"
[[ -s "${SAMPLESHEET}" ]] || { echo "ERROR: missing samplesheet: ${SAMPLESHEET}" >&2; exit 1; }

###########
# rnaseq sample list -- same filter as run_*_totalRNAseq.sbatch
###########
mapfile -t RNA_SAMPLES < <(awk -F',' \
    'NR>1 && $5=="rnaseq" && $7 ~ /\.f(ast)?q\.gz$/ && $8 ~ /\.f(ast)?q\.gz$/ {print $6}' \
    "${SAMPLESHEET}")
[[ ${#RNA_SAMPLES[@]} -gt 0 ]] || { echo "ERROR: no rnaseq samples in ${SAMPLESHEET}" >&2; exit 1; }
echo "validation: ${#RNA_SAMPLES[@]} rnaseq samples, SLOP=${SLOP}"

###########
# Pair list: circ sample, rnaseq sample, consensus BED, total-RNA BED
###########
PAIRS="${OUTDIR}/.pairs.tmp"
: > "${PAIRS}"

for RNA_SM in "${RNA_SAMPLES[@]}"; do
    CIRC_SM="${RNA_SM%${RNA_MODALITY_SUFFIX}}${CIRC_MODALITY_SUFFIX}"
    CONS="${CONSENSUS_DIR}/${CIRC_SM}.consensus.bed"
    RNA_BED="${CIRI2_RNA_DIR}/${RNA_SM}.bsj2.bed"

    if [[ ! -s "${CONS}" ]]; then
        echo "WARN ${RNA_SM}: no circseq consensus (${CONS}), skipping pair" >&2
        continue
    fi
    if [[ ! -s "${RNA_BED}" ]]; then
        echo "WARN ${RNA_SM}: no total-RNA CIRI2 BED (${RNA_BED}), skipping pair" >&2
        continue
    fi
    printf '%s\t%s\t%s\t%s\n' "${CIRC_SM}" "${RNA_SM}" "${CONS}" "${RNA_BED}" >> "${PAIRS}"
done

###########
# Fail loudly if no pair was processed (every pair skipped = wrong input paths,
# not "0 circRNAs validated"; the per-pair WARN lines are in the .err file)
###########
if [[ ! -s "${PAIRS}" ]]; then
    echo "ERROR: no circRNA-seq/total RNA-seq pair was processed -- every pair was skipped." >&2
    echo "       Check the WARN lines above; expected inputs:" >&2
    echo "         consensus : ${CONSENSUS_DIR}/<circ sample>.consensus.bed" >&2
    echo "         total RNA : ${CIRI2_RNA_DIR}/<rnaseq sample>.bsj2.bed" >&2
    rm -f "${PAIRS}"
    exit 1
fi

OVERVIEW="${OUTDIR}/pair_overview.tsv"
COHORT="${OUTDIR}/cohort.circRNA_vs_totalRNA.tsv"

###########
# Per-pair validation + cohort table
###########
python3 - "${PAIRS}" "${OUTDIR}" "${OVERVIEW}" "${COHORT}" "${SLOP}" <<'PY'
import bisect
import sys
from collections import defaultdict

pairs_path, outdir, overview_path, cohort_path, slop = sys.argv[1:5] + [int(sys.argv[5])]


def read_bed(path):
    """BED6 -> [(chr, start, end, reads, strand)]; extra columns ignored."""
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            rows.append((p[0], int(p[1]), int(p[2]), int(float(p[4])), p[5]))
    return rows


def build_index(rows):
    """chr -> (sorted starts, rows sorted by start), for bisect lookups."""
    by_chr = defaultdict(list)
    for r in rows:
        by_chr[r[0]].append(r)
    index = {}
    for chrom, rs in by_chr.items():
        rs.sort(key=lambda r: (r[1], r[2]))
        index[chrom] = ([r[1] for r in rs], rs)
    return index


def strand_ok(a, b):
    return not (a in "+-" and b in "+-" and a != b)


def nearest(starts, rows, start, end, strand):
    """Nearest row with start and end each within slop and a compatible strand."""
    lo = bisect.bisect_left(starts, start - slop)
    hi = bisect.bisect_right(starts, start + slop)
    best, best_d = None, None
    for i in range(lo, hi):
        r = rows[i]
        if abs(r[2] - end) > slop or not strand_ok(strand, r[4]):
            continue
        d = abs(r[1] - start) + abs(r[2] - end)
        if best is None or d < best_d:
            best, best_d = i, d
    return best


def match(index, chrom, start, end, strand):
    if chrom not in index:
        return None
    starts, rows = index[chrom]
    i = nearest(starts, rows, start, end, strand)
    return None if i is None else rows[i]


pairs = []
with open(pairs_path) as f:
    for line in f:
        circ_sm, rna_sm, cons, rna_bed = line.rstrip("\n").split("\t")
        pairs.append((circ_sm, rna_sm, read_bed(cons), read_bed(rna_bed)))

# ---- per pair: one row per consensus locus ----
with open(overview_path, "w") as ov:
    ov.write("circ_sample\trnaseq_sample\tn_consensus\tn_validated\tpct_validated\n")
    for circ_sm, rna_sm, cons, rna in pairs:
        rna_index = build_index(rna)
        n_val = 0
        with open("%s/%s.validation.bed" % (outdir, circ_sm), "w") as out:
            for chrom, s, e, reads, strand in sorted(cons, key=lambda r: (r[0], r[1], r[2])):
                m = match(rna_index, chrom, s, e, strand)
                n_val += m is not None
                out.write("\t".join(map(str, (
                    chrom, s, e, "%s:%d-%d" % (chrom, s, e), reads, strand,
                    1 if m else 0, m[3] if m else 0,
                ))) + "\n")
        n = len(cons)
        pct = "%.1f" % (100.0 * n_val / n) if n else "NA"
        ov.write("%s\t%s\t%d\t%d\t%s\n" % (circ_sm, rna_sm, n, n_val, pct))
        print("%s <-> %s: %d/%d consensus circRNAs also in total RNA (%s%%)"
              % (circ_sm, rna_sm, n_val, n, pct))

# ---- cohort: group consensus loci across samples, anchored on first member ----
# cohort[chr] = (anchor starts, anchors); anchor = [chr, start, end, _, strand, circ_samples, rna_samples]
cohort = {}
all_cons = sorted(
    ((r, circ_sm) for circ_sm, _, cons, _ in pairs for r in cons),
    key=lambda x: (x[0][0], x[0][1], x[0][2]),
)
for (chrom, s, e, _, strand), circ_sm in all_cons:
    starts, anchors = cohort.setdefault(chrom, ([], []))
    i = nearest(starts, anchors, s, e, strand)
    if i is None:
        # input is start-sorted, so appending keeps `starts` sorted
        anchors.append([chrom, s, e, None, strand, set(), set()])
        starts.append(s)
        i = len(anchors) - 1
    anchors[i][5].add(circ_sm)

for _, rna_sm, _, rna in pairs:
    for chrom, s, e, _, strand in rna:
        if chrom not in cohort:
            continue
        starts, anchors = cohort[chrom]
        i = nearest(starts, anchors, s, e, strand)
        if i is not None:
            anchors[i][6].add(rna_sm)

n_loci = n_val = 0
with open(cohort_path, "w") as out:
    out.write("chr\tstart\tend\tlocus\tstrand\tn_circseq_samples\tn_totalRNA_samples\tvalidated\n")
    for chrom in sorted(cohort):
        for chrom_, s, e, _, strand, cS, rS in cohort[chrom][1]:
            n_loci += 1
            n_val += bool(rS)
            out.write("\t".join(map(str, (
                chrom_, s, e, "%s:%d-%d" % (chrom_, s, e), strand,
                len(cS), len(rS), "yes" if rS else "no",
            ))) + "\n")

print("----")
print("cohort: %d/%d consensus circRNA loci validated in >=1 total RNA-seq library" % (n_val, n_loci))
PY

rm -f "${PAIRS}"

echo "  per-pair beds : ${OUTDIR}/<circ sample>.validation.bed"
echo "  pair overview : ${OVERVIEW}"
echo "  cohort table  : ${COHORT}"
