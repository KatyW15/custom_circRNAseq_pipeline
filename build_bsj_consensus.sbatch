#!/bin/bash
#SBATCH -J bsj_consensus
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/bsj_consensus_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/bsj_consensus_%j.err
#SBATCH -t 00:30:00    # whole cohort, seconds of real work
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 1
#SBATCH --mem=4GB


# ---------------------------------------------------------------------------
# STEP 4 (consensus) of the circRNA-seq pipeline -- see
# circRNA_analysis_pipeline_outline.txt
#
# Merge the per-tool BSJ call sets for each sample into one consensus locus
# set, tag every locus with how many (and which) tools called it, and keep
# those passing the mode's tool minimum. Then merge every sample's consensus
# into one cohort-wide union BED -- the fixed locus set that
# run_ciriquant_circRNA_py2.sbatch quantifies in every sample (so the DE
# matrix has consistent rows) -- plus a cohort table of tool support per locus.
#
# CONSENSUS_MODE (set at submit time, default permissive):
#   permissive  keep a BSJ called by >= 1 tool in a sample
#   strict      keep a BSJ only if >= 2 tools called it IN THE SAME SAMPLE
#               (the >=2-of-3 precision filter from the outline)
#   sbatch --export=ALL,CONSENSUS_MODE=strict build_bsj_consensus.sbatch
# Both modes write to the same files (CIRIquant / validation read fixed paths);
# the mode used is recorded in consensus_summary.tsv. A permissive run's cohort
# table carries max_tools_same_sample, so filtering it to >= 2 later gives the
# strict locus set without rerunning.
#
# TOOLS (default all three) lists the callers to merge. Every listed tool's
# BED must exist for every sample, otherwise the script stops -- so a cohort
# can't silently end up with some samples merged from fewer tools than others.
# To rebuild the CIRI2-only consensus:  --export=ALL,TOOLS=ciri2
#
# Matching is by BSJ COORDINATES, same rule as build_bsj_validation.sbatch and
# annotate_ciri_de.sbatch: same chr, compatible strand ('.'/unknown matches
# either), and start AND end each within +/- SLOP bp. Both ends must agree
# because a BSJ is defined by its two splice sites -- two circRNAs that merely
# overlap (nested circles, alternative back-splicing in one gene) are
# different circRNAs and must not count as support for each other.
#
# Grouping is anchored: calls are processed in (chr, start, end) order and
# each joins the nearest existing group whose FIRST member is within SLOP at
# both ends (else it starts a new group), so a group cannot drift by chaining.
# Per sample, the reported coordinates come from the highest-priority tool in
# the group (ciri2 > circexplorer2 > find_circ), so loci keep CIRI2's
# coordinates wherever CIRI2 saw them -- the same BWA-based convention
# CIRIquant quantifies with. Cohort loci use the same rule (a sample locus
# CIRI2 supported wins), falling back to the group's first member.
#
# Input  (per sample, BED6: chr start[0-based] end name bsj_reads strand):
#   ciri2          ${ANALYSIS_DIR}/ciri2/${SM}.bsj2.bed                       run_ciri2_circRNA.sbatch
#   circexplorer2  ${ANALYSIS_DIR}/circexplorer2/${SM}.circexplorer2.bsj.bed  run_circexplorer2_circRNA.sbatch
#   find_circ      ${ANALYSIS_DIR}/find_circ/${SM}.find_circ.bsj.bed          run_find_circ_circRNA.sbatch
# Output (${OUTDIR} = ${ANALYSIS_DIR}/consensus):
#   ${SM}.consensus.bed              per-sample consensus, BED6+2
#                                    (extra cols: n_tools, tools_csv)
#   cohort.consensus.union.bed       BED6 union across all samples -> CIRIquant --bed
#   cohort.consensus.tools.tsv       one row per union locus (same order/coords):
#       chr start end locus strand n_samples
#       tools_any_sample        every tool that called it, in any sample
#       n_tools_any_sample      count of the above
#       max_tools_same_sample   most tools agreeing within one sample
#       tool_support            label from max_tools_same_sample: 1_tool / 2_tools / 3_tools
#       <tool>_samples          per tool, number of samples it was called in
#       n_samples_multi_tool    samples where >= 2 tools agreed
#   consensus_summary.tsv            per-sample locus counts, by tool support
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
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/circRNAseq"
OUTDIR="${ANALYSIS_DIR}/consensus"

CONSENSUS_MODE="${CONSENSUS_MODE:-permissive}"
TOOLS="${TOOLS:-ciri2,circexplorer2,find_circ}"
SLOP="${SLOP:-5}"             # bp margin for matching BSJs across tools / samples

case "${CONSENSUS_MODE}" in
    permissive) MIN_TOOLS=1 ;;
    strict)     MIN_TOOLS=2 ;;
    *) echo "ERROR: CONSENSUS_MODE must be permissive or strict (got '${CONSENSUS_MODE}')" >&2; exit 1 ;;
esac

# Per-tool normalised BSJ BEDs. "__SM__" is replaced with the sample id.
# Every file must be BED6 (chr, start 0-based, end, name, bsj_reads, strand).
declare -A TOOL_BED=(
    [ciri2]="${ANALYSIS_DIR}/ciri2/__SM__.bsj2.bed"
    [circexplorer2]="${ANALYSIS_DIR}/circexplorer2/__SM__.circexplorer2.bsj.bed"
    [find_circ]="${ANALYSIS_DIR}/find_circ/__SM__.find_circ.bsj.bed"
)

IFS=',' read -r -a USE_TOOLS <<< "${TOOLS}"
for tool in "${USE_TOOLS[@]}"; do
    [[ -n "${TOOL_BED[$tool]:-}" ]] || { echo "ERROR: unknown tool '${tool}' in TOOLS (known: ${!TOOL_BED[*]})" >&2; exit 1; }
done
if [[ "${CONSENSUS_MODE}" == "strict" && ${#USE_TOOLS[@]} -lt 2 ]]; then
    echo "ERROR: strict mode needs >= 2 tools (TOOLS=${TOOLS})" >&2; exit 1
fi

mkdir -p "${OUTDIR}"

[[ -s "${SAMPLESHEET}" ]] || { echo "ERROR: missing samplesheet: ${SAMPLESHEET}" >&2; exit 1; }

###########
# Sample list -- identical filter to every other step, so ids line up
###########
mapfile -t SAMPLES < <(awk -F',' \
    'NR>1 && $5=="circrnaseq" && $7 ~ /\.f(ast)?q\.gz$/ && $8 ~ /\.f(ast)?q\.gz$/ {print $6}' \
    "${SAMPLESHEET}")
[[ ${#SAMPLES[@]} -gt 0 ]] || { echo "ERROR: no circRNA samples in ${SAMPLESHEET}" >&2; exit 1; }
echo "consensus: ${#SAMPLES[@]} samples, mode=${CONSENSUS_MODE} (>=${MIN_TOOLS} tool/s), tools=${TOOLS}, SLOP=${SLOP}"

###########
# Every listed tool must have a BED for every sample (exists; may be empty)
###########
missing=0
for SM in "${SAMPLES[@]}"; do
    for tool in "${USE_TOOLS[@]}"; do
        f="${TOOL_BED[$tool]//__SM__/${SM}}"
        if [[ ! -f "${f}" ]]; then
            echo "MISSING ${SM}: ${tool} (${f})" >&2
            missing=$((missing + 1))
        fi
    done
done
if [[ ${missing} -gt 0 ]]; then
    echo "ERROR: ${missing} tool BED(s) missing -- finish those caller runs, or drop the tool with TOOLS=..." >&2
    exit 1
fi

###########
# Two-ended anchored grouping (see header). Two modes:
#   sample <slop> <mintools> <out_bed>  < chr start end name reads strand tool
#       -> chr start end chr:start-end max_reads strand n_tools tools_csv
#   cohort <slop> <union_bed> <table> <tools_csv>
#                                       < chr start end name reads strand n_tools tools_csv sample
#       -> union BED6 + cohort tool-support table (same rows, same order)
###########
GROUP_PY='
import bisect
import sys

PRI = ["ciri2", "circexplorer2", "find_circ"]
rank = {t: i for i, t in enumerate(PRI)}

def tool_order(tools):
    return sorted(tools, key=lambda t: (rank.get(t, len(PRI)), t))

def strand_ok(a, b):
    return not (a in "+-" and b in "+-" and a != b)

def group(calls, slop):
    """calls: (chr, start, end, strand, payload). Returns [[members]] in (chr, start) order."""
    calls = sorted(calls, key=lambda c: (c[0], c[1], c[2]))
    out, by_chr = [], {}
    for c in calls:
        chrom, s, e, strand, _ = c
        starts, gs = by_chr.setdefault(chrom, ([], []))
        lo = bisect.bisect_left(starts, s - slop)
        hi = bisect.bisect_right(starts, s + slop)
        best, best_d = None, None
        for i in range(lo, hi):
            a = gs[i][0]
            if abs(a[2] - e) > slop or not strand_ok(strand, a[3]):
                continue
            d = abs(a[1] - s) + abs(a[2] - e)
            if best is None or d < best_d:
                best, best_d = i, d
        if best is None:
            # calls are start-sorted, so appending keeps `starts` sorted
            gs.append([c])
            starts.append(s)
            out.append(gs[-1])
        else:
            gs[best].append(c)
    return out

def write(path, rows):
    with open(path, "w") as f:
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")

mode, slop = sys.argv[1], int(sys.argv[2])
lines = [l.rstrip("\n").split("\t") for l in sys.stdin if l.strip()]

if mode == "sample":
    mintools, out_path = int(sys.argv[3]), sys.argv[4]
    # payload: (reads, tool)
    calls = [(p[0], int(p[1]), int(p[2]), p[5], (int(float(p[4])), p[6])) for p in lines]
    rows = []
    for g in group(calls, slop):
        tools = tool_order({c[4][1] for c in g})
        if len(tools) < mintools:
            continue
        rep = min(g, key=lambda c: rank.get(c[4][1], len(PRI)))   # stable: earliest call of the top tool
        chrom, s, e, strand, _ = rep
        reads = max(c[4][0] for c in g)
        rows.append((chrom, s, e, "%s:%d-%d" % (chrom, s, e), reads, strand, len(tools), ",".join(tools)))
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    write(out_path, rows)

elif mode == "cohort":
    union_path, table_path = sys.argv[3], sys.argv[4]
    use_tools = tool_order(sys.argv[5].split(","))
    # payload: (reads, n_tools, tools set, sample)
    calls = [(p[0], int(p[1]), int(p[2]), p[5],
              (int(float(p[4])), int(p[6]), set(p[7].split(",")), p[8])) for p in lines]
    union, table = [], []
    for g in group(calls, slop):
        # prefer a sample locus CIRI2 supported (its coords), else the first member
        rep = next((c for c in g if "ciri2" in c[4][2]), g[0])
        chrom, s, e, strand, _ = rep
        locus = "%s:%d-%d" % (chrom, s, e)
        samples = {c[4][3] for c in g}
        tools_any = set().union(*(c[4][2] for c in g))
        per_sample_n = {}
        for c in g:   # a sample can have 2 loci in one cohort group; keep its best agreement
            per_sample_n[c[4][3]] = max(per_sample_n.get(c[4][3], 0), c[4][1])
        max_same = max(per_sample_n.values())
        per_tool = [len({c[4][3] for c in g if t in c[4][2]}) for t in use_tools]
        union.append((chrom, s, e, locus, max(c[4][0] for c in g), strand))
        table.append([chrom, s, e, locus, strand, len(samples),
                      ",".join(tool_order(tools_any)), len(tools_any), max_same,
                      "1_tool" if max_same == 1 else "%d_tools" % max_same]
                     + per_tool
                     + [sum(1 for n in per_sample_n.values() if n >= 2)])
    order = sorted(range(len(union)), key=lambda i: (union[i][0], union[i][1], union[i][2]))
    write(union_path, [union[i] for i in order])
    with open(table_path, "w") as f:
        f.write("\t".join(["chr", "start", "end", "locus", "strand", "n_samples",
                           "tools_any_sample", "n_tools_any_sample", "max_tools_same_sample", "tool_support"]
                          + ["%s_samples" % t for t in use_tools]
                          + ["n_samples_multi_tool"]) + "\n")
        for i in order:
            f.write("\t".join(map(str, table[i])) + "\n")
'

###########
# Per-sample consensus
###########
SUMMARY="${OUTDIR}/consensus_summary.tsv"
printf 'sample\tmode\tmin_tools\ttools\tpooled_calls\tconsensus_loci\tloci_1_tool\tloci_2_tools\tloci_3_tools\n' > "${SUMMARY}"

COHORT_TMP="${OUTDIR}/.cohort.tmp"
: > "${COHORT_TMP}"

for SM in "${SAMPLES[@]}"; do
    POOL="${OUTDIR}/.${SM}.pooled.tmp"
    : > "${POOL}"
    for tool in "${USE_TOOLS[@]}"; do
        f="${TOOL_BED[$tool]//__SM__/${SM}}"
        awk -v t="${tool}" 'BEGIN{FS=OFS="\t"} !/^#/ && NF>=6 {print $1,$2,$3,$4,$5,$6,t}' \
            "${f}" >> "${POOL}"
    done

    OUT="${OUTDIR}/${SM}.consensus.bed"
    python3 -c "${GROUP_PY}" sample "${SLOP}" "${MIN_TOOLS}" "${OUT}" < "${POOL}"

    n_pool=$(wc -l < "${POOL}")
    read -r n_cons n1 n2 n3 < <(awk 'BEGIN{FS="\t"} {n++; c[$7]++} END{print n+0, c[1]+0, c[2]+0, c[3]+0}' "${OUT}")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${SM}" "${CONSENSUS_MODE}" "${MIN_TOOLS}" "${TOOLS}" "${n_pool}" "${n_cons}" "${n1}" "${n2}" "${n3}" >> "${SUMMARY}"
    echo "${SM}: ${n_pool} pooled -> ${n_cons} loci (1 tool: ${n1}, 2 tools: ${n2}, 3 tools: ${n3})"

    awk -v sm="${SM}" 'BEGIN{FS=OFS="\t"} {print $0, sm}' "${OUT}" >> "${COHORT_TMP}"
    rm -f "${POOL}"
done

###########
# Cohort union (-> CIRIquant --bed) + tool-support table
###########
UNION_BED="${OUTDIR}/cohort.consensus.union.bed"
TOOLS_TSV="${OUTDIR}/cohort.consensus.tools.tsv"
python3 -c "${GROUP_PY}" cohort "${SLOP}" "${UNION_BED}" "${TOOLS_TSV}" "${TOOLS}" < "${COHORT_TMP}"
rm -f "${COHORT_TMP}"

echo "----"
echo "cohort union: $(wc -l < "${UNION_BED}") loci -> ${UNION_BED}"
awk 'BEGIN{FS="\t"} NR>1 {c[$10]++} END{for (k in c) printf "  %-8s %d\n", k, c[k]}' "${TOOLS_TSV}" | sort
echo "tool table  : ${TOOLS_TSV}"
echo "summary     : ${SUMMARY}"
echo "next        : sbatch run_ciriquant_circRNA_py2.sbatch"
