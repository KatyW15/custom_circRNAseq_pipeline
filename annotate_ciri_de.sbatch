#!/bin/bash
#SBATCH -J annotate_ciri_de
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/annotate_ciri_de_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/annotate_ciri_de_%j.err
#SBATCH -t 00:30:00
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 1
#SBATCH --mem=4GB

# ---------------------------------------------------------------------------
# STEP 7d (annotate DE hits) of the circRNA-seq pipeline -- see
# circRNA_analysis_pipeline_outline.txt, STEP 7 Downstream.
#
# Joins the DE result with (for whichever of these exist per mode):
#   circRNA_de.tsv          CIRI_DE_replicate, STEP 7b (run_ciri_de.sbatch)
#   circRNA_de_edgeR.tsv    standalone edgeR,  STEP 7c (run_edgeR_de.sbatch)
# with:
#   - host gene / circRNA type   circRNA_info.csv (prep_CIRIquant output)
#   - per-group BSJ support      circRNA_bsj.csv + library_info.csv: mean BSJ
#                                reads and number of samples with BSJ > 0, tumor
#                                vs normal. A "significant" locus supported by
#                                a handful of reads in 2 samples is a weak hit.
#   - STEP 6b validation flag    cohort.circRNA_vs_totalRNA.tsv: was this locus
#                                also detected de novo in the non-enriched
#                                total RNA-seq? Independent evidence that it is
#                                a real circle and not an RNase R artifact.
# Runs for both modes (corrected / uncorrected). Each DE file is annotated
# independently, so you can compare hits between 7b and 7c.
#
# Validation matching is by COORDINATES (same chr, compatible strand, start and
# end each within SLOP bp), not by circ_id: the validation file's loci come
# from a cohort-wide merge that includes the total RNA-seq calls, so its
# cluster boundaries need not equal the union BED names CIRIquant used as IDs.
# The flag is cohort-level ("seen in >=1 total RNA-seq sample"); the per-pair
# version is <circ sample>.validation.bed in the validation dir.
#
# Direction: logFC is tumor relative to normal (CIRI_DE.R fits ~subject+treat
# with treat levels C, T), so logFC > 0 = higher in tumor. In the 7b file, DE is
# edgeR's decideTests call: 1 up in tumor, -1 down, 0 not significant (the 7c
# file has no DE column).
#
# Only python3's standard library is used -- no pandas needed.
#
# Input : ${DE_DIR}/<mode>/{circRNA_de.tsv and/or circRNA_de_edgeR.tsv,
#                          circRNA_info.csv, circRNA_bsj.csv, library_info.csv}
#           (circRNA_de.tsv is actually comma-separated: CIRI_DE.R uses write.csv;
#            circRNA_de_edgeR.tsv is tab-separated. Delimiter is auto-detected.)
#         ${VALIDATION_DIR}/cohort.circRNA_vs_totalRNA.tsv   (build_bsj_validation.sbatch)
#           missing -> warns and fills the validation columns with NA
# Output: ${DE_DIR}/<mode>/<de file stem>.annotated.tsv   every tested locus, sorted by p-value
#         ${DE_DIR}/<mode>/<de file stem>.sig.tsv         subset with FDR < ${FDR_CUTOFF}
#           e.g. circRNA_de.annotated.tsv, circRNA_de_edgeR.annotated.tsv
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
ANALYSIS_DIR="/scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis"
DE_DIR="${ANALYSIS_DIR}/ciri_de"
VALIDATION_DIR="${VALIDATION_DIR:-${ANALYSIS_DIR}/validation}"   # from build_bsj_validation.sbatch
SLOP="${SLOP:-5}"                          # bp margin; match build_bsj_validation / build_bsj_consensus
FDR_CUTOFF="${FDR_CUTOFF:-0.05}"

VALIDATION="${VALIDATION_DIR}/cohort.circRNA_vs_totalRNA.tsv"
if [[ ! -s "${VALIDATION}" ]]; then
    echo "WARNING: ${VALIDATION} not found -- validation columns will be NA" >&2
    echo "         (run build_bsj_validation.sbatch, or set VALIDATION_DIR=...)" >&2
fi

###########
# Annotate each mode
###########
python3 - "${DE_DIR}" "${VALIDATION}" "${SLOP}" "${FDR_CUTOFF}" corrected uncorrected <<'PY'
import bisect
import csv
import os
import re
import sys
from collections import defaultdict

de_dir, valid_path, slop, fdr_cutoff = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
modes = sys.argv[5:]

ID_RE = re.compile(r"^(.+):(\d+)[-|](\d+)$")
NA = "NA"


def to_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def fmt(x):
    return NA if x is None else "%.6g" % x


def load_validation(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    by_chr = defaultdict(list)
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            by_chr[r["chr"]].append((
                int(r["start"]), int(r["end"]), r["strand"],
                int(r["n_circseq_samples"]), int(r["n_totalRNA_samples"]), r["validated"],
            ))
    index = {}
    for chrom, rows in by_chr.items():
        rows.sort()
        index[chrom] = ([r[0] for r in rows], rows)
    return index


def match_validation(index, chrom, start, end, strand):
    if index is None or chrom not in index:
        return None
    starts, rows = index[chrom]
    lo = bisect.bisect_left(starts, start - slop)
    hi = bisect.bisect_right(starts, start + slop)
    best, best_d = None, None
    for r in rows[lo:hi]:
        if abs(r[1] - end) > slop:
            continue
        if strand in "+-" and r[2] in "+-" and strand != r[2]:
            continue
        d = abs(r[0] - start) + abs(r[1] - end)
        if best is None or d < best_d:
            best, best_d = r, d
    return best


valid_index = load_validation(valid_path)

HEAD = ["circ_id", "chr", "start", "end", "strand", "circ_type", "gene_id", "gene_name", "gene_type"]
TAIL = [
    "mean_bsj_tumor", "mean_bsj_normal", "n_detected_tumor", "n_detected_normal",
    "validated_in_totalRNA", "n_totalRNA_samples", "n_circseq_samples",
]
DE_FILES = ["circRNA_de.tsv", "circRNA_de_edgeR.tsv"]


def read_table(path):
    """Header + rows; delimiter sniffed (CIRI_DE.R writes CSV, the edgeR script TSV)."""
    with open(path, newline="") as f:
        first = f.readline()
        f.seek(0)
        delim = "\t" if "\t" in first else ","
        rd = csv.reader(f, delimiter=delim)
        header = next(rd)
        return header, list(rd)


for mode in modes:
    mdir = os.path.join(de_dir, mode)
    shared = {k: os.path.join(mdir, v) for k, v in {
        "info": "circRNA_info.csv", "bsj": "circRNA_bsj.csv", "lib": "library_info.csv",
    }.items()}
    de_present = [n for n in DE_FILES if os.path.isfile(os.path.join(mdir, n)) and os.path.getsize(os.path.join(mdir, n)) > 0]
    missing = [p for p in shared.values() if not (os.path.isfile(p) and os.path.getsize(p) > 0)]
    if missing or not de_present:
        what = [os.path.basename(p) for p in missing] + ([] if de_present else ["circRNA_de*.tsv"])
        print("%s: missing %s -- skipping (run build_ciriquant_matrix.sbatch / run_ciri_de.sbatch)"
              % (mode, ", ".join(what)), file=sys.stderr)
        continue

    # sample -> group (T/C)
    with open(shared["lib"], newline="") as f:
        group = {r["Sample"]: r["Group"] for r in csv.DictReader(f)}

    # circ_id -> annotation row
    with open(shared["info"], newline="") as f:
        info = {r["circ_id"]: r for r in csv.DictReader(f)}

    # circ_id -> {"T": [bsj...], "C": [bsj...]}
    bsj = {}
    with open(shared["bsj"], newline="") as f:
        rd = csv.reader(f)
        header = next(rd)
        cols = [(i, group.get(name)) for i, name in enumerate(header) if i > 0]
        for row in rd:
            per = {"T": [], "C": []}
            for i, g in cols:
                if g in per:
                    per[g].append(float(row[i]))
            bsj[row[0]] = per

    for de_name in de_present:
        header, rows = read_table(os.path.join(mdir, de_name))
        stat_cols = header[1:]                      # first column = circ_id / blank row-name column
        if "PValue" not in stat_cols or "FDR" not in stat_cols:
            print("%s/%s: no PValue/FDR column (header: %s) -- skipping" % (mode, de_name, header), file=sys.stderr)
            continue
        cols_out = HEAD + stat_cols + TAIL
        pos = {name: i for i, name in enumerate(header) if i > 0}

        out_rows = []
        for row in rows:
            cid = row[0]
            m = ID_RE.match(cid)
            chrom, start, end = (m.group(1), int(m.group(2)), int(m.group(3))) if m else (NA, None, None)
            i = info.get(cid, {})
            strand = i.get("strand", NA)
            per = bsj.get(cid, {"T": [], "C": []})
            mean = lambda xs: (sum(xs) / len(xs)) if xs else None
            det = lambda xs: sum(1 for x in xs if x > 0)

            v = match_validation(valid_index, chrom, start, end, strand) if m else None
            if valid_index is None:
                vflag, n_r, n_c = NA, NA, NA
            elif v is None:
                # locus not in the validation file at all (e.g. not in that consensus)
                vflag, n_r, n_c = "no_match", NA, NA
            else:
                vflag, n_r, n_c = v[5], str(v[4]), str(v[3])

            out_rows.append(
                [cid, chrom, NA if start is None else str(start), NA if end is None else str(end),
                 strand, i.get("circ_type", NA),
                 i.get("gene_id", NA), i.get("gene_name", NA), i.get("gene_type", NA)]
                + [row[pos[c]] for c in stat_cols]
                + [fmt(mean(per["T"])), fmt(mean(per["C"])), str(det(per["T"])), str(det(per["C"])),
                   vflag, n_r, n_c]
            )

        p_i, fdr_i, val_i = cols_out.index("PValue"), cols_out.index("FDR"), cols_out.index("validated_in_totalRNA")
        out_rows.sort(key=lambda r: (to_float(r[p_i]) is None, to_float(r[p_i]) or 0.0))
        sig = [r for r in out_rows if (to_float(r[fdr_i]) is not None and to_float(r[fdr_i]) < fdr_cutoff)]

        stem = de_name[:-len(".tsv")]

        def write(path, rows_):
            with open(path, "w", newline="") as out:
                w = csv.writer(out, delimiter="\t", lineterminator="\n")
                w.writerow(cols_out)
                w.writerows(rows_)

        write(os.path.join(mdir, stem + ".annotated.tsv"), out_rows)
        write(os.path.join(mdir, stem + ".sig.tsv"), sig)

        n_val = sum(1 for r in sig if r[val_i] == "yes")
        msg = "%s/%s: %d loci tested; %d with FDR<%g" % (mode, de_name, len(out_rows), len(sig), fdr_cutoff)
        lfc_i = cols_out.index("logFC") if "logFC" in cols_out else None
        if lfc_i is not None:
            n_up = sum(1 for r in sig if (to_float(r[lfc_i]) or 0) > 0)
            msg += " (%d up in tumor, %d down)" % (n_up, len(sig) - n_up)
        msg += "; %d of those validated in total RNA-seq" % n_val
        print(msg)
        print("%s/%s: -> %s.annotated.tsv, %s.sig.tsv" % (mode, de_name, stem, stem))
PY
