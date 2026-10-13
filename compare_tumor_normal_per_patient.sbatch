#!/bin/bash
#SBATCH -J circ_per_patient
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH -o /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/circ_per_patient_%j.out
#SBATCH -e /scratch/alpine/$USER/HNSCC_analysis/my_circRNAseq_analysis/slurm_out/circ_per_patient_%j.err
#SBATCH -t 00:30:00
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 1
#SBATCH --mem=4GB

# ---------------------------------------------------------------------------
# STEP 7e (per-patient tumor vs normal, descriptive) of the circRNA-seq
# pipeline -- see circRNA_analysis_pipeline_outline.txt, STEP 7 Downstream.
#
# For each patient with BOTH a tumor and a normal sample, compare the two
# directly. NO significance testing: with one tumor and one normal there is no
# within-group variance to test against, so this is a descriptive view (counts,
# CPM, log2 ratio, presence/absence), not DE. Use the cohort-level paired
# model (run_ciri_de.sbatch / run_edgeR_de.sbatch) for statistics.
#
# Per locus, per patient (loci with zero BSJ reads in both samples are dropped):
#   bsj_tumor / bsj_normal   raw BSJ read counts (prep_CIRIquant circRNA_bsj.csv)
#   cpm_tumor / cpm_normal   BSJ reads per million MAPPED reads (library_info.csv
#                            "Mapped" column, the same library size the standalone
#                            edgeR script uses)
#   log2_T_over_N            log2( ((T+PSEUDO)/mappedT) / ((N+PSEUDO)/mappedN) ),
#                            PSEUDO reads added so 0 counts don't blow up. > 0 =
#                            higher in tumor. Noisy at low counts -- read it
#                            together with the raw counts.
#   category                 with "detected" = BSJ >= MIN_BSJ reads:
#                              tumor_only     tumor detected, normal exactly 0
#                              normal_only    normal detected, tumor exactly 0
#                              both           detected in both
#                              sub_threshold  anything else with reads (e.g. 1 read)
#   host gene, circ type, and the STEP 6b validation flag (coordinate match,
#   +/- SLOP bp, cohort-level) as in annotate_ciri_de.sbatch.
#
# Caveat: these are RNase R-treated libraries (STEP 5, "uncorrected"). Absolute
# levels are enrichment-scaled, but tumor and normal went through the same
# protocol, so RELATIVE differences within a patient are meaningful. A locus
# seen in one sample and absent in the other can also just be a depth/sampling
# effect at 1-3 reads -- hence MIN_BSJ and the sub_threshold bucket.
#
# Default mode is "uncorrected" (all consensus loci). The "corrected" matrix has
# very few loci; run with MODES="corrected uncorrected" to do both.
#
# Only python3's standard library is used -- no pandas needed.
#
# Input : ${DE_DIR}/<mode>/{circRNA_bsj.csv, library_info.csv, circRNA_info.csv}
#           (library_info.csv must have Subject = patient_id, from
#            build_ciriquant_matrix.sbatch; patients missing a tumor or normal
#            sample are skipped and logged)
#         ${VALIDATION_DIR}/cohort.circRNA_vs_totalRNA.tsv   (missing -> NA columns)
# Output: ${DE_DIR}/<mode>/per_patient/<patient>.tumor_vs_normal.tsv
#                one per patient, sorted: tumor_only, normal_only, both,
#                sub_threshold; within a category by read support / |log2|
#         ${DE_DIR}/<mode>/per_patient_summary.tsv
#                per patient: mapped reads, loci detected in each sample, and
#                counts per category
#         ${DE_DIR}/<mode>/per_patient_recurrence.tsv
#                per locus across patients: in how many patients it is higher in
#                tumor (tumor_only, or both with log2 >= LOG2_CUTOFF) vs higher in
#                normal, plus which patients. Recurrence across patients is much
#                stronger evidence than any single pair.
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
SLOP="${SLOP:-5}"                    # bp margin for the validation match
MIN_BSJ="${MIN_BSJ:-2}"              # reads needed to call a locus "detected" in a sample
PSEUDO="${PSEUDO:-0.5}"              # pseudo-reads for the log2 ratio
LOG2_CUTOFF="${LOG2_CUTOFF:-1}"      # |log2 T/N| for "higher in tumor/normal" among 'both'
MODES="${MODES:-uncorrected}"

VALIDATION="${VALIDATION_DIR}/cohort.circRNA_vs_totalRNA.tsv"
if [[ ! -s "${VALIDATION}" ]]; then
    echo "WARNING: ${VALIDATION} not found -- validation columns will be NA" >&2
    echo "         (run build_bsj_validation.sbatch, or set VALIDATION_DIR=...)" >&2
fi

###########
# Per-patient comparison
###########
# shellcheck disable=SC2086
python3 - "${DE_DIR}" "${VALIDATION}" "${SLOP}" "${MIN_BSJ}" "${PSEUDO}" "${LOG2_CUTOFF}" ${MODES} <<'PY'
import bisect
import csv
import math
import os
import re
import sys
from collections import defaultdict

de_dir, valid_path = sys.argv[1], sys.argv[2]
slop, min_bsj, pseudo, log2_cutoff = int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
modes = sys.argv[7:]

ID_RE = re.compile(r"^(.+):(\d+)[-|](\d+)$")
NA = "NA"
CAT_RANK = {"tumor_only": 0, "normal_only": 1, "both": 2, "sub_threshold": 3}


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


def category(t, n):
    if t >= min_bsj and n == 0:
        return "tumor_only"
    if n >= min_bsj and t == 0:
        return "normal_only"
    if t >= min_bsj and n >= min_bsj:
        return "both"
    return "sub_threshold"


valid_index = load_validation(valid_path)

PER_COLS = [
    "circ_id", "chr", "start", "end", "strand", "circ_type", "gene_id", "gene_name", "gene_type",
    "bsj_tumor", "bsj_normal", "cpm_tumor", "cpm_normal", "log2_T_over_N", "category",
    "validated_in_totalRNA", "n_totalRNA_samples",
]

for mode in modes:
    mdir = os.path.join(de_dir, mode)
    paths = {k: os.path.join(mdir, v) for k, v in {
        "bsj": "circRNA_bsj.csv", "lib": "library_info.csv", "info": "circRNA_info.csv",
    }.items()}
    missing = [p for p in paths.values() if not (os.path.isfile(p) and os.path.getsize(p) > 0)]
    if missing:
        print("%s: missing %s -- skipping (run build_ciriquant_matrix.sbatch)"
              % (mode, ", ".join(os.path.basename(p) for p in missing)), file=sys.stderr)
        continue

    # library info -> per-sample mapped reads, and patient -> {"T": sample, "C": sample}
    with open(paths["lib"], newline="") as f:
        lib_rows = list(csv.DictReader(f))
    if not lib_rows or "Subject" not in lib_rows[0]:
        print("%s: library_info.csv has no Subject column -- cannot pair tumor/normal" % mode, file=sys.stderr)
        continue
    mapped = {r["Sample"]: float(r["Mapped"]) for r in lib_rows}
    pairs = defaultdict(dict)
    for r in lib_rows:
        pairs[r["Subject"]][r["Group"]] = r["Sample"]
    complete = {p: s for p, s in pairs.items() if "T" in s and "C" in s}
    for p in sorted(set(pairs) - set(complete)):
        print("%s: patient %s lacks a tumor or normal sample -- skipped" % (mode, p), file=sys.stderr)
    if not complete:
        print("%s: no patient has both tumor and normal -- nothing to do" % mode, file=sys.stderr)
        continue

    with open(paths["info"], newline="") as f:
        info = {r["circ_id"]: r for r in csv.DictReader(f)}

    with open(paths["bsj"], newline="") as f:
        rd = csv.reader(f)
        header = next(rd)
        col = {name: i for i, name in enumerate(header) if i > 0}
        bsj = {row[0]: row for row in rd}

    out_dir = os.path.join(mdir, "per_patient")
    os.makedirs(out_dir, exist_ok=True)

    summary = []
    # circ_id -> recurrence accumulators
    rec = defaultdict(lambda: {"tumor_only": [], "normal_only": [], "both": [],
                               "hi_tumor": [], "hi_normal": [], "paired_seen": 0})

    for patient in sorted(complete):
        st, sn = complete[patient]["T"], complete[patient]["C"]
        if st not in col or sn not in col:
            print("%s: patient %s samples missing from circRNA_bsj.csv -- skipped" % (mode, patient), file=sys.stderr)
            continue
        lt, ln = mapped[st], mapped[sn]
        rows, cats = [], defaultdict(int)
        det_t = det_n = 0
        for cid, row in bsj.items():
            t, n = float(row[col[st]]), float(row[col[sn]])
            if t == 0 and n == 0:
                continue
            if t >= min_bsj:
                det_t += 1
            if n >= min_bsj:
                det_n += 1
            cat = category(t, n)
            cats[cat] += 1
            l2 = math.log2(((t + pseudo) / lt) / ((n + pseudo) / ln))
            m = ID_RE.match(cid)
            chrom, start, end = (m.group(1), int(m.group(2)), int(m.group(3))) if m else (NA, None, None)
            i = info.get(cid, {})
            strand = i.get("strand", NA)
            v = match_validation(valid_index, chrom, start, end, strand) if m else None
            if valid_index is None:
                vflag, n_r = NA, NA
            elif v is None:
                vflag, n_r = "no_match", NA
            else:
                vflag, n_r = v[5], str(v[4])
            score = abs(l2) if cat == "both" else max(t, n)
            rows.append((CAT_RANK[cat], -score, [
                cid, chrom, NA if start is None else str(start), NA if end is None else str(end),
                strand, i.get("circ_type", NA), i.get("gene_id", NA), i.get("gene_name", NA), i.get("gene_type", NA),
                fmt(t), fmt(n), fmt(t * 1e6 / lt), fmt(n * 1e6 / ln), fmt(l2), cat, vflag, n_r,
            ]))

            r = rec[cid]
            r["paired_seen"] += 1
            if cat == "tumor_only":
                r["tumor_only"].append(patient)
                r["hi_tumor"].append(patient)
            elif cat == "normal_only":
                r["normal_only"].append(patient)
                r["hi_normal"].append(patient)
            elif cat == "both":
                r["both"].append(patient)
                if l2 >= log2_cutoff:
                    r["hi_tumor"].append(patient)
                elif l2 <= -log2_cutoff:
                    r["hi_normal"].append(patient)

        rows.sort(key=lambda x: (x[0], x[1]))
        with open(os.path.join(out_dir, patient + ".tumor_vs_normal.tsv"), "w", newline="") as out:
            w = csv.writer(out, delimiter="\t", lineterminator="\n")
            w.writerow(PER_COLS)
            w.writerows(x[2] for x in rows)
        summary.append([patient, fmt(lt), fmt(ln), str(det_t), str(det_n),
                        str(cats["both"]), str(cats["tumor_only"]), str(cats["normal_only"]),
                        str(cats["sub_threshold"])])

    with open(os.path.join(mdir, "per_patient_summary.tsv"), "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["patient", "mapped_reads_tumor", "mapped_reads_normal",
                    "n_detected_tumor", "n_detected_normal", "n_both", "n_tumor_only",
                    "n_normal_only", "n_sub_threshold"])
        w.writerows(summary)

    rec_cols = ["circ_id", "chr", "start", "end", "strand", "circ_type", "gene_id", "gene_name", "gene_type",
                "n_patients_with_reads", "n_higher_in_tumor", "n_higher_in_normal",
                "n_tumor_only", "n_normal_only", "n_both",
                "validated_in_totalRNA", "n_totalRNA_samples",
                "patients_higher_in_tumor", "patients_higher_in_normal"]
    rec_rows = []
    for cid, r in rec.items():
        m = ID_RE.match(cid)
        chrom, start, end = (m.group(1), int(m.group(2)), int(m.group(3))) if m else (NA, None, None)
        i = info.get(cid, {})
        strand = i.get("strand", NA)
        v = match_validation(valid_index, chrom, start, end, strand) if m else None
        if valid_index is None:
            vflag, n_r = NA, NA
        elif v is None:
            vflag, n_r = "no_match", NA
        else:
            vflag, n_r = v[5], str(v[4])
        rec_rows.append((max(len(r["hi_tumor"]), len(r["hi_normal"])), r["paired_seen"], [
            cid, chrom, NA if start is None else str(start), NA if end is None else str(end),
            strand, i.get("circ_type", NA), i.get("gene_id", NA), i.get("gene_name", NA), i.get("gene_type", NA),
            str(r["paired_seen"]), str(len(r["hi_tumor"])), str(len(r["hi_normal"])),
            str(len(r["tumor_only"])), str(len(r["normal_only"])), str(len(r["both"])),
            vflag, n_r, ",".join(r["hi_tumor"]) or NA, ",".join(r["hi_normal"]) or NA,
        ]))
    rec_rows.sort(key=lambda x: (-x[0], -x[1]))
    with open(os.path.join(mdir, "per_patient_recurrence.tsv"), "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(rec_cols)
        w.writerows(x[2] for x in rec_rows)

    tot = defaultdict(int)
    for s in summary:
        tot["both"] += int(s[5]); tot["t"] += int(s[6]); tot["n"] += int(s[7])
    print("%s: %d patients with a tumor/normal pair -> %s/*.tumor_vs_normal.tsv" % (mode, len(summary), out_dir))
    print("%s: summed over patients: %d tumor_only, %d normal_only, %d both loci-calls (MIN_BSJ=%g)"
          % (mode, tot["t"], tot["n"], tot["both"], min_bsj))
    print("%s: -> per_patient_summary.tsv, per_patient_recurrence.tsv" % mode)
PY
