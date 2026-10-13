#!/bin/bash
# ---------------------------------------------------------------------------
# Patch a CIRIquant bug hit by run_ciri_de.sbatch (STEP 7b), in the bundled R
# script libs/CIRI_DE.R this time -- not Python, and not the retired bioconda
# `ciriquant` env's five patches (see software_requirements.md "Retired:
# ciriquant"). Root cause is the same *shape* of problem though: CIRIquant's
# bundled code was written against old package versions, and this pipeline
# deliberately installs modern ones (see run_ciri_de.sbatch's header on why
# `ciriDE`'s edgeR is left unpinned).
#
# CIRI_DE.R calls decideTestsDGE(circ_lrt) / decideTestsDGE(gene_lrt) to get
# per-locus/per-gene up/down/not-DE calls. decideTestsDGE was deprecated by
# Bioconductor years ago and has since been removed entirely in favor of the
# generic decideTests() (originally from limma; edgeR registers S3 methods
# for its DGELRT objects). A modern edgeR -- exactly what `ciriDE` installs,
# on purpose -- doesn't have decideTestsDGE at all, so CIRI_DE_replicate dies
# late, after the full edgeR fit:
#     Error in decideTestsDGE(circ_lrt) :
#       could not find function "decideTestsDGE"
#
# Fix: rename both call sites to decideTests(), and add an explicit
# library(limma) so the generic is in scope regardless of whether edgeR
# re-exports it in a given version (limma is already installed alongside
# edgeR in the ciriDE env, so this costs nothing). decideTests()'s defaults
# (adjust.method="BH", p.value=0.05, lfc=0) match decideTestsDGE()'s, so the
# calls are a straight drop-in -- no other line needs to change.
#
# Run interactively on a login node (no sbatch needed):
#     bash patch_ciriquant_decideTestsDGE.sh
#
# Idempotent -- safe to run again; it detects an already-patched file and
# does nothing. Keeps a one-time backup as CIRI_DE.R.bak.
#
# NOTE: this patches a file inside the `CIRIquant_github_env` conda env's
# site-packages. If that env is ever deleted and recreated, re-run this
# script.
# ---------------------------------------------------------------------------

set -uo pipefail

module purge 2>/dev/null || true
module load miniforge 2>/dev/null || true
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh"
# set +u around activation only: this env's compiler-toolchain packages
# (activate.d hooks referencing unset vars like $ADDR2LINE) are fatal under
# our set -u. Not a problem with the env; see run_ciriquant_circRNA_py2.sbatch.
set +u
conda activate CIRIquant_github_env
set -u

echo "==> conda env : ${CONDA_DEFAULT_ENV:-<none>}"

###########
# Locate the installed libs/CIRI_DE.R (ask Python directly -- robust to
# whatever the actual env path turns out to be). It sits one level above the
# CIRIquant package dir, per CIRIquant/replicate.py's own lib_path logic.
###########
CIRI_DE_R="$(python -c 'import CIRIquant, os; print(os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(CIRIquant.__file__))), "libs", "CIRI_DE.R"))' 2>/dev/null || true)"

if [[ -z "${CIRI_DE_R}" || ! -f "${CIRI_DE_R}" ]]; then
    echo "ERROR: could not locate libs/CIRI_DE.R -- is 'CIRIquant_github_env' active and CIRIquant installed?" >&2
    exit 1
fi
echo "==> CIRI_DE.R : ${CIRI_DE_R}"
echo "-------------------------------------------------------------"

###########
# Patch (idempotent): decideTestsDGE -> decideTests, plus an explicit
# library(limma) so the generic is guaranteed to be in scope.
###########
python - "${CIRI_DE_R}" <<'PY'
import shutil
import sys

path = sys.argv[1]
with open(path) as f:
    src = f.read()

MARKER = "library(limma)"
if MARKER in src and "decideTestsDGE" not in src:
    print("RESULT: already patched, no change")
    sys.exit(0)

if "decideTestsDGE" not in src:
    print("ERROR: expected 'decideTestsDGE' not found in %s -- CIRIquant "
          "version may differ from the one this patch targets. Inspect the "
          "traceback / file by hand." % path)
    sys.exit(1)

backup = path + ".bak"
shutil.copyfile(path, backup)

src = src.replace("decideTestsDGE", "decideTests")

anchor = "suppressPackageStartupMessages(library(edgeR))"
if anchor not in src:
    print("ERROR: expected anchor line '%s' not found in %s -- inspect the "
          "file by hand to add library(limma) manually." % (anchor, path))
    sys.exit(1)
src = src.replace(
    anchor,
    anchor + "\nsuppressPackageStartupMessages(library(limma))",
    1,
)

with open(path, "w") as f:
    f.write(src)

print("RESULT: patched %s" % path)
print("        backup  %s" % backup)
PY

echo
echo "Re-submit the job that hit the decideTestsDGE error:"
echo "    sbatch run_ciri_de.sbatch"
