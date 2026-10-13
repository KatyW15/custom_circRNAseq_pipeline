#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Standalone edgeR test on circRNA BSJ counts -- alternative to CIRI_DE_replicate
# (run_ciri_de.sbatch), STEP 7 of the circRNA-seq pipeline. See
# circRNA_analysis_pipeline_outline.txt, STEP 7 Downstream.
#
# Differs from CIRI_DE_replicate (CIRIquant/replicate.py -> libs/CIRI_DE.R) in
# one deliberate way: it tests BSJ counts directly, with NO host-gene term in
# the model, so a circRNA can be called differential purely from its own BSJ
# counts -- CIRI_DE_replicate instead borrows the gene-level DGEList's
# lib.size/norm.factors and (in --gene mode) is only meant to flag a circRNA
# beyond what its host gene predicts. Run both and compare; a locus significant
# in this script but not in CIRI_DE_replicate's output is a candidate whose
# apparent change may just be tracking its host gene.
#
# Normalization: library size = total MAPPED reads per sample (library_info.csv
# "Mapped" column, from prep_CIRIquant), NOT colSums() of the BSJ matrix and NOT
# calcNormFactors() run on the BSJ matrix itself. BSJ counts are overwhelmingly
# zero/near-zero per locus (this is why CIRI_DE.R borrows gene-level norm
# factors instead of computing its own) -- TMM fit directly to that matrix is
# unstable and can be dominated by a handful of high-count loci. Using mapped-
# read depth as a fixed offset avoids that without requiring a gene matrix.
#
# Design: paired tumor(T)/normal(C) via the Subject column emitted by
# prep_CIRIquant when sample.lst carries a 4th (patient_id) column --
# build_ciriquant_matrix.sbatch always writes one, so paired mode is expected
# here. Uses glmQLFit/glmQLFTest (quasi-likelihood F-test), edgeR's current
# recommendation for bulk data with few replicates -- CIRI_DE.R itself still
# uses the older glmFit/glmLRT.
#
# Input : library_info.csv, circRNA_bsj.csv   (both from build_ciriquant_matrix.sbatch,
#         run that first -- same files CIRI_DE_replicate consumes, no separate prep needed)
# Output: circRNA_de_edgeR.tsv   per-locus logFC, F, p-value, FDR (topTags table)
# -----------------------------------------------------------------------------

suppressMessages(library(optparse))
suppressMessages(library(edgeR))

option_list <- list(
    make_option("--lib", type = "character", help = "library_info.csv (from prep_CIRIquant)"),
    make_option("--bsj", type = "character", help = "circRNA_bsj.csv (from prep_CIRIquant)"),
    make_option("--out", type = "character", help = "output path for circRNA_de_edgeR.tsv")
)
opt <- parse_args(OptionParser(option_list = option_list))
stopifnot(!is.null(opt$lib), !is.null(opt$bsj), !is.null(opt$out))

lib_mtx <- read.csv(opt$lib, row.names = 1)
bsj_mtx <- read.csv(opt$bsj, row.names = 1, check.names = FALSE)

stopifnot("Group" %in% colnames(lib_mtx))
missing_samples <- setdiff(colnames(bsj_mtx), rownames(lib_mtx))
if (length(missing_samples) > 0) {
    stop("samples in circRNA_bsj.csv not found in library_info.csv: ",
         paste(missing_samples, collapse = ", "))
}
lib_mtx <- lib_mtx[colnames(bsj_mtx), , drop = FALSE]   # align order to bsj_mtx columns

group <- factor(lib_mtx$Group, levels = c("C", "T"))    # C = normal (baseline), T = tumor
if (anyNA(group)) stop("Group column has values other than C/T")

# drop loci with zero BSJ reads in every sample of this matrix (nothing to test)
bsj_mtx <- bsj_mtx[rowSums(bsj_mtx) > 0, , drop = FALSE]

dge <- DGEList(counts = bsj_mtx, group = group, lib.size = lib_mtx$Mapped)

if ("Subject" %in% colnames(lib_mtx)) {
    subject <- factor(lib_mtx$Subject)
    design <- model.matrix(~subject + group)
    cat("paired design: ~subject + group (", nlevels(subject), "subjects )\n")
} else {
    design <- model.matrix(~group)
    cat("unpaired design: ~group\n")
}

dge <- estimateDisp(dge, design, robust = TRUE)
fit <- glmQLFit(dge, design)
qlf <- glmQLFTest(fit, coef = "groupT")

res <- topTags(qlf, n = Inf, sort.by = "PValue")$table
res <- cbind(circ_id = rownames(res), res)

write.table(res, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(res), "circRNA loci tested ->", opt$out, "\n")
cat(sprintf("  %d loci at FDR < 0.05\n", sum(res$FDR < 0.05)))
