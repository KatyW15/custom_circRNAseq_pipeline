# Methods (draft)

<!-- Bracketed items [ ] need filling in: sample numbers, unpinned software versions, and wet-lab details. -->

## circRNA sequencing data processing and analysis

### Study design and libraries

Paired tumor and adjacent normal tissue from [N] patients with head and neck squamous cell carcinoma (HNSCC) were analyzed. For each sample, two libraries were sequenced (paired-end): (i) a circRNA-enriched library made from ribosomal-RNA-depleted total RNA treated with RNase R (circRNA-seq), and (ii) a matched ribosomal-RNA-depleted total RNA library without RNase R treatment (total RNA-seq) [library kit, sequencing platform, read length]. Analyses were performed with a custom pipeline of SLURM batch scripts run on the [University of Colorado Boulder Alpine] high-performance computing cluster. The workflow was modeled on nf-core/circrna (https://nf-co.re/circrna). All reads were aligned to the GRCh38 primary assembly (GENCODE distribution) and annotated with GENCODE release 50. BWA, HISAT2 and samtools faidx indexes were built once from this reference and used for all steps.

### Library strandedness

Strandedness was determined empirically. 2 × 10⁶ read pairs were subsampled from a representative sample of each library batch with seqtk (seed 100), aligned with HISAT2, and assessed with RSeQC infer_experiment.py against a GENCODE v50 BED12 annotation generated with the UCSC gtfToGenePred and genePredToBed utilities. Libraries were reverse-stranded (fr-firststrand; 0.83 of informative reads consistent with reverse orientation, 0.02 forward, 0.15 undetermined). Accordingly, all CIRIquant analyses used `--library-type 2`.

### Read quality control and trimming

Raw read quality was assessed with FastQC [version], and reports were aggregated with MultiQC [version]. As expected for RNase R–treated libraries, uneven per-base coverage and high duplication levels were seen, so reads were not deduplicated. Adapters and low-quality bases were removed with fastp [version] in paired-end mode with these settings: automatic adapter detection by read overlap (`--detect_adapter_for_pe`); a per-read quality filter discarding reads with more than 30% of bases below Phred 20 (`-q 20 -u 30`); 3′ sliding-window trimming (window size 4, mean quality 20); and a minimum post-trimming read length of 50 bp, so that reads spanning a back-splice junction (BSJ) kept enough anchor sequence on both sides.

### Alignment and back-splice junction detection

Trimmed reads were aligned to GRCh38 with BWA-MEM (v0.7.17) using a reduced minimum alignment score (`-T 19`) to increase sensitivity for chimeric, back-spliced reads. Alignments were kept as unsorted SAM files to preserve the read-name ordering and supplementary-alignment (SA) tags that CIRI2 requires. CircRNAs were identified with CIRI2 [version] using the GENCODE v50 annotation, and BSJs supported by at least two junction reads were retained.

Per-sample BSJ calls were converted to BED6 (0-based start coordinates) and merged into a consensus set. Calls were merged across samples by stranded single-linkage clustering, in which two BSJs were treated as the same locus when they were on the same chromosome and strand and both the start and end coordinates fell within ±5 bp. The pipeline supports a multi-caller consensus (CIRI2, CIRCexplorer2 and find_circ, retaining BSJs detected by at least two tools), following current best-practice recommendations [Vromman et al., 2023; Lindner et al., 2026]. In the present analysis, however, only CIRI2 was used, so all CIRI2 BSJs with at least 2 reads were retained (minimum tools = 1). The per-sample consensus calls were then combined into a cohort-wide union BED file of candidate circRNA loci.

### circRNA quantification

circRNAs were quantified with CIRIquant v1.1.3 (Python 2.7, installed following the developers' CIRI-cookbook instructions with the pinned dependencies pysam 0.15.2, numpy 1.16.4, scipy 1.2.2 and scikit-learn 0.20.3). CIRIquant was used with BWA 0.7.17, HISAT2 2.2.0, StringTie 2.1.1 and samtools 1.6. For each circRNA-seq sample, CIRIquant was run in prior-guided mode on the cohort consensus loci (`--bed`). In this mode, CIRIquant estimates linear transcript expression with HISAT2 and StringTie, then realigns reads to pseudo-circular reference sequences to quantify BSJ reads, forward-splice-junction reads, junction ratios and BSJ counts per million mapped reads (CPM).

### RNase R enrichment correction

RNase R treatment enriches circRNAs but degrades linear RNA, which distorts expression estimates. CIRIquant's RNase R correction (`--RNaseR`) was therefore applied. For each sample, CIRIquant was run on the matched total RNA-seq library (trimmed and processed as above, `--library-type 2`), with the CIRIquant output from the corresponding circRNA-seq library as the RNase R–treated reference. CIRIquant fits a Gaussian mixture model to per-circRNA enrichment ratios to estimate RNase R treatment efficiency, and it reports enrichment-corrected expression values. The total RNA-seq libraries came from a separate library preparation batch rather than dedicated mock-treated aliquots, so batch effects may be partly absorbed into the efficiency estimate. Corrected values were used for the primary analyses. Uncorrected circRNA-seq quantifications were kept for sensitivity analyses.

### Orthogonal validation in non-enriched RNA-seq

To flag possible RNase R–associated artifacts (for example, from rolling-circle amplification or template switching), the total RNA-seq libraries were processed independently through the same trimming, BWA-MEM (`-T 19`) and CIRI2 (at least 2 BSJ reads) workflow. Alignment statistics were summarized with samtools flagstat. Using the same stranded ±5 bp matching rule, consensus circRNAs from each circRNA-seq sample were compared with the CIRI2 calls from the matched total RNA-seq library. circRNAs that were also detected in the non-enriched data were flagged as validated, and validation rates were summarized per sample pair and across the cohort.

### Differential expression analysis

Per-sample CIRIquant outputs were combined into circRNA BSJ count, expression and junction-ratio matrices with prep_CIRIquant. Gene-level count matrices were generated with StringTie prepDE.py. Matrices were built separately for the RNase R–corrected (primary) and uncorrected (sensitivity) quantifications. Differential circRNA expression between tumor and normal tissue was tested with CIRIquant's CIRI_DE_replicate, which uses edgeR [version] with a paired design that blocks on patient. As a complementary analysis, edgeR was also applied directly to the BSJ count matrix with a paired design (`~ patient + tissue`). Library sizes for this analysis were set to the total number of mapped reads, instead of TMM normalization of the sparse BSJ matrix. Dispersions were estimated with robust empirical Bayes moderation (`estimateDisp`, robust = TRUE), and tumor-versus-normal effects were tested with quasi-likelihood F-tests (`glmQLFit`/`glmQLFTest`). P-values were adjusted with the Benjamini–Hochberg method, and circRNAs with FDR < 0.05 were considered significant. Differentially expressed circRNAs were annotated with host gene, circRNA type, per-group BSJ support (mean BSJ count and the number of samples with at least 1 BSJ read in each group) and their validation status in the total RNA-seq data.

### Per-patient descriptive comparison

For each patient with both tumor and normal samples, BSJ counts and CPM were compared descriptively, with no statistical testing because a single pair has no within-group variance. A locus was considered detected in a sample if it had at least 2 BSJ reads. Each locus was classified as tumor-only, normal-only, detected in both, or below threshold. For loci detected in both tissues, a log2 tumor/normal ratio of CPM was calculated with a pseudocount of 0.5 reads, and |log2 ratio| ≥ 1 was used to call higher expression in tumor or in normal. For each locus, the number of patients showing the same direction of change was also tallied.

### Software and code availability

Software was managed with conda (Miniforge) environments. Exact package versions and environment specifications, together with all analysis scripts, are available at [repository URL] under the MIT license.

### References to cite

- Gao Y, Wang J, Zhao F. CIRI: an efficient and unbiased algorithm for de novo circular RNA identification. *Genome Biol.* 2015. / Gao Y, Zhang J, Zhao F. Circular RNA identification based on multiple seed matching (CIRI2). *Brief Bioinform.* 2018.
- Zhang J, Chen S, Yang J, Zhao F. Accurate quantification of circular RNAs identifies extensive circular isoform switching events (CIRIquant). *Nat Commun.* 2020.
- Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv* 2013.
- Kim D, et al. Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nat Biotechnol.* 2019.
- Pertea M, et al. StringTie enables improved reconstruction of a transcriptome from RNA-seq reads. *Nat Biotechnol.* 2015.
- Chen S, et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics.* 2018.
- Andrews S. FastQC. 2010. / Ewels P, et al. MultiQC. *Bioinformatics.* 2016.
- Wang L, et al. RSeQC: quality control of RNA-seq experiments. *Bioinformatics.* 2012.
- Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience.* 2021.
- Robinson MD, McCarthy DJ, Smyth GK. edgeR. *Bioinformatics.* 2010; Chen Y, et al. edgeR v4. *Nucleic Acids Res.* 2025.
- Frankish A, et al. GENCODE. *Nucleic Acids Res.* (cite the release-appropriate GENCODE paper).
- Vromman M, et al. Large-scale benchmarking of circRNA detection tools reveals large differences in sensitivity but not in precision. *Nat Methods.* 2023.
- Lindner et al. 2026. *Mol Biol Rep.* (doi:10.1007/s11033-026-12267-y).
- Ewels PA, et al. The nf-core framework. *Nat Biotechnol.* 2020.
