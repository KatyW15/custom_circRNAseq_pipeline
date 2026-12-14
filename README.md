# custom_circRNAseq_pipeline

A hand-built circRNA-seq analysis pipeline (**CIRI2 + CIRIquant**) for HNSCC
tumor/normal samples: RNase R–treated, ribo-depleted total RNA, paired-end.
It is a set of SLURM (`sbatch`) scripts for a HPC cluster (developed on CU
Boulder's Alpine), plus a written protocol. Modeled after
[nf-core/circrna](https://nf-co.re/circrna).

> **Note:** these scripts are shared as a reference/template. Cluster paths have
> been replaced with `$USER` and emails with `YOUR_EMAIL@example.com` — see
> [Before you run](#before-you-run). No sequencing data or patient information is
> included.

## Approach

Best practice for circRNA bioinformatic identification includes using the consensus of multiple circRNA identification tools for robust analysis and to decrease false positives. This pipeline is designed to use three tools (CIRI2, CIRCexplorer2 and find_circ) to identify circRNAs and feed their outputs to CIRIquant and CIRI_DE for quantification and differential expression analysis. See published literature: [Lindner et al. 2026](https://link.springer.com/article/10.1007/s11033-026-12267-y) and [Vromman et al. 2023](https://www.nature.com/articles/s41592-023-01944-6).

### CURRENT STATUS: ONLY CIRI2 IS BUILT INTO THE PIPELINE! 

There are placeholders for the other callers. Pipeline is functional in the current state but not as robust as if it used all three callers. CIRCexplorer2 and find_circ callers are outlined but not yet implemented here.

## Pipeline steps

| Step | Purpose | Script |
|------|---------|--------|
| 0 | Strandedness check (once, one sample): HISAT2 + RSeQC `infer_experiment.py`. Result for this dataset: **reverse → `--library-type 2`** | [run_infer_strandedness_test.sbatch](run_infer_strandedness_test.sbatch) |
| 1 | Raw-read QC: FastQC (+ optional MultiQC) | [run_fastqc_circRNA.sbatch](run_fastqc_circRNA.sbatch) |
| 2 | Adapter + light quality trim: fastp, paired-end, min length 50 bp | [run_fastp_circRNA.sbatch](run_fastp_circRNA.sbatch) |
| 3 | Map with BWA-MEM (`-T 19`, **unsorted SAM** — CIRI2 needs name order + SA tags) | [run_bwa_index.sbatch](run_bwa_index.sbatch), [run_bwa_circRNA.sbatch](run_bwa_circRNA.sbatch) |
| 4 | BSJ detection with CIRI2 from the BWA SAM; first-pass filter `#junction_reads >= 2`; emit BED of loci | [run_ciri2_circRNA.sbatch](run_ciri2_circRNA.sbatch) |
| 4b | Locate `CIRI2.pl` before submitting step 4 | [check_ciri2.sh](check_ciri2.sh) |
| 4c | Consensus BSJ set: merge per-tool BEDs, tag `n_tools`, keep ≥`MIN_TOOLS`; build cohort union BED. **CIRI2-only for now** (`MIN_TOOLS=1`); set `MIN_TOOLS=2` when CIRCexplorer2 / find_circ are added | [build_bsj_consensus.sbatch](build_bsj_consensus.sbatch) |
| 5 | Quantification: CIRIquant (HISAT2 + StringTie linear model, pseudo-circular realignment), prior-guided (`--bed` consensus union), `--library-type 2` | [run_ciriquant_circRNA_py2.sbatch](run_ciriquant_circRNA_py2.sbatch), [ciriquant_config.yaml](ciriquant_config.yaml) |
| 6a | **RNase R effect correction** (total RNA-seq branch): CIRIquant on the matched ribo-depleted total RNA-seq with `--RNaseR` = the step-5 circRNA-seq gtf. Keeps corrected (`ciriquant_py2/`) **and** uncorrected (`circRNAseq/ciriquant_noRNaseRcorrection_py2/`) | [run_ciriquant_RNaseR_corrected_py2.sbatch](run_ciriquant_RNaseR_corrected_py2.sbatch) |
| 6b | **Validation** (total RNA-seq branch): trim → BWA-MEM → CIRI2 on the total RNA-seq (+ FastQC and `samtools flagstat` QC), then intersect with the circRNA-seq consensus → per-circRNA "seen in non-enriched data" confidence flag | [run_fastp_totalRNAseq.sbatch](run_fastp_totalRNAseq.sbatch), [run_bwa_totalRNAseq.sbatch](run_bwa_totalRNAseq.sbatch), [run_ciri2_totalRNAseq.sbatch](run_ciri2_totalRNAseq.sbatch), [run_fastqc_totalRNAseq.sbatch](run_fastqc_totalRNAseq.sbatch), [run_flagstat_totalRNAseq.sbatch](run_flagstat_totalRNAseq.sbatch), [build_bsj_validation.sbatch](build_bsj_validation.sbatch) |
| 6b-chain | Submit 6b pre-processing as a dependency chain: **trim → BWA → CIRI2** (array stages, `aftercorr` — one bad sample drops out instead of blocking all), plus **FastQC** (`afterany` on CIRI2) and **flagstat** (`afterany` on BWA — mapping-rate summary). `bash job_inchain_totalRNAseq.sh` on a login node — submits the five jobs, exits in seconds, then you can log off | [job_inchain_totalRNAseq.sh](job_inchain_totalRNAseq.sh) |
| 7a | Downstream: `prep_CIRIquant` + `prepDE.py` matrices, corrected (primary) + uncorrected (sensitivity) | [build_ciriquant_matrix.sbatch](build_ciriquant_matrix.sbatch) |
| 7b | Downstream: `CIRI_DE_replicate` (edgeR) tumor vs normal, paired by `patient_id`. | [run_ciri_de.sbatch](run_ciri_de.sbatch) |
| 7d | Downstream: annotate DE hits with host gene, per-group BSJ support, and the 6b validation flag (coordinate match, ±5 bp) → `*.annotated.tsv` / `*.sig.tsv` | [annotate_ciri_de.sbatch](annotate_ciri_de.sbatch) |
| 7e | Downstream: **per-patient** tumor vs normal, descriptive only (no p-values -- one pair has no variance): BSJ counts, CPM, log2 ratio, tumor-only / normal-only / both, plus cross-patient recurrence per locus | [compare_tumor_normal_per_patient.sbatch](compare_tumor_normal_per_patient.sbatch) |

Total RNA-seq per-sample outputs are written under `.../total_RNAseq/` sub-dirs
(`trimmed/total_RNAseq/`, `QC/total_RNAseq/`, `bwa_mapped/total_RNAseq/`,
`ciri2/total_RNAseq/`, `ciriquant/total_RNAseq/`) so they stay separate from the
circRNA-seq outputs.

Full rationale for each step (parameter choices, RNase R caveats, coordinate
conventions) is in
[circRNA_analysis_pipeline_outline.txt](circRNA_analysis_pipeline_outline.txt).

## References / genomes / indexes

- Genome: `GRCh38.primary_assembly.genome.fa` (GENCODE-distributed)
- Annotation: `gencode.v50.annotation.gtf`
- Indexes built once and reused: `bwa index -a bwtsw`, `hisat2-build`,
  `samtools faidx`, GTF→BED12 (`gtfToGenePred | genePredToBed`, RSeQC QC only)

## Environments

Six conda envs total; full package lists, version pins, create commands, and
which script uses which are in
[software_requirements.md](software_requirements.md). Summary:

- **`circrna`**: fastqc, fastp, bwa, hisat2, stringtie, samtools, ciri2, seqtk,
  ucsc-gtftogenepred, ucsc-genepredtobed. General-purpose env for everything
  except invoking CIRIquant's own executables.
- **`CIRIquant_github_env`**: the official CIRIquant v1.1.3 release, installed
  per the developers' own documented method (CIRI-cookbook pinned
  `environment.yml` -- python=2.7.15, pysam==0.15.2, etc.), on its natively
  supported Python 2 interpreter. Replaces an earlier `ciriquant` env
  (bioconda build, patched for Python 3.11) that kept surfacing new upstream
  Python-2-only bugs one at a time across multi-hour runs; py2 has been
  running cleanly and that env/its patches are retired.
- **`ciriDE`**: R + edgeR/limma/statmod/optparse for step 7b's
  `CIRI_DE_replicate` -- kept in its **own** env rather than installed into
  `ciriquant`, because `CIRI_DE_replicate` just shells out to whatever
  `Rscript` is on `PATH` (no rpy2), and CIRIquant's docs-recommended
  `r-base=3.6` pin fails to solve against `ciriquant`'s already-modern
  pysam/openssl stack. Channel order matters here too -- conda-forge must come
  first, or bioconda's r-base build crashes at runtime needing an obsolete
  `libgfortran.so.3`: `conda create -n ciriDE -c conda-forge -c bioconda
  r-base bioconductor-edger bioconductor-limma r-statmod r-optparse`.
- **`rseqc`**: python=3.11, rseqc>=5 -- not compatible with the other envs'
  Python, so it's called via `conda run -n rseqc ...` rather than activated.
- **`sortmerna`**: sortmerna=4.3.7, called via `conda run -n sortmerna ...`.
- **`dupradar`**: bioconductor-dupradar, called via `conda run -n dupradar ...`.

## Before you run

These scripts are **not runnable as-is** — edit them for your environment:

1. **Paths:** every `/scratch/alpine/$USER/...` and `/projects/$USER/...` path is
   a placeholder. SLURM does **not** expand shell variables in `#SBATCH -o/-e`
   directives, so edit those lines to a literal path.
2. **Email:** replace `--mail-user=YOUR_EMAIL@example.com`.
3. **Sample sheet:** the scripts read a `master_samplesheet.csv` with columns
   `patient_id, batch_id, tissue, hpv_status, modality, sample_id, fastq_1,
   fastq_2, survival_time_days, vital_status, notes` and filter to
   `modality == "circrnaseq"` (or `"rnaseq"` for the `*_totalRNAseq.sbatch`
   scripts). Adjust the `awk` filters and `--array` range for your data.
4. **Modules:** scripts use `module load miniforge`; change to your cluster's
   module system.
5. **Representative sample:** step 0 hard-codes `SAMPLE01_tumor` — set it to one
   of your samples.
6. **Total RNA-seq branch (`*_totalRNAseq.sbatch`, `job_inchain_totalRNAseq.sh`,
   `build_bsj_validation.sbatch`):** array ranges are hard-coded to `1-65`
   (rnaseq samples with real paired FASTQ paths); recount with the
   `awk … | wc -l` in each script header if the sample sheet changes.
   `run_ciriquant_RNaseR_corrected_py2.sbatch` defaults `LIBRARY_TYPE=2` for
   the rnaseq libraries (a different prep/batch from the circRNA-seq set) —
   confirmed reverse-stranded for this dataset (both batches checked; see
   step 0).
   `job_inchain_totalRNAseq.sh` submits trim → BWA → CIRI2 (`aftercorr`) plus
   FastQC (`afterany` CIRI2) and flagstat (`afterany` BWA); CIRIquant (6a) and
   the strandedness check are run separately.
   Run it with `bash job_inchain_totalRNAseq.sh` on a login node — it submits the
   five jobs (child submissions use `--export=NONE`) and returns in seconds; the
   queued jobs then outlive your session.

## Methods section

**circRNA identification**. 

Paired tumor and adjacent normal tissue from [N] HNSCC patients was sequenced as two paired-end libraries per sample: ribosomal-RNA-depleted total RNA treated with RNase R (circRNA-seq), and a matched ribosomal-RNA-depleted total RNA library without RNase R treatment (total RNA-seq). Analyses used a custom pipeline modeled on nf-core/circrna, with GRCh38 (GENCODE primary assembly) and the GENCODE v50 annotation. Reads were checked with FastQC and trimmed with fastp. Reads with more than 30% of bases below Q20 were discarded and those kept were trimmed from the 3' end to remove bases below Q20 and remaining reads of at least 50 bp were kept. Trimmed reads were aligned with BWA-MEM (v0.7.17, options: -T 19). CIRI2 then identified back-splice junctions (BSJs), keeping those supported by at least 2 reads. Calls were merged into one cohort-wide set of circRNA loci, treating two BSJs as the same locus when they were on the same strand and both ends fell within ±5 bp. 

**Quantification and Differential expression**. 

CircRNA BSJs were quantified with CIRIquant v1.1.3 (HISAT2 2.2.0, StringTie 2.1.1). To account for the distortion caused by RNase R, CIRIquant's --RNaseR correction was applied using each sample's matched total RNA-seq library. RNase R-corrected values were used for the primary analyses and uncorrected values for sensitivity analyses. As an independent check against RNase R-related artifacts, CIRI2 was also run on the total RNA-seq libraries. circRNAs detected in both the RNase R data set and total RNA-seq data set with BSJs located within ±5 bp were labeled as validated.

Tumor and normal samples were compared with CIRI_DE_replicate (edgeR) using a paired design that blocks on patient. As a complementary analysis, edgeR was applied directly to the BSJ counts with the design ~ patient + tissue, total mapped reads as library sizes and quasi-likelihood F-tests. CircRNAs with Benjamini–Hochberg FDR < 0.05 were considered significant. Significant circRNAs were annotated with host gene, per-group BSJ support and validation status in the total RNA-seq data. Within each patient, circRNAs were also compared descriptively, with no statistical testing: a circRNA counted as detected with at least 2 BSJ reads, and a change of at least 2-fold in BSJ CPM (|log2 tumor/normal| ≥ 1, pseudocount 0.5) counted as higher in one tissue. Scripts and environment specifications are available at [https://github.com/KatyW15/custom_circRNAseq_pipeline].


## License

[MIT](LICENSE)
