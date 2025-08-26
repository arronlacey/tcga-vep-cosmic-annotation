# Transcriptomics and Variant Annotation (TCGA + VEP)

This project downloads 100 TCGA RNA-Seq samples (gene expression counts) and the corresponding mutation calls (MAF) for the same cases, then annotates those variants using the Ensembl VEP REST API.

Notes
- Expression data and mutations are fetched via GDC using TCGAbiolinks.
- Current default configuration uses TCGA-BRCA (Breast Invasive Carcinoma) and selects 100 primary tumor samples.
- VEP annotations are retrieved from the Ensembl REST API (GRCh38), batched to be polite.

Prerequisites
- R >= 4.1
- Internet access to GDC and Ensembl APIs

R packages
- TCGAbiolinks, SummarizedExperiment
- dplyr, tidyr, readr, stringr, purrr
- yaml
- httr2, jsonlite

Install packages (one-time)
- You can let the scripts auto-install missing packages, or pre-install:
  install.packages(c("TCGAbiolinks", "SummarizedExperiment", "dplyr", "tidyr", "readr", "stringr", "purrr", "yaml", "httr2", "jsonlite"))

Project layout
- config/config.yaml: configuration (project code, number of samples, filters)
- R/download_tcga.R: downloads expression counts and MAF for selected cases
- R/annotate_vep.R: annotates variants via Ensembl VEP REST API
- R/utils.R: helpers (pkg install, utilities)
- data/: outputs (expression.rds, expression.tsv.gz, samples.tsv, mutations.maf.gz, vep_annotations.tsv.gz, vep_annotations.jsonl)

Quick start
1) Configure (optional): edit config/config.yaml
2) Download TCGA data (100 samples by default):
   Rscript R/download_tcga.R
3) Run VEP annotation on the downloaded MAF variants:
   Rscript R/annotate_vep.R

Customize
- To change cancer project or number of samples:
  - Edit config/config.yaml, or pass CLI flags, e.g.:
    Rscript R/download_tcga.R --project TCGA-LUAD --n 100

Outputs
- data/expression.rds: SummarizedExperiment with counts
- data/expression.tsv.gz: counts matrix (genes x samples)
- data/samples.tsv: selected sample/case metadata
- data/mutations.maf.gz: mutation calls filtered to selected cases
- data/vep_annotations.jsonl: raw VEP JSON lines
- data/vep_annotations.tsv.gz: flattened table of key VEP consequence fields

Troubleshooting
- If TCGAbiolinks fails due to rate limits, re-run; the script uses retry logic.
- If Ensembl VEP REST throttles, the script backs off and retries. You can adjust batch size in config.
