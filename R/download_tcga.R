#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(methods)
  library(dplyr)
  library(magrittr)
})

source("R/utils.R")

`%||%` <- function(a, b) if (!is.null(a)) a else b

# Retry wrapper for transient GDC API errors
.gdc_query_retry <- function(..., tries = 5, base_sleep = 2) {
  last_err <- NULL
  for (i in seq_len(tries)) {
    res <- try(TCGAbiolinks::GDCquery(...), silent = TRUE)
    if (!inherits(res, "try-error")) return(res)
    last_err <- res
    Sys.sleep(base_sleep * i)
  }
  stop("GDCquery failed after ", tries, " attempts: ", as.character(last_err))
}

main <- function() {
  cfg <- read_config()
  make_dirs()

  # CLI overrides
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args)) {
    for (i in seq(1, length(args), by = 2)) {
      key <- args[i]
      val <- args[i + 1]
      if (is.na(val)) next
      if (key %in% c("--project", "-p")) cfg$project <- val
      if (key %in% c("--n", "-n")) cfg$n_samples <- as_int(val)
    }
  }

  pkgs <- c("TCGAbiolinks", "SummarizedExperiment", "dplyr", "magrittr", "tidyr", "readr", "stringr", "purrr", "tibble")
  ensure_packages(pkgs)

  project <- cfg$project
  n <- cfg$n_samples
  sample_types <- cfg$sample_types

  message(sprintf("Project: %s | n_samples: %s", project, n))

  # 1) Query available RNA-Seq files
  message("Querying GDC for RNA-Seq files...")
  q <- .gdc_query_retry(
    project = project,
    data.category = cfg$rna$data_category,
    data.type = cfg$rna$data_type,
    workflow.type = cfg$rna$workflow_type,
    sample.type = sample_types
  )

  # Extract barcodes and cases
  meta <- TCGAbiolinks::getResults(q)
  stopifnot(nrow(meta) > 0)

  # Select n unique cases prioritizing primary tumor
  meta <- meta %>% arrange(submitter_id) %>% distinct(cases, .keep_all = TRUE)
  if (nrow(meta) < n) {
    warning(sprintf("Only %d samples available; reducing to that number.", nrow(meta)))
    n <- nrow(meta)
  }
  sel <- meta %>% slice(seq_len(n))

  message(sprintf("Selected %d cases", nrow(sel)))
  readr::write_tsv(sel, "data/samples.tsv")

  # 2) Download and prepare expression data for selected cases
  message("Downloading RNA-Seq counts (this may take a while)...")
  q_sel <- .gdc_query_retry(
    project = project,
    data.category = cfg$rna$data_category,
    data.type = cfg$rna$data_type,
    workflow.type = cfg$rna$workflow_type,
    barcode = sel$`sample.submitter_id`
  )
  TCGAbiolinks::GDCdownload(q_sel)
  se <- TCGAbiolinks::GDCprepare(q_sel)
  saveRDS(se, file = "data/expression.rds")

  # Also save a counts matrix TSV
  suppressPackageStartupMessages(library(SummarizedExperiment))
  counts <- as.data.frame(SummarizedExperiment::assay(se))
  counts <- tibble::rownames_to_column(counts, var = "gene_id")
  write_tsv_gz(counts, "data/expression.tsv.gz")

  # 3) Download MAF for the project and filter to selected cases
  message("Downloading MAF and filtering to selected cases...")

  # Use current ensemble workflow and restrict to WXS
  wf_ensemble <- "Aliquot Ensemble Somatic Variant Merging and Masking"
  q_maf <- .gdc_query_retry(
    project = project,
    data.category = "Simple Nucleotide Variation",
    data.type = "Masked Somatic Mutation",
    workflow.type = wf_ensemble,
    experimental.strategy = "WXS"
  )
  res <- TCGAbiolinks::getResults(q_maf)
  if (nrow(res) == 0) {
    warning("No MAF files returned by GDC for the chosen workflow/filters.")
    maf_f <- data.frame()
  } else {
    # Download with retries and smaller chunks if needed (prefer API to avoid client binary)
    dl_ok <- FALSE
    for (fpchunk in c(50, 20, 10, 5, 1)) {
      ok <- try(TCGAbiolinks::GDCdownload(q_maf, method = "api", files.per.chunk = fpchunk), silent = TRUE)
      if (!inherits(ok, "try-error")) { dl_ok <- TRUE; break }
    }
    if (!dl_ok) {
      warning("Failed to download MAF files with API after multiple attempts.")
      maf_f <- data.frame()
    } else {
      maf <- TCGAbiolinks::GDCprepare(q_maf)
      if (is.null(maf) || nrow(maf) == 0) {
        warning("MAF table was empty after prepare().")
        maf_f <- data.frame()
      } else {
        # Filter by 12-char patient ID (TCGA-XX-XXXX)
        patient12 <- unique(sel$`cases.submitter_id`)
        tbarcode <- dplyr::coalesce(maf$Tumor_Sample_Barcode, maf$Tumor_Sample_UUID)
        tpatient12 <- substr(tbarcode, 1, 12)
        maf_f <- maf[tpatient12 %in% patient12, , drop = FALSE]
      }
    }
  }

  if (nrow(maf_f) == 0) {
    warning("No overlapping MAF variants for the selected barcodes. The VEP step may have nothing to annotate.")
  }

  readr::write_tsv(maf_f, gzfile("data/mutations.maf.gz", open = "wb"))
  message("Done. Outputs written to data/.")
}

tryCatch(main(), error = function(e) {
  message("Error: ", conditionMessage(e))
  quit(status = 1)
})

