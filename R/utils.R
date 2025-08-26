ensure_packages <- function(pkgs) {
  bioc_pkgs <- c("TCGAbiolinks", "SummarizedExperiment")
  missing <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
  if (!length(missing)) return(invisible(TRUE))

  # Install Bioconductor packages first (if any)
  miss_bioc <- intersect(missing, bioc_pkgs)
  if (length(miss_bioc)) {
    if (!"BiocManager" %in% installed.packages()[, "Package"]) {
      install.packages("BiocManager", repos = "https://cloud.r-project.org")
    }
    message("Installing missing Bioconductor packages: ", paste(miss_bioc, collapse = ", "))
    BiocManager::install(miss_bioc, update = FALSE, ask = FALSE)
  }

  # Install remaining from CRAN
  miss_cran <- setdiff(missing, bioc_pkgs)
  if (length(miss_cran)) {
    message("Installing missing CRAN packages: ", paste(miss_cran, collapse = ", "))
    install.packages(miss_cran, repos = "https://cloud.r-project.org")
  }

  invisible(TRUE)
}

read_config <- function(path = "config/config.yaml") {
  ensure_packages(c("yaml"))
  yaml::read_yaml(path)
}

make_dirs <- function() {
  if (!dir.exists("data")) dir.create("data", recursive = TRUE)
}

# Minimal safe integer coercion
as_int <- function(x) {
  as.integer(as.numeric(x))
}

# Combine and compress TSV writing
write_tsv_gz <- function(df, path) {
  ensure_packages(c("readr"))
  con <- gzfile(path, open = "wb")
  on.exit(close(con), add = TRUE)
  readr::write_tsv(df, con)
}

# Build VEP variant strings from MAF-like columns (GRCh38)
maf_row_to_vep_variant <- function(chr, pos, ref, alt) {
  # Ensure no 'chr' prefix for Ensembl by default (they accept both, but stick to numeric/letters)
  chr <- sub("^chr", "", chr, ignore.case = TRUE)
  paste0(chr, ":", pos, ":", toupper(ref), "/", toupper(alt))
}
