library(httr)
library(jsonlite)
library(readr)
library(dplyr)
library(tidyr)

# --------------------------
# SETTINGS
# --------------------------
maf_file <- "data/mutations.maf.gz"
batch_size <- 200
vep_url <- "https://rest.ensembl.org/vep/human/hgvs"

# --------------------------
# 1. READ MAF
# --------------------------
maf <- read_tsv(maf_file, comment = "#", show_col_types = FALSE)

# --------------------------
# 2. CLEAN & CONVERT TO HGVS
# --------------------------
maf <- maf %>%
  filter(!is.na(Chromosome), !is.na(Start_Position),
         !is.na(Reference_Allele), !is.na(Tumor_Seq_Allele2)) %>%
  mutate(
    Chromosome = gsub("^chr", "", Chromosome),
    Ref = toupper(Reference_Allele),
    Alt = toupper(Tumor_Seq_Allele2),
    hgvs = case_when(
      # SNV
      nchar(Ref) == 1 & nchar(Alt) == 1 ~
        paste0(Chromosome, ":g.", Start_Position, Ref, ">", Alt),
      
      # Deletion
      Ref != "-" & Alt == "-" ~
        paste0(Chromosome, ":g.", Start_Position, "_", End_Position, "del"),
      
      # Insertion
      Ref == "-" & Alt != "-" ~
        paste0(Chromosome, ":g.", Start_Position, "_", Start_Position + 1, "ins", Alt),
      
      # Complex substitution (delins)
      TRUE ~ paste0(Chromosome, ":g.", Start_Position, "_", End_Position, "delins", Alt)
    )
  )

# Remove duplicates & invalids
hgvs_variants <- unique(na.omit(maf$hgvs))
cat("Total variants to annotate:", length(hgvs_variants), "\n")

# --------------------------
# 3. FUNCTION TO QUERY VEP POST /hgvs
# --------------------------
query_vep_hgvs <- function(hgvs_batch) {
  res <- POST(
    url = vep_url,
    content_type("application/json"),
    accept("application/json"),
    body = toJSON(list(hgvs_notations = hgvs_batch))
  )
  
  if (status_code(res) != 200) {
    warning("VEP API error: ", content(res, "text"))
    return(NULL)
  }
  
  fromJSON(content(res, "text", encoding = "UTF-8"))
}

# --------------------------
# 4. BATCH & QUERY
# --------------------------
batches <- split(hgvs_variants, ceiling(seq_along(hgvs_variants) / batch_size))
results_list <- list()

for (i in seq_along(batches)) {
  cat("Processing batch", i, "of", length(batches), "\n")
  batch_res <- query_vep_hgvs(batches[[i]])
  if (!is.null(batch_res)) {
    results_list[[length(results_list) + 1]] <- batch_res
  }
  Sys.sleep(1) # be polite to API
}

# --------------------------
# 5. COMBINE RESULTS
# --------------------------
vep_results <- bind_rows(results_list)

# --------------------------
# 6. OPTIONAL: FLATTEN ANNOTATIONS
# --------------------------
vep_df <- vep_results %>%
  select(input, most_severe_consequence,
         transcript_consequences) %>%
  mutate(
    gene_symbol = sapply(transcript_consequences, function(tc) {
      if (!is.null(tc) && "gene_symbol" %in% names(tc[[1]])) {
        return(tc[[1]]$gene_symbol)
      } else return(NA)
    }),
    hgvsp = sapply(transcript_consequences, function(tc) {
      if (!is.null(tc) && "hgvsp" %in% names(tc[[1]])) {
        return(tc[[1]]$hgvsp)
      } else return(NA)
    })
  )

cat("Annotation complete. Rows in final data frame:", nrow(vep_df), "\n")

expanded_df <- vep_df %>%
  unnest(transcript_consequences, names_repair = "unique")



vep_clean <- expanded_df %>%
  filter(biotype == "protein_coding",
         !is.na(amino_acids),
         !is.na(protein_start)) %>%
  # Extract the amino acid change parts
  separate(amino_acids, into = c("ref_aa", "alt_aa"), sep = "/") %>%
  # Clean gene symbols if there are duplicates from unnesting
  dplyr::select(input, gene_symbol = gene_symbol...8, transcript_id, 
         protein_start, protein_end, ref_aa, alt_aa, 
         polyphen_prediction, sift_prediction)


# wget ftp://ftp.sanger.ac.uk/pub/CGP/tmp2/v70/CosmicMutantExport.tsv.gz

cosmic <- read.delim("CosmicMutantExport.tsv.gz", sep="\t", stringsAsFactors=FALSE)

# Clean up COSMIC data - extract protein position from Mutation.AA
cosmic_clean <- cosmic %>%
  filter(!is.na(Mutation.AA), Mutation.AA != "") %>%
  # Extract protein position from p.G12D format
  mutate(
    protein_pos = as.numeric(str_extract(Mutation.AA, "\\d+")),
    ref_aa_cosmic = str_extract(Mutation.AA, "(?<=p\\.)\\w"),
    alt_aa_cosmic = str_extract(Mutation.AA, "\\w(?=\\d*$)")
  ) %>%
  dplyr::select(Gene.name, Accession.Number, Mutation.AA, protein_pos, 
         ref_aa_cosmic, alt_aa_cosmic, Primary.site, Primary.histology,
         Mutation.Description, Mutation.somatic.status)


# Join VEP with COSMIC
vep_cosmic_matches <- vep_clean %>%
  left_join(cosmic_clean, 
            by = c("gene_symbol" = "Gene.name",
                   "protein_start" = "protein_pos")) %>%
  # Optional: also match on amino acid change for exact matches
  filter(ref_aa == ref_aa_cosmic | is.na(ref_aa_cosmic)) %>%
  # Remove rows where no COSMIC match was found if desired
  filter(!is.na(Mutation.AA))

# See what you found
vep_cosmic_matches %>%
  group_by(gene_symbol, protein_start) %>%
  summarise(
    cosmic_variants = n(),
    cancer_types = paste(unique(Primary.site), collapse = ", "),
    .groups = "drop"
  )