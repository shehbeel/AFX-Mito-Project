# Merging Salmon output files
# Author: Shehbeel Arif
# Drexel University College of Medicine

## LOAD LIBRARIES
# Library data manipulation
library(dplyr)
# Ensembl transcript IDs to Gene Symbols
library(biomaRt)
# We will need this so we can use the pipe: %>%
library(magrittr)

################################################################################
## SET DIRECTORIES
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
analysis_dir <- file.path(root_dir, "analyses", "data-preprocessing")

# Set output directories
results_dir <- file.path(analysis_dir, "results")

# Make output directories if they don't exist
if (!dir.exists(results_dir)) {
  dir.create(results_dir)
}

# Set input directory
quants_dir <- file.path(root_dir, "salmon_out")
#quants_dir <- "salmon_out"
quant_files <- list.files(quants_dir, pattern="*quant.sf", full.names = TRUE, recursive = TRUE)

# sample_names <- c()
# for (file_name in quant_files) {
#   sample_names <- c(sample_names, stringr::str_sub(file_name, 55, -14))
# }

#names(quant_files) <- sample_names

#txt <- tximport::tximport(quant_files, type = "salmon")

#quants_dir <- file.path(root_dir, "salmon_out")
#quant_files <- list.files(quants_dir, pattern="*quant.sf", full.names = TRUE, recursive = TRUE)


# create empty dataframe
#df <- data.frame(matrix(ncol=16, nrow=0))
#col_names <- c("Name", sample_names)
#colnames(df) <- col_names



# Create TPM dataset
sample_file <- readr::read_delim("/Users/shehbeel/Documents/AFX-Derm-Project/salmon_out/SRR4034919-out/quant.sf") %>%
  dplyr::select(Name)

for (file in quant_files) {
  #col_name <- stringr::str_sub(file, 55, -14)
  tmp_df <- readr::read_delim(file) %>%
    dplyr::select(Name, TPM) #%>%
  colnames(tmp_df)[2] <- stringr::str_sub(file, 55, -14)
    #dplyr::rename(col_name = TPM)
  tmp_df <- sample_file %>%
    dplyr::inner_join(tmp_df, by="Name")
  sample_file <- tmp_df
}

# Export the TPM normalized counts
# Save results as CSV
readr::write_csv(
  tmp_df,
  file.path(
    results_dir,
    "AFX_TPM.csv"
  )
)

# Create counts dataset
sample_file <- readr::read_delim("/Users/shehbeel/Documents/AFX-Derm-Project/salmon_out/SRR4034919-out/quant.sf") %>%
  dplyr::select(Name)

for (file in quant_files) {
  #col_name <- stringr::str_sub(file, 55, -14)
  counts_tmp_df <- readr::read_delim(file) %>%
    dplyr::select(Name, NumReads) #%>%
  colnames(counts_tmp_df)[2] <- stringr::str_sub(file, 55, -14)
  #dplyr::rename(col_name = TPM)
  counts_tmp_df <- sample_file %>%
    dplyr::inner_join(counts_tmp_df, by="Name")
  sample_file <- counts_tmp_df
}

# Export the counts
# Save results as CSV
readr::write_csv(
  counts_tmp_df,
  file.path(
    results_dir,
    "AFX_counts.csv"
  )
)

#########################################################
# # Remove values after the dot in Ensembl transcript IDs
# tmp_df$Name <- gsub("\\..*","",tmp_df$Name)
# #tmp_df$Name <- tools::file_path_sans_ext(tmp_df$Name)

# # Convert transcript IDs to Gene symbols
# library(org.Hs.eg.db)
# 
# # GENE IDENTIFIER CONVERSION
# keytypes(org.Hs.eg.db)
# 
# # First let's create a mapped data frame we can join to the gene expression values
# mapped_df <- data.frame(
#   "Gene" = mapIds(
#     # Replace with annotation package for the organism relevant to your data
#     org.Hs.eg.db,
#     keys = tmp_df$Name,
#     # Replace with the type of gene identifiers in your data
#     keytype = "ENSEMBLTRANS",
#     # Replace with the type of gene identifiers you would like to map to
#     column = "SYMBOL",
#     # This will keep only the first mapped value for each Ensembl ID
#     multiVals = "first"
#   )
# ) %>%
#   # If an Ensembl gene identifier doesn't map to a Entrez gene identifier,
#   # drop that from the data frame
#   dplyr::filter(!is.na(Gene)) %>%
#   # Make an `Ensembl` column to store the row names
#   tibble::rownames_to_column("ENSEMBLTRANS") %>%
#   # Now let's join the rest of the expression data
#   dplyr::inner_join(tmp_df, by = c("ENSEMBLTRANS" = "Name"))
# 
# # Count up how many Entrez IDs mapped to multiple Ensembl IDs
# sum(duplicated(mapped_df$Gene))
# 
# # Handling duplicate gene identifiers
# # First let's determine the gene means
# gene_means <- rowMeans(mapped_df %>% dplyr::select(-ENSEMBLTRANS, -Gene))
# 
# # Let's add this as a column in our `mapped_df`.
# mapped_df <- mapped_df %>%
#   # Add gene_means as a column called gene_means
#   dplyr::mutate(gene_means) %>%
#   # Reorder the columns so `gene_means` column is upfront
#   dplyr::select(ENSEMBLTRANS, Gene, gene_means, dplyr::everything())
# 
# filtered_mapped_df <- mapped_df %>%
#   # Sort so that the highest mean expression values are at the top
#   dplyr::arrange(dplyr::desc(gene_means)) %>%
#   # Filter out the duplicated rows using `dplyr::distinct()`
#   dplyr::distinct(Gene, .keep_all = TRUE)
# 
# # Check for duplicates again
# sum(duplicated(filtered_mapped_df$Gene))

#########################################################
# Convert Ensembl transcript IDs to Gene symbols

listEnsembl()
ensembl <- useEnsembl(biomart = "genes")
datasets <- listDatasets(ensembl)
listFilters

ensembl_con <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")  ## fully specified mart

tmp_df$Name <- gsub("\\..*","",tmp_df$Name)
counts_tmp_df$Name <- gsub("\\..*","",counts_tmp_df$Name)

ensembl_transcript_ids <- getBM(attributes = c('ensembl_transcript_id', 'external_gene_name'), 
      filters = "ensembl_transcript_id", 
      values = tmp_df$Name, 
      mart = ensembl_con)

# ensembl_transcript_ids <- ensembl_transcript_ids %>%
#   as.data.frame()

# Save output xCell Results
write.csv(ensembl_transcript_ids, file.path(results_dir, "ensembl_transcript_ids_to_genes.csv"), row.names=TRUE)


########################################
# Map the transcript IDs to Genes
tpm_mapped_df <- tmp_df %>% 
  inner_join(ensembl_transcript_ids, by=c("Name" = "ensembl_transcript_id")) #%>%
  #dplyr::filter(!is.na(external_gene_name)) %>%
  # Filter out the duplicated rows using `dplyr::distinct()`
  #dplyr::distinct(external_gene_name, .keep_all = TRUE) %>%
  #tidyr::drop_na()

# Count up how many Entrez IDs mapped to multiple Ensembl IDs
sum(duplicated(tpm_mapped_df$external_gene_name))

# Handling duplicate gene identifiers
# First let's determine the gene means
gene_means <- rowMeans(tpm_mapped_df %>% dplyr::select(-Name, -external_gene_name))

# Let's add this as a column in our `mapped_df`.
tpm_mapped_df <- tpm_mapped_df %>%
  # Add gene_means as a column called gene_means
  dplyr::mutate(gene_means) %>%
  # Reorder the columns so `gene_means` column is upfront
  dplyr::select(Name, external_gene_name, gene_means, dplyr::everything())

filtered_tpm_mapped_df <- tpm_mapped_df %>%
  # Sort so that the highest mean expression values are at the top
  dplyr::arrange(dplyr::desc(gene_means)) %>%
  # Filter out the duplicated rows using `dplyr::distinct()`
  dplyr::distinct(external_gene_name, .keep_all = TRUE)

filtered_tpm_mapped_df[filtered_tpm_mapped_df==""]<-NA
filtered_tpm_mapped_df<-filtered_tpm_mapped_df %>%
  na.omit

# Check for duplicates again
sum(duplicated(filtered_tpm_mapped_df$external_gene_name))

# Save results as CSV
readr::write_csv(
  filtered_tpm_mapped_df,
  file.path(
    results_dir,
    "AFX_TPM_with_gene_symbols.csv"
  )
)

########################################
# Map the transcript IDs to Genes for counts data
counts_mapped_df <- counts_tmp_df %>% 
  inner_join(ensembl_transcript_ids, by=c("Name" = "ensembl_transcript_id")) #%>%
#dplyr::filter(!is.na(external_gene_name)) %>%
# Filter out the duplicated rows using `dplyr::distinct()`
#dplyr::distinct(external_gene_name, .keep_all = TRUE) %>%
#tidyr::drop_na()

# Count up how many Entrez IDs mapped to multiple Ensembl IDs
sum(duplicated(counts_mapped_df$external_gene_name))

# Handling duplicate gene identifiers
# First let's determine the gene means
gene_means <- rowMeans(counts_mapped_df %>% dplyr::select(-Name, -external_gene_name))

# Let's add this as a column in our `mapped_df`.
counts_mapped_df <- counts_mapped_df %>%
  # Add gene_means as a column called gene_means
  dplyr::mutate(gene_means) %>%
  # Reorder the columns so `gene_means` column is upfront
  dplyr::select(Name, external_gene_name, gene_means, dplyr::everything())

filtered_counts_mapped_df <- counts_mapped_df %>%
  # Sort so that the highest mean expression values are at the top
  dplyr::arrange(dplyr::desc(gene_means)) %>%
  # Filter out the duplicated rows using `dplyr::distinct()`
  dplyr::distinct(external_gene_name, .keep_all = TRUE)

filtered_counts_mapped_df[filtered_counts_mapped_df==""]<-NA
filtered_counts_mapped_df<-filtered_counts_mapped_df %>%
  na.omit

# Check for duplicates again
sum(duplicated(filtered_counts_mapped_df$external_gene_name))

# Save results as CSV
readr::write_csv(
  filtered_counts_mapped_df,
  file.path(
    results_dir,
    "AFX_counts_with_gene_symbols.csv"
  )
)







