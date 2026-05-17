# =============================================================
# TASK 3: List All Proteins for BRCA2 Using ensembldb
# Gene: BRCA2 | Ensembl ID: ENSG00000139618
# =============================================================

# ---- STEP 1: Install required packages (run once) ----------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "ensembldb",
  "EnsDb.Hsapiens.v86",
  "AnnotationFilter"
))

# ---- STEP 2: Load libraries --------------------------------
library(ensembldb)
library(EnsDb.Hsapiens.v86)
library(AnnotationFilter)

# ---- STEP 3: Load the EnsDb database -----------------------
edb <- EnsDb.Hsapiens.v86

# ---- STEP 4: List all proteins for BRCA2 -------------------

# Method A: proteins() function - returns protein info directly
brca2_proteins <- proteins(
  edb,
  filter = GeneNameFilter("BRCA2"),
  columns = c(
    "protein_id",          # Ensembl protein ID (ENSP...)
    "tx_id",               # Transcript ID it comes from
    "gene_id",             # Gene Ensembl ID
    "gene_name",           # Gene name
    "protein_sequence",    # Amino acid sequence (FASTA)
    "uniprot_id",          # UniProt accession
    "uniprot_db",          # UniProt database (SWISSPROT / TREMBL)
    "uniprot_mapping_type" # Mapping type
  )
)

# ---- STEP 5: Convert to data frame and inspect -------------
brca2_prot_df <- as.data.frame(brca2_proteins)

cat("=== BRCA2 Proteins Summary ===\n")
cat("Total number of protein entries:", nrow(brca2_prot_df), "\n\n")

# Show all proteins (without the full sequence for readability)
print(brca2_prot_df[, c("protein_id", "tx_id", "gene_name",
                          "uniprot_id", "uniprot_db", "uniprot_mapping_type")])

# ---- STEP 6: Calculate protein lengths (amino acids) -------
cat("\n=== Protein Lengths (amino acids) ===\n")
brca2_prot_df$protein_length <- nchar(as.character(brca2_prot_df$protein_sequence))
print(brca2_prot_df[, c("protein_id", "tx_id", "protein_length", "uniprot_id")])

# ---- STEP 7: UniProt cross-reference details ---------------
cat("\n=== UniProt Accession Details ===\n")
uniprot_info <- brca2_prot_df[!is.na(brca2_prot_df$uniprot_id),
                               c("protein_id", "uniprot_id", "uniprot_db",
                                 "uniprot_mapping_type", "protein_length")]
print(uniprot_info)

# ---- STEP 8: Method B - via transcripts --------------------
# Identify proteins by getting only protein-coding transcripts
cat("\n=== Protein-Coding Transcripts → Proteins ===\n")
pc_transcripts <- transcripts(
  edb,
  filter = list(
    GeneNameFilter("BRCA2"),
    TxBiotypeFilter("protein_coding")
  ),
  columns = c("tx_id", "tx_name", "gene_name", "tx_biotype")
)
pc_tx_df <- as.data.frame(pc_transcripts)
cat("Protein-coding transcripts:", nrow(pc_tx_df), "\n")
print(pc_tx_df[, c("tx_id", "tx_name", "tx_biotype")])

# ---- STEP 9: Get protein domain info (if available) --------
# Check if protein domain columns are available
available_cols <- listColumns(edb, "protein")
cat("\n=== Available Protein Columns in EnsDb ===\n")
print(available_cols)

# Try to get protein domains
tryCatch({
  brca2_domains <- proteins(
    edb,
    filter = GeneNameFilter("BRCA2"),
    columns = c("protein_id", "protein_domain_id",
                "protein_domain_source", "prot_dom_start", "prot_dom_end")
  )
  cat("\n=== Protein Domain Information ===\n")
  print(as.data.frame(brca2_domains))
}, error = function(e) {
  cat("\nNote: Protein domain info not available in this EnsDb version.\n")
  cat("Use UniProt (https://www.uniprot.org/uniprot/P51587) for domain info.\n")
})

# ---- STEP 10: Print canonical protein sequence -------------
cat("\n=== Canonical Protein (longest) Sequence Preview ===\n")
longest_prot <- brca2_prot_df[which.max(brca2_prot_df$protein_length), ]
cat("Protein ID:", longest_prot$protein_id, "\n")
cat("Length:", longest_prot$protein_length, "aa\n")
cat("First 60 aa:", substr(as.character(longest_prot$protein_sequence), 1, 60), "...\n")

# ---- STEP 11: Export results --------------------------------
# Save full protein table (without long sequences)
output_df <- brca2_prot_df[, c("protein_id", "tx_id", "gene_id", "gene_name",
                                 "protein_length", "uniprot_id",
                                 "uniprot_db", "uniprot_mapping_type")]
write.csv(output_df, file = "BRCA2_proteins.csv", row.names = FALSE)

# Save FASTA format for sequences
fasta_lines <- c()
for (i in seq_len(nrow(brca2_prot_df))) {
  header <- paste0(">", brca2_prot_df$protein_id[i],
                   " | tx:", brca2_prot_df$tx_id[i],
                   " | gene:BRCA2 | length:", brca2_prot_df$protein_length[i], "aa")
  seq    <- as.character(brca2_prot_df$protein_sequence[i])
  # Wrap sequence at 60 characters per line
  seq_wrapped <- paste(
    regmatches(seq, gregexpr(".{1,60}", seq))[[1]],
    collapse = "\n"
  )
  fasta_lines <- c(fasta_lines, header, seq_wrapped, "")
}
writeLines(fasta_lines, con = "BRCA2_proteins.fasta")

cat("\nResults saved to:\n  BRCA2_proteins.csv\n  BRCA2_proteins.fasta\n")

# =============================================================
# EXPECTED OUTPUT for BRCA2 (EnsDb.Hsapiens.v86):
#   Canonical protein:  ENSP00000369497
#   UniProt accession:  P51587 (BRCA2_HUMAN, Swiss-Prot)
#   Canonical length:   3418 amino acids (~384 kDa)
#   Multiple isoforms from alternative transcripts
# =============================================================
