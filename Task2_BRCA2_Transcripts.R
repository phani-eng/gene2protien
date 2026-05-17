# =============================================================
# TASK 2: List All Transcripts for BRCA2 Using ensembldb
# Gene: BRCA2 | Ensembl ID: ENSG00000139618
# =============================================================

# ---- STEP 1: Install required packages (run once) ----------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "ensembldb",
  "EnsDb.Hsapiens.v86",   # Ensembl v86 (hg38/GRCh38)
  "AnnotationFilter"
))

# ---- STEP 2: Load libraries --------------------------------
library(ensembldb)
library(EnsDb.Hsapiens.v86)
library(AnnotationFilter)

# ---- STEP 3: Load the EnsDb database -----------------------
edb <- EnsDb.Hsapiens.v86

# ---- STEP 4: Query transcripts for BRCA2 -------------------

# Method A: Using gene name
brca2_transcripts <- transcripts(
  edb,
  filter = GeneNameFilter("BRCA2"),
  columns = c(
    "tx_id",           # Transcript Ensembl ID
    "tx_name",         # Transcript name
    "tx_biotype",      # Biotype (protein_coding, lncRNA, etc.)
    "tx_seq_start",    # Transcript start position
    "tx_seq_end",      # Transcript end position
    "tx_cds_seq_start",# CDS start
    "tx_cds_seq_end",  # CDS end
    "gene_id",         # Gene Ensembl ID
    "gene_name",       # Gene name
    "seq_name",        # Chromosome
    "seq_strand"       # Strand
  )
)

# Method B: Using Ensembl Gene ID (more precise)
brca2_transcripts_byID <- transcripts(
  edb,
  filter = GeneIdFilter("ENSG00000139618"),
  columns = c(
    "tx_id", "tx_name", "tx_biotype",
    "tx_seq_start", "tx_seq_end",
    "tx_cds_seq_start", "tx_cds_seq_end",
    "gene_id", "gene_name", "seq_name", "seq_strand"
  )
)

# ---- STEP 5: View results ----------------------------------
cat("=== BRCA2 Transcripts ===\n")
cat("Total number of transcripts:", length(brca2_transcripts), "\n\n")

# Print as data frame for easier viewing
brca2_tx_df <- as.data.frame(brca2_transcripts)
print(brca2_tx_df)

# ---- STEP 6: Summary by biotype ----------------------------
cat("\n=== Transcript Biotype Summary ===\n")
biotype_table <- table(brca2_tx_df$tx_biotype)
print(biotype_table)

# ---- STEP 7: List only protein-coding transcripts ----------
cat("\n=== Protein-Coding Transcripts Only ===\n")
protein_coding_tx <- brca2_tx_df[brca2_tx_df$tx_biotype == "protein_coding", ]
cat("Number of protein-coding transcripts:", nrow(protein_coding_tx), "\n")
print(protein_coding_tx[, c("tx_id", "tx_name", "tx_seq_start", "tx_seq_end")])

# ---- STEP 8: Calculate transcript lengths ------------------
brca2_tx_df$tx_length <- brca2_tx_df$tx_seq_end - brca2_tx_df$tx_seq_start + 1
cat("\n=== Transcript Lengths (bp) ===\n")
print(brca2_tx_df[, c("tx_id", "tx_biotype", "tx_length")])

# ---- STEP 9: Save results to CSV ---------------------------
write.csv(
  brca2_tx_df,
  file = "BRCA2_transcripts.csv",
  row.names = FALSE
)
cat("\nResults saved to: BRCA2_transcripts.csv\n")

# ---- STEP 10: Get exon counts per transcript ---------------
cat("\n=== Exon Count per Transcript ===\n")
brca2_exons <- exons(
  edb,
  filter = GeneNameFilter("BRCA2"),
  columns = c("tx_id", "exon_id", "exon_rank")
)
exon_df <- as.data.frame(brca2_exons)
exon_counts <- table(exon_df$tx_id)
print(exon_counts)

# =============================================================
# EXPECTED OUTPUT SUMMARY for BRCA2 (EnsDb.Hsapiens.v86):
#   - Multiple transcripts with various biotypes
#   - Main protein-coding transcript: ENST00000380152 (canonical)
#   - Canonical transcript has 27 exons
# =============================================================
