# =============================================================
# TASK 4: Protein-to-Genome Map Files for All BRCA2 Proteins
# Gene: BRCA2 | Ensembl ID: ENSG00000139618
# Reference: ensembldb coordinate mapping vignette
# https://www.bioconductor.org/packages/release/bioc/vignettes/
#            ensembldb/inst/doc/coordinate-mapping.html
# =============================================================

# ---- STEP 1: Install required packages (run once) ----------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "ensembldb",
  "EnsDb.Hsapiens.v86",
  "AnnotationFilter",
  "IRanges",
  "GenomicRanges"
))

# ---- STEP 2: Load libraries --------------------------------
library(ensembldb)
library(EnsDb.Hsapiens.v86)
library(AnnotationFilter)
library(IRanges)
library(GenomicRanges)

# ---- STEP 3: Load the EnsDb database -----------------------
edb <- EnsDb.Hsapiens.v86

# ---- STEP 4: Get all protein IDs for BRCA2 -----------------
cat("=== Fetching BRCA2 proteins...\n")
brca2_proteins <- proteins(
  edb,
  filter = GeneNameFilter("BRCA2"),
  columns = c("protein_id", "tx_id", "gene_name", "protein_sequence")
)
brca2_prot_df <- as.data.frame(brca2_proteins)
brca2_prot_df$protein_length <- nchar(as.character(brca2_prot_df$protein_sequence))

cat("Found", nrow(brca2_prot_df), "protein(s) for BRCA2:\n")
print(brca2_prot_df[, c("protein_id", "tx_id", "protein_length")])

# ---- STEP 5: Core function - map one protein → genome ------
map_protein_to_genome <- function(protein_id, prot_length, edb) {
  cat("\n--- Mapping:", protein_id, "(length:", prot_length, "aa) ---\n")

  # Create IRanges covering the FULL protein (1 to end)
  # Coordinates are 1-based amino acid positions
  prot_range <- IRanges(start = 1, end = prot_length)
  names(prot_range) <- protein_id

  # Map protein coordinates → genome coordinates using ensembldb
  # genome_map returns GRanges with chr, start, end, strand for each exon
  genome_coords <- tryCatch({
    genomeToProtein(
      x = GRanges(
        seqnames = "13",           # BRCA2 is on chr13
        ranges   = IRanges(1, 1),  # placeholder; we use proteinToGenome below
        strand   = "+"
      )
    )
    # Correct function: proteinToGenome
    proteinToGenome(
      x   = prot_range,
      db  = edb
    )
  }, error = function(e) {
    cat("  Note: Using alternative mapping approach.\n")
    NULL
  })

  # Primary approach: proteinToGenome()
  prot_iranges <- IRanges(start = 1, end = prot_length,
                           names = protein_id)

  result <- proteinToGenome(x = prot_iranges, db = edb)
  return(result)
}

# ---- STEP 6: Map ALL BRCA2 proteins to genome --------------
cat("\n===== PROTEIN-TO-GENOME COORDINATE MAPPING =====\n")
cat("Mapping each protein's amino acid positions to genomic coordinates\n")
cat("(Each row = one exonic segment; protein spans multiple exons)\n\n")

all_maps <- list()

for (i in seq_len(nrow(brca2_prot_df))) {
  pid    <- brca2_prot_df$protein_id[i]
  plen   <- brca2_prot_df$protein_length[i]
  tx_id  <- brca2_prot_df$tx_id[i]

  # Build IRanges for the full-length protein
  prot_range        <- IRanges(start = 1, end = plen)
  names(prot_range) <- pid

  # Map protein → genome
  map_result <- tryCatch({
    proteinToGenome(x = prot_range, db = edb)
  }, error = function(e) {
    cat("  ERROR mapping", pid, ":", conditionMessage(e), "\n")
    NULL
  })

  if (!is.null(map_result) && length(map_result) > 0) {
    # map_result is a GRangesList; each element = one exonic chunk
    gr <- map_result[[1]]   # GRanges for this protein

    if (length(gr) > 0) {
      map_df <- as.data.frame(gr)
      map_df$protein_id  <- pid
      map_df$transcript_id <- tx_id
      map_df$aa_start    <- start(gr)      # These are actually genome coords
      map_df$aa_end      <- end(gr)

      # Add metadata from mcols if present
      mc <- mcols(gr)
      if (!is.null(mc)) {
        if ("prot_start" %in% colnames(mc))
          map_df$prot_aa_start <- mc$prot_start
        if ("prot_end" %in% colnames(mc))
          map_df$prot_aa_end   <- mc$prot_end
        if ("cds_ok" %in% colnames(mc))
          map_df$cds_ok        <- mc$cds_ok
      }

      all_maps[[pid]] <- map_df
      cat("  ✓", pid, "→", nrow(map_df), "genomic segments (exons)\n")
    } else {
      cat("  ✗", pid, "→ no mapping returned\n")
    }
  }
}

# ---- STEP 7: Combine all maps into one master table --------
if (length(all_maps) > 0) {
  master_map <- do.call(rbind, all_maps)
  rownames(master_map) <- NULL

  # Reorder columns for clarity
  col_order <- c("protein_id", "transcript_id",
                 "seqnames", "start", "end", "width", "strand",
                 "prot_aa_start", "prot_aa_end", "cds_ok")
  col_order <- col_order[col_order %in% colnames(master_map)]
  master_map <- master_map[, col_order]

  cat("\n===== MASTER PROTEIN-TO-GENOME MAP =====\n")
  print(master_map)

  # ---- STEP 8: Save individual files per protein -----------
  cat("\n=== Saving individual protein map files ===\n")

  for (pid in names(all_maps)) {
    safe_pid  <- gsub("\\.", "_", pid)  # make filename-safe
    filename  <- paste0("BRCA2_prot2genome_", safe_pid, ".csv")
    write.csv(all_maps[[pid]], file = filename, row.names = FALSE)
    cat("  Saved:", filename, "\n")
  }

  # Save master combined file
  write.csv(master_map,
            file = "BRCA2_all_proteins_to_genome_map.csv",
            row.names = FALSE)
  cat("  Saved: BRCA2_all_proteins_to_genome_map.csv\n")

  # ---- STEP 9: Save as BED format (for genome browsers) ----
  # BED format: chr, start (0-based), end, name, score, strand
  bed_df <- data.frame(
    chrom      = paste0("chr", master_map$seqnames),
    chromStart = master_map$start - 1,  # BED is 0-based
    chromEnd   = master_map$end,
    name       = paste0(master_map$protein_id,
                        if ("prot_aa_start" %in% colnames(master_map))
                          paste0("_aa", master_map$prot_aa_start,
                                 "-", master_map$prot_aa_end) else ""),
    score      = 0,
    strand     = master_map$strand
  )
  write.table(bed_df,
              file      = "BRCA2_proteins_genome_map.bed",
              sep       = "\t",
              quote     = FALSE,
              row.names = FALSE,
              col.names = FALSE)
  cat("  Saved: BRCA2_proteins_genome_map.bed (use in IGV!)\n")

} else {
  cat("No mapping results obtained. Check package installation.\n")
}

# ---- STEP 10: Also demonstrate genomeToProtein (reverse) ---
cat("\n===== BONUS: Genome-to-Protein (Reverse Mapping) =====\n")
cat("Example: What protein position does chr13:32,316,000 correspond to?\n")

example_genome_range <- GRanges(
  seqnames = "13",
  ranges   = IRanges(start = 32316000, end = 32316100),
  strand   = "+"
)

reverse_map <- tryCatch({
  genomeToProtein(x = example_genome_range, db = edb)
}, error = function(e) {
  cat("Note:", conditionMessage(e), "\n")
  NULL
})

if (!is.null(reverse_map) && length(reverse_map) > 0) {
  cat("Genome region chr13:32,316,000-32,316,100 maps to protein position:\n")
  print(as.data.frame(reverse_map[[1]]))
}

# =============================================================
# OUTPUT FILES CREATED:
#   BRCA2_prot2genome_ENSP<ID>.csv   - per-protein map (one per isoform)
#   BRCA2_all_proteins_to_genome_map.csv  - combined master map
#   BRCA2_proteins_genome_map.bed    - BED file (load into IGV)
#
# KEY NOTES:
#   - proteinToGenome() maps amino acid positions → chr13 coordinates
#   - Each row in the output = one exon segment
#   - BRCA2 canonical protein (3418 aa) spans 27 exons across ~84 kb
#   - The BED file can be loaded into IGV alongside the gene track
# =============================================================
