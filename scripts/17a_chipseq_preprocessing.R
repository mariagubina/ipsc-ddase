# Preprocess external ChIP-seq peak annotations
source("scripts/common.R")

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(rtracklayer)
  library(GenomeInfoDb)
})

# Input parameters
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Provide the path to the GRCh38 blacklist BED file.")
}

blacklist_path <- args[1]

input_dir <- "reference/chipseq/peaks_hg38"
output_dir <- "reference/chipseq/peaks_hg19"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

autosomes <- paste0("chr", 1:22)

chain <- import.chain(cfg$chain)
blacklist <- import(blacklist_path, format = "BED")

seqlevelsStyle(blacklist) <- "UCSC"

# Identify input files
peak_files <- list.files(input_dir, pattern = "\\.bed$", full.names = TRUE)

if (length(peak_files) != 29) {
  stop("Expected 29 ChIP-seq BED files.")
}

qc <- list()

# Process each peak set
for (path in peak_files) {
  filename <- basename(path)

  message("Processing: ", filename)

  peaks <- import(path, format = "BED")
  seqlevelsStyle(peaks) <- "UCSC"

  n_input <- length(peaks)

  # Retain autosomal peaks
  peaks <- peaks[as.character(seqnames(peaks)) %in% autosomes]
  n_autosomal <- length(peaks)

  # Remove peaks overlapping blacklist regions
  peaks <- peaks[!overlapsAny(peaks, blacklist, ignore.strand = TRUE)]
  n_filtered <- length(peaks)

  # Convert coordinates from GRCh38 to GRCh37
  lifted_peaks <- liftOver(peaks, chain)
  n_mappings <- lengths(lifted_peaks)
  peaks_hg19 <- unlist(lifted_peaks[n_mappings == 1], use.names = FALSE)
  n_unique <- length(peaks_hg19)

  # Retain autosomal intervals after liftOver
  peaks_hg19 <- peaks_hg19[as.character(seqnames(peaks_hg19)) %in% autosomes]

  # Merge overlapping and adjacent intervals
  peaks_hg19 <- reduce(peaks_hg19, ignore.strand = TRUE)

  # Export processed peaks
  export(peaks_hg19, file.path(output_dir, filename), format = "BED")

  # Collect quality control statistics
  qc[[filename]] <- data.table(
    file = filename,
    n_input = n_input,
    n_autosomal = n_autosomal,
    n_blacklist_removed = n_autosomal - n_filtered,
    n_after_blacklist = n_filtered,
    n_unmapped = sum(n_mappings == 0),
    n_multiple_mappings = sum(n_mappings > 1),
    n_unique = n_unique,
    unique_mapping_rate = mean(n_mappings == 1),
    n_final = length(peaks_hg19)
  )
}

# Export QC statistics
qc_table <- rbindlist(qc)
write_tsv(qc_table, "results/qc/chipseq_preprocessing.tsv")
print(qc_table)
