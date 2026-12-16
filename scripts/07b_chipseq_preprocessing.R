# Filter ChIP-seq peaks and harmonize coordinates to GRCh37

source("scripts/common.R")
suppressPackageStartupMessages({
    library(GenomicRanges)
    library(rtracklayer)
    library(GenomeInfoDb)
})

# Verify genome builds
stopifnot(config$chipseq_build == "GRCh38", config$genome == "GRCh37")

input_dir <- config$chipseq_dir
output_dir <- config$chipseq_processed_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

autosomes <- paste0("chr", 1:22)
chain <- import.chain(config$chain)
blacklist <- import(config$blacklist, format = "BED")
seqlevelsStyle(blacklist) <- "UCSC"

# Identify ChIP-seq peak files
peak_files <- list.files(input_dir, pattern = "\\.bed$", full.names = TRUE)

if (length(peak_files) != 29)
    stop("Expected 29 ChIP-seq BED files")

# Verify that all required histone marks and time points are available
required_files <- unlist(lapply(config$chipseq_marks, function(mark) {
    paste0(mark, "_h", config$chipseq_hours, ".bed")
}))

missing_files <- setdiff(required_files, basename(peak_files))

if (length(missing_files))
    stop("Missing peak files: ", paste(missing_files, collapse = ", "))

qc <- list()

# Process each ChIP-seq peak set independently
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

    # Convert GRCh38 coordinates to GRCh37
    lifted <- liftOver(peaks, chain)
    n_mappings <- lengths(lifted)
    peaks_hg19 <- unlist(lifted[n_mappings == 1], use.names = FALSE)
    n_unique <- length(peaks_hg19)

    # Retain autosomal intervals after liftOver
    peaks_hg19 <- peaks_hg19[as.character(seqnames(peaks_hg19)) %in% autosomes]

    # Merge overlapping and adjacent intervals
    peaks_hg19 <- reduce(peaks_hg19, ignore.strand = TRUE)
    stopifnot(length(peaks_hg19) > 0)

    # Export GRCh37 coordinates in BED format
    export(peaks_hg19, file.path(output_dir, filename), format = "BED")

    # Collect peak-level filtering and liftOver statistics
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

# Save QC statistics for individual peak sets
qc_table <- rbindlist(qc)
write_tsv(qc_table, "results/qc/chipseq_preprocessing.tsv")

# Report aggregate filtering statistics
cat("\n=== ChIP-seq preprocessing ===\n")
cat("Peak sets:", nrow(qc_table), "\n")
cat("Input peaks:", sum(qc_table$n_input), "\n")
cat("Non-autosomal peaks excluded:", sum(qc_table$n_input - qc_table$n_autosomal), "\n")
cat("Blacklist-overlapping peaks excluded:", sum(qc_table$n_blacklist_removed), "\n")

cat("\n=== LiftOver ===\n")
cat("Unmapped peaks:", sum(qc_table$n_unmapped), "\n")
cat("Multiple mappings:", sum(qc_table$n_multiple_mappings), "\n")
cat("Uniquely mapped peaks:", sum(qc_table$n_unique), "\n")
cat(sprintf("Overall unique mapping rate: %.2f%%\n",
    100 * sum(qc_table$n_unique) / sum(qc_table$n_after_blacklist)))

cat("\nUnique mapping rates across peak sets (%):\n")
print(round(summary(100 * qc_table$unique_mapping_rate), 2))

cat("\nMerged autosomal intervals across peak sets:", sum(qc_table$n_final), "\n")

# === ChIP-seq preprocessing ===
# Peak sets: 29
# Input peaks: 1102759
# Non-autosomal peaks excluded: 56239
# Blacklist-overlapping peaks excluded: 9752

# === LiftOver ===
# Unmapped peaks: 1411
# Multiple mappings: 11158
# Uniquely mapped peaks: 1024199
# Overall unique mapping rate: 98.79%

# Unique mapping rates across peak sets (%):
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
#   95.86   97.65   98.52   98.04   98.66   99.45

# Merged autosomal intervals across peak sets: 1024162