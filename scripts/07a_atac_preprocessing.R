# Filter ATAC-seq peaks and harmonize coordinates to GRCh37

source("scripts/common.R")
suppressPackageStartupMessages({
    library(GenomicRanges)
    library(rtracklayer)
    library(GenomeInfoDb)
})

# Verify genome builds
stopifnot(config$atac_build == "GRCh38", config$genome == "GRCh37")

# Load ATAC-seq peaks and the GRCh38 blacklist
peaks <- import(config$atac, format = "BED")
blacklist <- import(config$blacklist, format = "BED")

seqlevelsStyle(peaks) <- "UCSC"
seqlevelsStyle(blacklist) <- "UCSC"

# Remove peaks overlapping blacklist regions
n_input <- length(peaks)
peaks <- peaks[!overlapsAny(peaks, blacklist, ignore.strand = TRUE)]
n_filtered <- length(peaks)

cat("=== Blacklist filtering ===\n")
cat("Input peaks:", n_input, "\n")
cat("Excluded peaks:", n_input - n_filtered, "\n")
cat("Retained peaks:", n_filtered, "\n")
cat(sprintf("Retention rate: %.2f%%\n", 100 * n_filtered / n_input))

# Convert GRCh38 coordinates to GRCh37
chain <- import.chain(config$chain)
lifted <- liftOver(peaks, chain)
n_mappings <- lengths(lifted)

cat("\n=== LiftOver ===\n")
cat("Unmapped peaks:", sum(n_mappings == 0), "\n")
cat("Uniquely mapped peaks:", sum(n_mappings == 1), "\n")
cat("Multiple mappings:", sum(n_mappings > 1), "\n")
cat(sprintf("Unique mapping rate: %.2f%%\n", 100 * mean(n_mappings == 1)))

# Retain peaks with exactly one lifted interval
peaks <- unlist(lifted[n_mappings == 1], use.names = FALSE)

# Retain standard chromosomes and merge overlapping or adjacent intervals
peaks <- reduce(keepStandardChromosomes(peaks, pruning.mode = "coarse"))

# Restrict the analysis to autosomes
peaks <- peaks[as.character(seqnames(peaks)) %in% paste0("chr", 1:22)]
stopifnot(length(peaks) > 0)

# Export GRCh37 coordinates in BED format
export(peaks, "intermediate/atac_hg19.bed", format = "BED")

cat("\n=== Final ATAC annotation ===\n")
cat("Merged autosomal intervals:", length(peaks), "\n")
cat(sprintf("Total genomic coverage: %.2f Mb\n", sum(width(peaks)) / 1e6))

# === Blacklist filtering ===
# Input peaks: 253618
# Excluded peaks: 1624
# Retained peaks: 251994
# Retention rate: 99.36%

# === LiftOver ===
# Unmapped peaks: 456
# Uniquely mapped peaks: 250865
# Multiple mappings: 673
# Unique mapping rate: 99.55%

# === Final ATAC annotation ===
# Merged autosomal intervals: 238766
# Total genomic coverage: 119.46 Mb