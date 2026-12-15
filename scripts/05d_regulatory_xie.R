# Construct promoter regions using an adapted Xie et al. strategy
source("scripts/common.R")

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(data.table)
})

# Input parameters
input_dir <- "intermediate/v3"
chip_dir <- "reference/chipseq/peaks_hg19"
output_dir <- "intermediate/v3/xie"
hours <- c(0, 12, 24, 36, 48, 72)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read genomic intervals
read_bed <- function(path) {
  x <- fread(path, header = FALSE, select = 1:3)
  setnames(x, c("chrom", "start", "end"))

  GRanges(
    seqnames = sub("^chr", "", x$chrom),
    ranges = IRanges(start = x$start + 1, end = x$end)
  )
}

# Read promoter annotation
promoters <- fread("intermediate/promoters.bed", header = FALSE)
setnames(promoters, c("chrom", "start", "end", "gene_id"))

promoter_gr <- GRanges(
  seqnames = as.character(promoters$chrom),
  ranges = IRanges(start = promoters$start + 1, end = promoters$end)
)

# Read consolidated epigenomic annotations
atac <- reduce(read_bed(file.path(input_dir, "ATAC.bed")))
h3k27ac <- reduce(read_bed(file.path(input_dir, "H3K27ac.bed")))
h3k4me3 <- reduce(read_bed(file.path(input_dir, "H3K4me3.bed")))

# Construct pooled regulatory regions
full_union <- reduce(c(atac, h3k27ac, h3k4me3))
xie_pooled <- intersect(h3k4me3, union(h3k27ac, atac))

# Construct regulatory regions at individual time points
temporal_regions <- list()

for (hour in hours) {
  message("Processing: ", hour, " h")

  ac <- read_bed(file.path(chip_dir, paste0("H3K27ac_h", hour, ".bed")))
  me <- read_bed(file.path(chip_dir, paste0("H3K4me3_h", hour, ".bed")))

  # Require H3K4me3 with H3K27ac or consolidated ATAC support
  temporal_regions[[as.character(hour)]] <- intersect(
    me, union(ac, atac)
  )
}

# Combine supported regions across time
xie_temporal <- reduce(do.call(c, unname(temporal_regions)))

# Define annotation strategies
peak_sets <- list(
  ATAC = atac,
  Full_union = full_union,
  Xie_pooled = xie_pooled,
  Xie_temporal = xie_temporal
)

# Intersect regulatory regions with promoters
qc <- list()

for (name in names(peak_sets)) {
  message("Constructing promoter regions: ", name)

  peaks <- peak_sets[[name]]
  hits <- findOverlaps(promoter_gr, peaks, ignore.strand = TRUE)
  q <- queryHits(hits)
  s <- subjectHits(hits)

  regions <- data.table(
    chrom = as.character(seqnames(promoter_gr[q])),
    start = pmax(start(promoter_gr[q]), start(peaks[s])) - 1L,
    end = pmin(end(promoter_gr[q]), end(peaks[s])),
    gene_id = promoters$gene_id[q]
  )

  regions <- unique(regions)
  setorder(regions, chrom, start, end, gene_id)

  # Export promoter BED
  fwrite(regions, file.path(output_dir, paste0(name, ".bed")),
         sep = "\t", col.names = FALSE)

  # Collect QC statistics
  qc[[name]] <- data.table(
    annotation = name,
    n_intervals = nrow(regions),
    n_genes = uniqueN(regions$gene_id),
    total_bp = sum(regions$end - regions$start)
  )
}

# Export quality control statistics
qc_table <- rbindlist(qc)
qc_table[, total_Mb := total_bp / 1e6]
qc_table[, relative_to_ATAC := total_bp / total_bp[annotation == "ATAC"]]

write_tsv(qc_table, "results/qc/regulatory_regions_xie.tsv")

print(qc_table)