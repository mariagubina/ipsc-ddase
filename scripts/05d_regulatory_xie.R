# Construct promoter regulatory regions using chromatin accessibility and histone marks

source("scripts/common.R")
suppressPackageStartupMessages(library(GenomicRanges))

input_dir <- "intermediate/v3"
chip_dir <- config$chipseq_processed_dir
output_dir <- "intermediate/regulatory"
hours <- config$chipseq_hours

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Read BED coordinates into a GRanges object
read_bed <- function(path) {
    intervals <- fread(path, header = FALSE, select = 1:3)
    setnames(intervals, c("chrom", "start", "end"))

    stopifnot(
        all(intervals$start >= 0),
        all(intervals$end > intervals$start)
    )

    GRanges(
        seqnames = sub("^chr", "", intervals$chrom),
        ranges = IRanges(start = intervals$start + 1, end = intervals$end)
    )
}

# Load promoter coordinates and gene biotypes
promoters <- fread("intermediate/promoters.bed", header = FALSE)
setnames(promoters, c("chrom", "start", "end", "gene_id"))

genes <- read_tsv("intermediate/genes.tsv")

stopifnot(
    !anyDuplicated(genes$gene_id),
    !anyDuplicated(promoters$gene_id),
    setequal(promoters$gene_id, genes$gene_id)
)

promoter_gr <- GRanges(
    seqnames = as.character(promoters$chrom),
    ranges = IRanges(start = promoters$start + 1, end = promoters$end)
)

# Load pooled epigenomic annotations
atac <- reduce(read_bed(file.path(input_dir, "ATAC.bed")))
h3k27ac <- reduce(read_bed(file.path(input_dir, "H3K27ac.bed")))
h3k4me3 <- reduce(read_bed(file.path(input_dir, "H3K4me3.bed")))

# Construct pooled regulatory annotations
full_union <- reduce(c(atac, h3k27ac, h3k4me3))
promoter_pooled <- intersect(h3k4me3, union(h3k27ac, atac))

# Construct regulatory regions at individual differentiation time points
temporal_regions <- list()

for (hour in hours) {
    ac <- read_bed(file.path(chip_dir, paste0("H3K27ac_h", hour, ".bed")))
    me <- read_bed(file.path(chip_dir, paste0("H3K4me3_h", hour, ".bed")))

    # Require H3K4me3 with contemporaneous H3K27ac or pooled ATAC support
    temporal_regions[[as.character(hour)]] <- intersect(me, union(ac, atac))
}

# Combine supported regions across differentiation time points
promoter_temporal <- reduce(do.call(c, unname(temporal_regions)))

# Define alternative regulatory annotation strategies
peak_sets <- list(
    ATAC = atac,
    Full_union = full_union,
    Promoter_pooled = promoter_pooled,
    Promoter_temporal = promoter_temporal
)

region_summary <- list()
biotype_summary <- list()

# Intersect epigenomic regions with annotated promoters
for (name in names(peak_sets)) {
    message("Constructing promoter regions: ", name)

    peaks <- peak_sets[[name]]
    hits <- findOverlaps(promoter_gr, peaks, ignore.strand = TRUE)
    promoter_idx <- queryHits(hits)
    peak_idx <- subjectHits(hits)

    regions <- data.table(
        chrom = as.character(seqnames(promoter_gr[promoter_idx])),
        start = pmax(start(promoter_gr[promoter_idx]), start(peaks[peak_idx])) - 1L,
        end = pmin(end(promoter_gr[promoter_idx]), end(peaks[peak_idx])),
        gene_id = promoters$gene_id[promoter_idx]
    )

    regions <- unique(regions)
    setorder(regions, chrom, start, end, gene_id)
    stopifnot(nrow(regions) > 0)

    # Export gene-associated regulatory intervals in BED format
    fwrite(regions, file.path(output_dir, paste0(name, ".bed")),
           sep = "\t", col.names = FALSE)

    # Summarize promoter-associated regulatory intervals
    region_summary[[name]] <- data.table(
        annotation = name,
        n_intervals = nrow(regions),
        n_genes = uniqueN(regions$gene_id),
        total_bp = sum(regions$end - regions$start)
    )

    # Summarize regulatory annotation coverage by gene biotype
    supported_genes <- unique(regions[, .(gene_id)])
    supported_genes <- merge(
        supported_genes, genes[, .(gene_id, biotype)], by = "gene_id"
    )

    biotype_summary[[name]] <- supported_genes[, .(
        annotation = name,
        n_genes = .N
    ), by = biotype]
}

# Save regulatory region statistics
qc_table <- rbindlist(region_summary)
qc_table[, total_Mb := total_bp / 1e6]
qc_table[, relative_to_ATAC := total_bp / total_bp[annotation == "ATAC"]]

write_tsv(qc_table, "results/qc/regulatory_regions.tsv")

# Calculate the fraction of supported genes within each biotype
biotype_table <- rbindlist(biotype_summary)
biotype_totals <- genes[, .(n_annotated = .N), by = biotype]

biotype_table <- merge(biotype_table, biotype_totals, by = "biotype")
biotype_table[, supported_pct := 100 * n_genes / n_annotated]

write_tsv(biotype_table, "results/qc/regulatory_regions_biotypes.tsv")

# Report regulatory annotation statistics
cat("\n=== Regulatory region summary ===\n")
print(qc_table[, .(
    annotation, n_intervals, n_genes,
    total_Mb = round(total_Mb, 2),
    relative_to_ATAC = round(relative_to_ATAC, 3)
)])

cat("\n=== Supported genes by biotype ===\n")
print(dcast(biotype_table, annotation ~ biotype, value.var = "n_genes"))

cat("\n=== Supported genes within each biotype (%) ===\n")
print(dcast(
    biotype_table[, .(annotation, biotype, supported_pct = round(supported_pct, 2))],
    annotation ~ biotype, value.var = "supported_pct"
))

# === Regulatory region summary ===
#           annotation n_intervals n_genes total_Mb relative_to_ATAC
#               <char>       <int>   <int>    <num>            <num>
# 1:              ATAC       23661   20182    15.22            1.000
# 2:        Full_union       25711   21833    23.34            1.534
# 3:   Promoter_pooled       15932   15101    13.74            0.903
# 4: Promoter_temporal       15907   15086    13.67            0.898

# === Supported genes by biotype ===
# Key: <annotation>
#           annotation antisense lincRNA protein_coding
#               <char>     <int>   <int>          <int>
# 1:              ATAC      2742    2881          14559
# 2:        Full_union      3092    3357          15384
# 3:   Promoter_pooled      1639    1066          12396
# 4: Promoter_temporal      1636    1064          12386

# === Supported genes within each biotype (%) ===
# Key: <annotation>
#           annotation antisense lincRNA protein_coding
#               <char>     <num>   <num>          <num>
# 1:              ATAC     53.16   41.56          75.00
# 2:        Full_union     59.95   48.43          79.25
# 3:   Promoter_pooled     31.78   15.38          63.86
# 4: Promoter_temporal     31.72   15.35          63.81