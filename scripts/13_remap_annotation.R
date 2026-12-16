# Annotate predicted SNP-TF interactions with ReMap binding evidence

source("scripts/common.R")

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load predicted SNP-TF interactions and expression gene annotation
hits <- read_tsv(file.path(input_dir, "motif_hits_mapped.tsv"))
expr <- read_tsv("results/qc/expression_gene_annotation.tsv")
vcf <- fread(file.path(input_dir, "informative_snps.vcf"), skip = "#CHROM")

require_columns(hits, c("SNP_id", "tf_gene_id"))
require_columns(expr, c("gene_id", "gtf_symbol"))

pairs <- unique(hits[, .(
    rsnp = SNP_id,
    tf_gene_id
)])

stopifnot(
    !anyDuplicated(expr$gene_id),
    !anyDuplicated(vcf$ID),
    all(pairs$rsnp %in% vcf$ID),
    all(pairs$tf_gene_id %in% expr$gene_id)
)

# Construct BED coordinates for candidate regulatory SNPs
variants <- vcf[ID %in% pairs$rsnp, .(
    chrom = get("#CHROM"),
    start = POS - 1L,
    end = POS,
    rsnp = ID
)]

stopifnot(
    !anyDuplicated(variants$rsnp),
    setequal(variants$rsnp, pairs$rsnp)
)

variant_bed <- file.path(input_dir, "remap_query_snps.bed")

fwrite(
    variants, variant_bed,
    sep = "\t", col.names = FALSE
)

# Intersect ReMap peaks with candidate regulatory SNPs
remap_path <- config$remap
overlap_path <- file.path(input_dir, "remap_peak_overlaps.tsv")
temporary <- paste0(overlap_path, ".tmp")

stopifnot(file.exists(remap_path))

cat("Intersecting ReMap peaks with candidate SNPs\n")

status <- system2(
    "bedtools",
    c(
        "intersect",
        "-a", shQuote(remap_path),
        "-b", shQuote(variant_bed),
        "-wa", "-wb"
    ),
    stdout = temporary
)

if (status != 0L)
    stop("ReMap intersection failed")

if (file.info(temporary)$size == 0)
    stop("No ReMap overlaps: verify genome assembly and chromosome names")

stopifnot(file.rename(temporary, overlap_path))

# Load ReMap peak overlaps
peaks <- fread(
    overlap_path,
    header = FALSE,
    sep = "\t",
    quote = ""
)

stopifnot(ncol(peaks) == 13L)

setnames(peaks, c(
    "peak_chr", "peak_start", "peak_end",
    "peak_name", "peak_score", "strand",
    "thick_start", "thick_end", "color",
    "snp_chr", "snp_start", "snp_end", "rsnp"
))

# Validate genomic overlaps and SNP coordinates
variant_idx <- match(peaks$rsnp, variants$rsnp)

stopifnot(
    !anyNA(variant_idx),
    all(peaks$peak_chr == peaks$snp_chr),
    all(peaks$snp_end - peaks$snp_start == 1L),
    all(peaks$peak_start < peaks$snp_end),
    all(peaks$peak_end > peaks$snp_start),
    all(peaks$snp_chr == variants$chrom[variant_idx]),
    all(peaks$snp_start == variants$start[variant_idx])
)

# Extract ReMap target names and biological contexts
peaks[, remap_target := sub(":.*$", "", peak_name)]

peaks[, biotypes := fifelse(
    grepl(":", peak_name, fixed = TRUE),
    sub("^[^:]*:", "", peak_name),
    ""
)]

targets <- sort(unique(peaks$remap_target))

# Map official ReMap target symbols to Ensembl gene IDs
valid_symbols <- intersect(
    targets,
    AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
)

candidate_list <- list()

if (length(valid_symbols) > 0L) {
    candidates <- as.data.table(suppressMessages(
        AnnotationDbi::select(
            org.Hs.eg.db,
            keys = valid_symbols,
            columns = "ENSEMBL",
            keytype = "SYMBOL"
        )
    ))

    candidates <- unique(
        candidates[!is.na(ENSEMBL) & nzchar(ENSEMBL)]
    )

    candidate_list <- split(
        candidates$ENSEMBL,
        candidates$SYMBOL
    )
}

# Resolve ReMap target identifiers
mapping <- rbindlist(lapply(targets, function(symbol) {
    ids <- sort(unique(candidate_list[[symbol]]))

    tf_gene_id <- NA_character_
    status <- "unmapped_symbol"

    if (length(ids) == 1L) {
        tf_gene_id <- ids
        status <- "unique_symbol"

    } else if (length(ids) > 1L) {
        status <- "ambiguous_symbol"

        available <- expr[gene_id %in% ids]

        if (
            nrow(available) == 1L &&
            isTRUE(available$gtf_symbol == symbol)
        ) {
            tf_gene_id <- available$gene_id
            status <- "rescued_expression_symbol"
        }
    }

    data.table(
        remap_target = symbol,
        tf_gene_id = tf_gene_id,
        mapping_status = status,
        candidates = paste(ids, collapse = ";")
    )
}))

stopifnot(!anyDuplicated(mapping$remap_target))

mapping[, candidate_tf :=
    !is.na(tf_gene_id) &
    tf_gene_id %in% pairs$tf_gene_id]

# Match ReMap targets to predicted transcription factors
matched <- merge(
    peaks,
    mapping[candidate_tf == TRUE, .(
        remap_target, tf_gene_id
    )],
    by = "remap_target"
)

matched <- merge(
    matched,
    pairs,
    by = c("rsnp", "tf_gene_id")
)

# Combine biological contexts represented in overlapping peaks
collapse_contexts <- function(x) {
    contexts <- trimws(
        unlist(strsplit(x, ",", fixed = TRUE))
    )

    paste(
        sort(unique(contexts[nzchar(contexts)])),
        collapse = ";"
    )
}

# Summarize experimental evidence for each SNP-TF pair
support <- matched[, .(
    remap_n_nr_peaks = uniqueN(
        paste(peak_chr, peak_start, peak_end, sep = ":")
    ),
    remap_targets = paste(
        sort(unique(remap_target)), collapse = ";"
    ),
    remap_biotypes = collapse_contexts(biotypes)
), by = .(rsnp, tf_gene_id)]

# Annotate all predicted pairs without excluding unsupported interactions
annotation <- merge(
    pairs,
    support,
    by = c("rsnp", "tf_gene_id"),
    all.x = TRUE
)

annotation[, remap_support := !is.na(remap_n_nr_peaks)]

annotation[remap_support == FALSE, `:=`(
    remap_n_nr_peaks = 0L,
    remap_targets = "",
    remap_biotypes = ""
)]

stopifnot(
    nrow(annotation) == nrow(pairs),
    !anyDuplicated(annotation[, .(rsnp, tf_gene_id)]),
    !anyNA(annotation$remap_support)
)

setorder(annotation, rsnp, tf_gene_id)

# Save ReMap identifier mapping and experimental annotation
write_tsv(
    mapping,
    file.path(qc_dir, "remap_target_mapping.tsv")
)

write_tsv(
    annotation,
    file.path(input_dir, "remap_snp_tf_annotation.tsv")
)

# Summarize ReMap target identifier mapping
mapping_summary <- mapping[, .(
    n_targets = .N,
    candidate_targets = sum(candidate_tf)
), by = mapping_status]

write_tsv(
    mapping_summary,
    file.path(qc_dir, "remap_mapping_summary.tsv")
)

# Summarize genomic overlaps and experimental support
summary <- data.table(
    metric = c(
        "Candidate SNP-TF pairs",
        "Candidate SNPs",
        "Candidate TF genes",
        "ReMap peak overlaps",
        "SNPs overlapping ReMap peaks",
        "ReMap targets",
        "Mapped ReMap targets",
        "Candidate TF genes in ReMap overlaps",
        "ReMap-supported SNP-TF pairs",
        "ReMap-supported SNPs",
        "ReMap-supported TF genes"
    ),
    count = c(
        nrow(pairs),
        uniqueN(pairs$rsnp),
        uniqueN(pairs$tf_gene_id),
        nrow(peaks),
        uniqueN(peaks$rsnp),
        length(targets),
        sum(!is.na(mapping$tf_gene_id)),
        uniqueN(mapping[candidate_tf == TRUE]$tf_gene_id),
        sum(annotation$remap_support),
        uniqueN(annotation[remap_support == TRUE]$rsnp),
        uniqueN(annotation[remap_support == TRUE]$tf_gene_id)
    )
)

write_tsv(summary, file.path(qc_dir, "remap_summary.tsv"))

# Summarize experimental support per transcription factor
tf_summary <- annotation[, .(
    n_pairs = .N,
    supported_pairs = sum(remap_support)
), by = tf_gene_id]

tf_summary[, tf_symbol :=
    expr$gtf_symbol[match(tf_gene_id, expr$gene_id)]]

tf_summary[, supported_pct :=
    round(100 * supported_pairs / n_pairs, 2)]

setorder(tf_summary, -supported_pairs)

write_tsv(
    tf_summary,
    file.path(qc_dir, "remap_tf_summary.tsv")
)

# Summarize biological contexts among supported interactions
contexts <- unlist(strsplit(
    annotation[remap_support == TRUE]$remap_biotypes,
    ";", fixed = TRUE
))

context_summary <- as.data.table(
    table(contexts[nzchar(contexts)])
)

setnames(context_summary, c("context", "n_pairs"))
setorder(context_summary, -n_pairs)

write_tsv(
    context_summary,
    file.path(qc_dir, "remap_context_summary.tsv")
)

# Report ReMap annotation statistics
cat("\n=== ReMap annotation summary ===\n")
print(summary)

cat("\n=== ReMap identifier mapping ===\n")
print(mapping_summary)

cat("\nSupported SNP-TF pairs (%):",
    round(100 * mean(annotation$remap_support), 2), "\n")

cat("\n=== Most frequently supported TFs ===\n")
print(head(tf_summary, 15))

cat("\n=== Most frequent biological contexts ===\n")
print(head(context_summary, 15))

# === ReMap annotation summary ===
#                                   metric   count
#                                   <char>   <int>
#  1:               Candidate SNP-TF pairs   17584
#  2:                       Candidate SNPs    4060
#  3:                   Candidate TF genes     515
#  4:                  ReMap peak overlaps 1067011
#  5:         SNPs overlapping ReMap peaks    4049
#  6:                        ReMap targets    1175
#  7:                 Mapped ReMap targets    1122
#  8: Candidate TF genes in ReMap overlaps     370
#  9:         ReMap-supported SNP-TF pairs    3631
# 10:                 ReMap-supported SNPs    1604
# 11:             ReMap-supported TF genes     257

# Supported SNP-TF pairs (%): 20.65