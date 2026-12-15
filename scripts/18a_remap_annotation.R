suppressPackageStartupMessages({
    library(data.table)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

base <- "intermediate/v3/xie"

# --------------------------------------------------
# 1. Load predicted SNP-TF pairs
# --------------------------------------------------

hits <- fread(file.path(base, "motif_hits_mapped.tsv"))
expr <- fread("results/qc/expression_gene_annotation.tsv")

hits[, rsnp := gsub(":", "_", sub("^chr", "", SNP_id))]

pairs <- unique(hits[, .(rsnp, tf_gene_id)])

stopifnot(
    nrow(pairs) == 17314L,
    uniqueN(pairs$rsnp) == 4015L,
    uniqueN(pairs$tf_gene_id) == 515L,
    !anyDuplicated(expr$gene_id)
)

# --------------------------------------------------
# 2. Load ReMap peak overlaps
# --------------------------------------------------

p <- fread(
    "reference/remap/snp_peak_overlaps.tsv",
    header = FALSE,
    sep = "\t",
    quote = ""
)

stopifnot(ncol(p) == 13L, nrow(p) == 1060115L)

setnames(p, c(
    "peak_chr", "peak_start", "peak_end",
    "peak_name", "peak_score", "strand",
    "thick_start", "thick_end", "color",
    "snp_chr", "snp_start", "snp_end", "rsnp"
))

# Validate genomic overlaps
stopifnot(
    all(p$peak_chr == p$snp_chr),
    all(p$snp_end - p$snp_start == 1L),
    all(p$peak_start < p$snp_end),
    all(p$peak_end > p$snp_start),
    all(p$rsnp %in% pairs$rsnp)
)

# Separate protein names and biological contexts
p[, remap_target := sub(":.*$", "", peak_name)]
p[, biotypes := fifelse(
    grepl(":", peak_name, fixed = TRUE),
    sub("^[^:]*:", "", peak_name),
    ""
)]

targets <- sort(unique(p$remap_target))

cat("=== ReMap overlaps ===\n")
cat("Peak overlaps:", nrow(p), "\n")
cat("SNPs with overlaps:", uniqueN(p$rsnp), "\n")
cat("ReMap targets:", length(targets), "\n")

# --------------------------------------------------
# 3. Map official gene symbols to Ensembl IDs
# --------------------------------------------------

valid_symbols <- intersect(
    targets,
    AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
)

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

mapping <- rbindlist(lapply(targets, function(s) {
    ids <- unique(candidate_list[[s]])

    tf_gene_id <- NA_character_
    status <- "unmapped_symbol"

    if (length(ids) == 1L) {
        tf_gene_id <- ids
        status <- "unique_symbol"
    } else if (length(ids) > 1L) {
        status <- "ambiguous_symbol"

        available <- expr[gene_id %in% ids]

        if (nrow(available) == 1L &&
            isTRUE(available$original_symbol == s)) {
            tf_gene_id <- available$gene_id
            status <- "rescued_expression_symbol"
        }
    }

    data.table(
        remap_target = s,
        tf_gene_id = tf_gene_id,
        mapping_status = status,
        candidates = paste(ids, collapse = ";")
    )
}))

stopifnot(!anyDuplicated(mapping$remap_target))

mapping[, candidate_tf := tf_gene_id %in% pairs$tf_gene_id]

cat("\n=== ReMap identifier mapping ===\n")
print(mapping[, .N, by = mapping_status])

cat("\n=== Predicted TFs represented in overlaps ===\n")
cat("TF genes:", uniqueN(mapping[candidate_tf == TRUE]$tf_gene_id), "\n")

# --------------------------------------------------
# 4. Match ReMap targets to predicted TFs
# --------------------------------------------------

z <- merge(
    p,
    mapping[candidate_tf == TRUE,
            .(remap_target, tf_gene_id)],
    by = "remap_target"
)

matched <- merge(
    z,
    pairs,
    by = c("rsnp", "tf_gene_id")
)

# Combine biological contexts
collapse_biotypes <- function(x) {
    x <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
    paste(sort(unique(x[nzchar(x)])), collapse = ";")
}

support <- matched[, .(
    remap_n_nr_peaks = uniqueN(
        paste(peak_chr, peak_start, peak_end, sep = ":")
    ),
    remap_targets = paste(
        sort(unique(remap_target)), collapse = ";"
    ),
    remap_biotypes = collapse_biotypes(biotypes)
), by = .(rsnp, tf_gene_id)]

# --------------------------------------------------
# 5. Annotate all predicted SNP-TF pairs
# --------------------------------------------------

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
    !anyDuplicated(annotation[, .(rsnp, tf_gene_id)])
)

# --------------------------------------------------
# 6. Save annotation and QC
# --------------------------------------------------

fwrite(
    mapping,
    "results/qc/xie/remap_target_mapping.tsv",
    sep = "\t"
)

fwrite(
    annotation,
    file.path(base, "remap_snp_tf_annotation.tsv"),
    sep = "\t"
)

# --------------------------------------------------
# 7. Summary
# --------------------------------------------------

cat("\n=== Experimental support ===\n")

print(annotation[, .(
    SNP_TF_pairs = .N,
    SNPs = uniqueN(rsnp),
    TF_genes = uniqueN(tf_gene_id)
), by = remap_support])

cat("\nSupported pairs (%):",
    round(100 * mean(annotation$remap_support), 2), "\n")

cat("\n=== Unresolved ReMap target names ===\n")
print(mapping[is.na(tf_gene_id), remap_target])

cat("\n=== Most frequently supported TFs ===\n")

top <- annotation[remap_support == TRUE,
                  .N, by = tf_gene_id][order(-N)]

top <- merge(top, expr[, .(
    tf_gene_id = gene_id,
    symbol = original_symbol
)], by = "tf_gene_id", all.x = TRUE)

print(head(top[order(-N)], 20))

cat("\n=== Biological contexts among supported pairs ===\n")

contexts <- unlist(strsplit(
    annotation[remap_support == TRUE]$remap_biotypes,
    ";", fixed = TRUE
))

print(head(sort(table(contexts[nzchar(contexts)]),
                decreasing = TRUE), 30))

cat("\n=== Stem-cell-related context names ===\n")

print(sort(unique(contexts[grepl(
    "ESC|iPSC|H1|H9|WA01|WA09|endoderm|pluripot|embryo|stem",
    contexts, ignore.case = TRUE
)])))

cat("\nReMap annotation completed successfully.\n")
