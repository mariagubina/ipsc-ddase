library(data.table)

base <- "intermediate/v3/xie"

# Load SNP-TF annotations: motifbreakR, ReMap and ADASTRA
snp_tf <- fread(file.path(
    base, "snp_tf_experimental_annotation.tsv"
))

# Load TF-target gene annotations
tf_gene <- fread(file.path(
    base, "tflink_tf_target_annotation.tsv"
))

# Load informative SNP-gene pairs
snp_gene <- unique(fread(
    file.path(base, "oriented_ase_all_snps.tsv"),
    select = c("rsnp", "gene_id")
))

# Validate unique interaction identifiers
stopifnot(
    nrow(snp_tf) == 17314L,
    nrow(tf_gene) == 17353L,
    !anyDuplicated(snp_tf[, .(rsnp, tf_gene_id)]),
    !anyDuplicated(tf_gene[, .(tf_gene_id, target_gene_id)])
)

# Construct SNP-TF-gene triplets
d <- merge(
    snp_gene, snp_tf,
    by = "rsnp",
    allow.cartesian = TRUE
)

setnames(tf_gene, "target_gene_id", "gene_id")

d <- merge(
    d, tf_gene,
    by = c("tf_gene_id", "gene_id"),
    all.x = TRUE
)

stopifnot(
    nrow(d) == 18012L,
    !anyDuplicated(d[, .(rsnp, tf_gene_id, gene_id)]),
    !anyNA(d$remap_support),
    !anyNA(d$adastra_status),
    !anyNA(d$tflink_support)
)

# Define experimental evidence
d[, ada_support := significant_asb == TRUE]

d[, ada_concordant :=
    ada_support & mbr_asb_concordant %in% TRUE
]

# Define candidate subsets
d[, `:=`(
    set_A = TRUE,
    set_B = remap_support | ada_support,
    set_C = (remap_support | ada_support) & tflink_support,
    set_D = ada_concordant,
    set_E = remap_support & ada_concordant & tflink_support
)]

# Add gene symbols
expr <- fread("results/qc/expression_gene_annotation.tsv")

d[, tf_symbol :=
    expr$original_symbol[match(tf_gene_id, expr$gene_id)]]

d[, target_symbol :=
    expr$original_symbol[match(gene_id, expr$gene_id)]]

# Summarize candidate subsets
summarize_set <- function(x) {
    data.table(
        n_triplets = nrow(x),
        pct_triplets = round(100 * nrow(x) / nrow(d), 2),
        n_snps = uniqueN(x$rsnp),
        n_tfs = uniqueN(x$tf_gene_id),
        n_genes = uniqueN(x$gene_id),
        n_snp_tf = uniqueN(x[, .(rsnp, tf_gene_id)]),
        n_tf_gene = uniqueN(x[, .(tf_gene_id, gene_id)])
    )
}

summary <- rbindlist(list(
    "A: All motifbreakR" =
        summarize_set(d),
    "B: ReMap OR ADASTRA" =
        summarize_set(d[set_B == TRUE]),
    "C: B AND TFLink" =
        summarize_set(d[set_C == TRUE]),
    "D: Concordant ASB" =
        summarize_set(d[set_D == TRUE]),
    "E: ReMap AND D AND TFLink" =
        summarize_set(d[set_E == TRUE])
), idcol = "subset")

cat("=== Candidate subsets ===\n")
print(summary)

# Summarize all evidence combinations
overlap <- d[, .(
    n_triplets = .N,
    n_snps = uniqueN(rsnp),
    n_tfs = uniqueN(tf_gene_id),
    n_genes = uniqueN(gene_id)
), by = .(
    remap_support,
    ada_support,
    tflink_support
)]

setorder(overlap, -n_triplets)

cat("\n=== Evidence combinations ===\n")
print(overlap)

cat("\n=== Individual annotation coverage ===\n")
print(data.table(
    annotation = c(
        "ReMap",
        "ADASTRA significant",
        "ADASTRA concordant",
        "TFLink",
        "TFLink small-scale",
        "At least one database",
        "All three databases"
    ),
    n_triplets = c(
        sum(d$remap_support),
        sum(d$ada_support),
        sum(d$ada_concordant),
        sum(d$tflink_support),
        sum(d$tflink_small_scale %in% TRUE),
        sum(d$remap_support | d$ada_support | d$tflink_support),
        sum(d$remap_support & d$ada_support & d$tflink_support)
    )
))

cat("\n=== motifbreakR effect categories ===\n")
print(d[, .(
    n_triplets = .N,
    remap_supported = sum(remap_support),
    ada_supported = sum(ada_support),
    tflink_supported = sum(tflink_support)
), by = effect])

cat("\n=== Triplets with strongest experimental support ===\n")
print(d[set_E == TRUE, .(
    rsnp, rsid, tf_symbol, target_symbol,
    motif_delta, asb_direction,
    fdr_ref19, fdr_alt19,
    tflink_small_scale
)])

# Save integrated annotations
setorder(d, rsnp, gene_id, tf_gene_id)

fwrite(
    d,
    file.path(base, "candidate_triplets_annotated.tsv"),
    sep = "\t"
)

fwrite(
    summary,
    "results/qc/xie/candidate_subset_summary.tsv",
    sep = "\t"
)

fwrite(
    overlap,
    "results/qc/xie/experimental_evidence_overlap.tsv",
    sep = "\t"
)

cat("\nIntegration completed successfully.\n")
