# Construct regulatory SNP–target gene–TF triplets.
# Use stable Ensembl IDs for TF identity.
# Retain the strongest predicted motif alteration
# for each SNP–TF combination.

source("scripts/common.R")

ase <- read_tsv("intermediate/v3/xie/oriented_ase_all_snps.tsv")
hits <- read_tsv("intermediate/v3/xie/motif_hits_mapped.tsv")
reg <- read_tsv("intermediate/v3/xie/regulatory_snps.tsv")
expr <- read_tsv("intermediate/logcpm.tsv")

# --------------------------------------------------
# 1. Identify SNP–gene pairs with longitudinal ASE
# --------------------------------------------------

pairs <- unique(
    ase[, .(rsnp, gene_id, n_donors)]
)

stopifnot(
    !anyDuplicated(pairs[, .(rsnp, gene_id)])
)

cat("Informative SNP-gene pairs:", nrow(pairs), "\n")

# --------------------------------------------------
# 2. Prepare mapped motif predictions
# --------------------------------------------------

hits[, variant_id := sub("^chr", "", SNP_id)]
hits[, variant_id := gsub(":", "_", variant_id)]

stopifnot(
    all(hits$variant_id %in% reg$variant_id)
)

# Retain TFs represented in the normalized matrix.
hits <- hits[tf_gene_id %in% expr$gene_id]

# Signed motif-score difference:
# positive = stronger predicted ALT binding
# negative = stronger predicted REF binding
hits[, motif_delta := pctAlt - pctRef]
hits[, abs_delta := abs(motif_delta)]

stopifnot(all(is.finite(hits$motif_delta)))

cat("Available motif hits:", nrow(hits), "\n")

# --------------------------------------------------
# 3. Collapse multiple motif models per SNP–TF
# --------------------------------------------------

# Record the number of predictions and whether
# different models predict opposite effects.
motif_qc <- hits[, .(
    n_motif_hits = .N,
    n_motif_models = uniqueN(providerId),
    direction_conflict =
        any(motif_delta > 0) &&
        any(motif_delta < 0)
), by = .(variant_id, tf_gene_id)]

# Deterministically select the largest absolute
# predicted motif-score change.
setorder(
    hits,
    variant_id,
    tf_gene_id,
    -abs_delta,
    providerId
)

best <- unique(
    hits,
    by = c("variant_id", "tf_gene_id")
)

best <- merge(
    best,
    motif_qc,
    by = c("variant_id", "tf_gene_id")
)

cat("Unique SNP-TF pairs:", nrow(best), "\n")

# --------------------------------------------------
# 4. Join motif predictions to target genes
# --------------------------------------------------

trip <- merge(
    pairs,
    best[, .(
        rsnp = variant_id,
        tf_gene_id,
        tf = geneSymbol,
        motif_delta,
        effect,
        providerId,
        n_motif_hits,
        n_motif_models,
        direction_conflict
    )],
    by = "rsnp",
    allow.cartesian = TRUE
)

# Attach regulatory SNP annotation.
annotation <- unique(
    reg[, .(
        rsnp = variant_id,
        gene_id,
        rsid,
        chrom,
        pos,
        ref,
        alt,
        symbol
    )]
)

trip <- merge(
    trip,
    annotation,
    by = c("rsnp", "gene_id")
)

# Attach the original expression gene symbol
# instead of the HOCOMOCO protein abbreviation.
tf_annotation <- read_tsv(
    "results/qc/expression_gene_annotation.tsv"
)

trip <- merge(
    trip,
    tf_annotation[, .(
        tf_gene_id = gene_id,
        tf_symbol = original_symbol
    )],
    by = "tf_gene_id"
)

stopifnot(
    nrow(trip) > 0,
    !anyDuplicated(
        trip[, .(rsnp, gene_id, tf_gene_id)]
    )
)

# --------------------------------------------------
# 5. Save final candidate testing units
# --------------------------------------------------

setorder(trip, rsnp, gene_id, tf_gene_id)

trip[, triplet_id := sprintf(
    "T%07d", seq_len(.N)
)]

write_tsv(
    trip,
    "intermediate/v3/xie/motif_triplets.tsv"
)

# --------------------------------------------------
# 6. QC summary
# --------------------------------------------------

cat("\n=== Final candidate triplets ===\n")

cat("Triplets:", nrow(trip), "\n")
cat("Regulatory SNPs:", uniqueN(trip$rsnp), "\n")
cat("Target genes:", uniqueN(trip$gene_id), "\n")
cat("TF genes:", uniqueN(trip$tf_gene_id), "\n")

cat("\n=== Motif effect ===\n")
print(trip[, .N, by = effect])

cat("\n=== Conflicting motif directions ===\n")
print(trip[, .N, by = direction_conflict])

cat("\n=== Informative donors per triplet ===\n")
print(summary(trip$n_donors))

cat("\n=== Triplets by minimum donor count ===\n")

for (n in c(15, 20, 25, 30, 40, 50)) {
    cat(
        ">=", n, "donors:",
        nrow(trip[n_donors >= n]), "\n"
    )
}

cat("\n=== Most frequently predicted TFs ===\n")

print(head(
    trip[, .N, by = tf_symbol][order(-N)],
    20
))

cat("\n=== Example triplets ===\n")

print(head(trip[, .(
    triplet_id,
    rsid,
    symbol,
    tf_symbol,
    motif_delta,
    n_donors
)], 15))

