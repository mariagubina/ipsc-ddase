# Construct candidate regulatory triplets and integrate experimental evidence

source("scripts/common.R")

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load informative SNP-gene pairs and regulatory annotations
pairs <- read_tsv(file.path(input_dir, "informative_pairs.tsv"))
reg <- read_tsv(file.path(input_dir, "regulatory_snps.tsv"))
genes <- read_tsv("intermediate/genes.tsv")
expr <- read_tsv("results/qc/expression_gene_annotation.tsv")

# Load integrated SNP-TF and TF-target annotations
snp_tf <- read_tsv(file.path(
    input_dir, "snp_tf_experimental_annotation.tsv"
))

tf_gene <- read_tsv(file.path(
    input_dir, "tflink_tf_target_annotation.tsv"
))

hits <- read_tsv(file.path(input_dir, "motif_hits_mapped.tsv"))

require_columns(pairs, c("rsnp", "gene_id", "n_donors"))
require_columns(reg, c(
    "variant_id", "gene_id", "rsid", "chrom", "pos", "ref", "alt"
))
require_columns(genes, c("gene_id", "symbol", "biotype"))
require_columns(expr, c("gene_id", "gtf_symbol"))

require_columns(snp_tf, c(
    "rsnp", "tf_gene_id", "providerId",
    "motif_delta", "effect", "direction_conflict",
    "remap_support", "significant_asb", "mbr_asb_concordant"
))

require_columns(tf_gene, c(
    "tf_gene_id", "target_gene_id", "tflink_support"
))

stopifnot(
    !anyDuplicated(pairs[, .(rsnp, gene_id)]),
    !anyDuplicated(snp_tf[, .(rsnp, tf_gene_id)]),
    !anyDuplicated(tf_gene[, .(tf_gene_id, target_gene_id)]),
    !anyDuplicated(genes$gene_id),
    !anyDuplicated(expr$gene_id),
    all(pairs$n_donors >= qc$min_het_donors),
    all(snp_tf$rsnp %in% pairs$rsnp),
    all(snp_tf$tf_gene_id %in% expr$gene_id),
    all(pairs$gene_id %in% genes$gene_id)
)

# Recover the number of motif hits per SNP-TF pair
motif_counts <- hits[, .(
    n_motif_hits = .N
), by = .(
    rsnp = SNP_id,
    tf_gene_id
)]

stopifnot(fsetequal(
    motif_counts[, .(rsnp, tf_gene_id)],
    snp_tf[, .(rsnp, tf_gene_id)]
))

snp_tf <- merge(
    snp_tf, motif_counts,
    by = c("rsnp", "tf_gene_id")
)

# Combine informative SNP-gene and predicted SNP-TF interactions
triplets <- merge(
    pairs,
    snp_tf,
    by = "rsnp",
    allow.cartesian = TRUE
)

stopifnot(
    nrow(triplets) > 0L,
    !anyDuplicated(triplets[, .(rsnp, gene_id, tf_gene_id)])
)

n_triplets <- nrow(triplets)

# Verify TFLink coverage of the complete candidate pair set
setnames(tf_gene, "target_gene_id", "gene_id")

stopifnot(fsetequal(
    unique(triplets[, .(tf_gene_id, gene_id)]),
    tf_gene[, .(tf_gene_id, gene_id)]
))

# Attach TF-target regulatory interaction annotations
triplets <- merge(
    triplets, tf_gene,
    by = c("tf_gene_id", "gene_id"),
    all.x = TRUE
)

# Attach original regulatory SNP coordinates and allele identities
reg_annotation <- unique(reg[, .(
    rsnp = variant_id,
    gene_id,
    chrom,
    pos,
    ref,
    alt
)])

stopifnot(
    !anyDuplicated(reg_annotation[, .(rsnp, gene_id)])
)

triplets <- merge(
    triplets, reg_annotation,
    by = c("rsnp", "gene_id"),
    all.x = TRUE
)

# Attach target gene symbols and biotypes from the GTF annotation
triplets <- merge(
    triplets,
    genes[, .(
        gene_id,
        target_symbol = symbol,
        biotype
    )],
    by = "gene_id",
    all.x = TRUE
)

# Attach TF gene symbols from the expression annotation
triplets <- merge(
    triplets,
    expr[, .(
        tf_gene_id = gene_id,
        tf_symbol = gtf_symbol
    )],
    by = "tf_gene_id",
    all.x = TRUE
)

# Validate complete integration of candidate annotations
stopifnot(
    nrow(triplets) == n_triplets,
    !anyDuplicated(triplets[, .(rsnp, gene_id, tf_gene_id)]),
    !anyNA(triplets$remap_support),
    !anyNA(triplets$significant_asb),
    !anyNA(triplets$adastra_status),
    !anyNA(triplets$tflink_support),
    !anyNA(triplets$biotype),
    !anyNA(triplets$tf_symbol),
    !anyNA(triplets$chrom),
    !anyNA(triplets$pos),
    !anyNA(triplets$ref),
    !anyNA(triplets$alt),
    all(is.finite(triplets$motif_delta))
)

expected_ids <- paste(
    sub("^chr", "", triplets$chrom),
    triplets$pos,
    triplets$ref,
    triplets$alt,
    sep = "_"
)

stopifnot(identical(triplets$rsnp, expected_ids))

# Define experimental evidence indicators
triplets[, ada_support := significant_asb]

triplets[, ada_concordant :=
    ada_support & mbr_asb_concordant %in% TRUE]

# Define evidence-based candidate subsets without filtering triplets
triplets[, `:=`(
    set_A = TRUE,
    set_B = remap_support | ada_support,
    set_C = (remap_support | ada_support) & tflink_support,
    set_D = ada_concordant,
    set_E = remap_support & ada_concordant & tflink_support
)]

# Assign deterministic triplet identifiers
setorder(triplets, rsnp, gene_id, tf_gene_id)

triplets[, triplet_id := sprintf("T%07d", seq_len(.N))]

setcolorder(triplets, c(
    "triplet_id", "rsnp", "rsid",
    "chrom", "pos", "ref", "alt",
    "gene_id", "target_symbol", "biotype",
    "tf_gene_id", "tf_symbol",
    "n_donors", "motif_delta", "effect",
    "providerId", "n_motif_hits", "n_motif_models",
    "direction_conflict"
))

# Save the complete candidate set for statistical modeling
write_tsv(
    triplets,
    file.path(input_dir, "candidate_triplets.tsv")
)

# Summarize evidence-based candidate subsets
summarize_set <- function(x) {
    data.table(
        n_triplets = nrow(x),
        pct_triplets = round(100 * nrow(x) / nrow(triplets), 2),
        n_snps = uniqueN(x$rsnp),
        n_tfs = uniqueN(x$tf_gene_id),
        n_genes = uniqueN(x$gene_id),
        n_snp_tf = uniqueN(x[, .(rsnp, tf_gene_id)]),
        n_tf_gene = uniqueN(x[, .(tf_gene_id, gene_id)])
    )
}

subset_summary <- rbindlist(list(
    "A: All motifbreakR" =
        summarize_set(triplets),
    "B: ReMap OR ADASTRA" =
        summarize_set(triplets[set_B == TRUE]),
    "C: B AND TFLink" =
        summarize_set(triplets[set_C == TRUE]),
    "D: Concordant ASB" =
        summarize_set(triplets[set_D == TRUE]),
    "E: ReMap AND D AND TFLink" =
        summarize_set(triplets[set_E == TRUE])
), idcol = "subset")

write_tsv(
    subset_summary,
    file.path(qc_dir, "candidate_subset_summary.tsv")
)

# Summarize combinations of experimental annotations
overlap <- triplets[, .(
    n_triplets = .N,
    n_snps = uniqueN(rsnp),
    n_tfs = uniqueN(tf_gene_id),
    n_genes = uniqueN(gene_id)
), by = .(
    remap_support,
    ada_support,
    tflink_support
)]

overlap[, pct := round(100 * n_triplets / nrow(triplets), 2)]

setorder(overlap, -n_triplets)

write_tsv(
    overlap,
    file.path(qc_dir, "experimental_evidence_overlap.tsv")
)

# Summarize individual evidence sources
evidence_summary <- data.table(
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
        sum(triplets$remap_support),
        sum(triplets$ada_support),
        sum(triplets$ada_concordant),
        sum(triplets$tflink_support),
        sum(triplets$tflink_small_scale %in% TRUE),
        sum(
            triplets$remap_support |
            triplets$ada_support |
            triplets$tflink_support
        ),
        sum(
            triplets$remap_support &
            triplets$ada_support &
            triplets$tflink_support
        )
    )
)

evidence_summary[, pct :=
    round(100 * n_triplets / nrow(triplets), 2)]

write_tsv(
    evidence_summary,
    file.path(qc_dir, "triplet_evidence_summary.tsv")
)

# Summarize triplets and experimental evidence by target gene biotype
biotype_summary <- triplets[, .(
    n_triplets = .N,
    n_snps = uniqueN(rsnp),
    n_tfs = uniqueN(tf_gene_id),
    n_genes = uniqueN(gene_id),
    remap_supported = sum(remap_support),
    adastra_supported = sum(ada_support),
    adastra_concordant = sum(ada_concordant),
    tflink_supported = sum(tflink_support),
    median_donors = as.numeric(median(n_donors))
), by = biotype]

write_tsv(
    biotype_summary,
    file.path(qc_dir, "candidate_triplet_biotypes.tsv")
)

# Summarize predicted motif effects
effect_summary <- triplets[, .(
    n_triplets = .N,
    direction_conflicts = sum(direction_conflict),
    remap_supported = sum(remap_support),
    adastra_supported = sum(ada_support),
    tflink_supported = sum(tflink_support)
), by = effect]

write_tsv(
    effect_summary,
    file.path(qc_dir, "candidate_triplet_motif_effects.tsv")
)

# Summarize informative donor counts per triplet
thresholds <- sort(unique(c(
    qc$min_het_donors, 20L, 25L, 30L, 40L, 50L
)))

donor_summary <- data.table(
    min_donors = thresholds,
    n_triplets = vapply(
        thresholds,
        function(n) sum(triplets$n_donors >= n),
        integer(1)
    )
)

donor_summary[, pct :=
    round(100 * n_triplets / nrow(triplets), 2)]

write_tsv(
    donor_summary,
    file.path(qc_dir, "candidate_triplet_donor_coverage.tsv")
)

# Report candidate triplet statistics
cat("\n=== Final candidate triplets ===\n")
cat("Triplets:", nrow(triplets), "\n")
cat("Regulatory SNPs:", uniqueN(triplets$rsnp), "\n")
cat("Target genes:", uniqueN(triplets$gene_id), "\n")
cat("TF genes:", uniqueN(triplets$tf_gene_id), "\n")

cat("\n=== Candidate subsets ===\n")
print(subset_summary)

cat("\n=== Experimental evidence combinations ===\n")
print(overlap)

cat("\n=== Individual evidence sources ===\n")
print(evidence_summary)

cat("\n=== Target gene biotypes ===\n")
print(biotype_summary)

cat("\n=== Predicted motif effects ===\n")
print(effect_summary)

cat("\n=== Informative donors per triplet ===\n")
print(summary(triplets$n_donors))
cat("SD:", sd(triplets$n_donors), "\n")

cat("\n=== Triplets by minimum donor count ===\n")
print(donor_summary)

# Final candidate triplets
# Triplets: 18339
# Regulatory SNPs: 4060
# Target genes: 2140
# TF genes: 515
# Unique SNP-TF pairs: 17584
# Unique TF-target pairs: 17671

# Evidence-based candidate subsets
# A: 18339 (100.00%)
# B:  3860 (21.05%)
# C:  2381 (12.98%)
# D:    79 (0.43%)
# E:    60 (0.33%)

# Individual evidence sources
# ReMap: 3847 (20.98%)
# Significant ASB: 91 (0.50%)
# Concordant ASB: 79 (0.43%)
# TFLink: 4677 (25.50%)
# TFLink small-scale: 11 (0.06%)
# At least one database: 6156 (33.57%)
# All three databases: 69 (0.38%)

# Target gene biotypes
# Biotype        Triplets  Genes  ReMap  ASB  Concordant  TFLink
# protein_coding    17792   2086   3742   87          75    4675
# antisense           306     29     53    3           3       2
# lincRNA             241     25     52    1           1       0

# Predicted motif effects
# Strong: 14000 (76.34%)
# Weak: 4339 (23.66%)
# Direction conflicts: 21 (0.11%)

# Informative donors per triplet
# Min:    15.00
# Q1:     19.00
# Median: 24.00
# Mean:   25.99
# SD:      8.47
# Q3:     32.00
# Max:    55.00

# Triplets by minimum donor count
# >= 15: 18339 (100.00%)
# >= 20: 13194 (71.95%)
# >= 25:  8974 (48.93%)
# >= 30:  5907 (32.21%)
# >= 40:  1551 (8.46%)
# >= 50:    65 (0.35%)