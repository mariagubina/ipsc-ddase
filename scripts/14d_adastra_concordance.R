# Integrate experimental binding evidence and evaluate allelic direction concordance

source("scripts/common.R")

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load motif predictions and experimental annotations
hits <- read_tsv(file.path(input_dir, "motif_hits_mapped.tsv"))
adastra <- read_tsv(file.path(input_dir, "adastra_snp_tf_annotation.tsv"))
remap <- read_tsv(file.path(input_dir, "remap_snp_tf_annotation.tsv"))

require_columns(hits, c(
    "SNP_id", "tf_gene_id", "providerId",
    "geneSymbol", "pctRef", "pctAlt", "effect"
))

require_columns(adastra, c(
    "rsnp", "tf_gene_id", "adastra_status",
    "asb_direction", "motif_fc_alt19",
    "adastra_motif_log_pref", "adastra_motif_log_palt"
))

require_columns(remap, c(
    "rsnp", "tf_gene_id", "remap_support"
))

# Validate candidate interaction identifiers
hits[, rsnp := SNP_id]

pairs <- unique(hits[, .(rsnp, tf_gene_id)])
key_columns <- c("rsnp", "tf_gene_id")

stopifnot(
    nrow(pairs) > 0L,
    !anyDuplicated(adastra[, ..key_columns]),
    !anyDuplicated(remap[, ..key_columns]),
    fsetequal(pairs, adastra[, ..key_columns]),
    fsetequal(pairs, remap[, ..key_columns])
)

# Calculate allele-specific motif effects
hits[, motif_delta := pctAlt - pctRef]
hits[, abs_delta := abs(motif_delta)]

stopifnot(all(is.finite(hits$motif_delta)))

# Identify conflicting effect directions among motif predictions
motif_summary <- hits[, .(
    n_motif_models = uniqueN(providerId),
    direction_conflict =
        any(motif_delta > 0) &
        any(motif_delta < 0)
), by = .(rsnp, tf_gene_id)]

# Select the strongest absolute motif effect per SNP-TF pair
setorder(hits, rsnp, tf_gene_id, -abs_delta, providerId)

best <- hits[, .SD[1L], by = .(rsnp, tf_gene_id)]

best <- best[, .(
    rsnp, tf_gene_id, providerId,
    geneSymbol, motif_delta, effect
)]

# Combine motif predictions with experimental annotations
annotation <- merge(
    best, motif_summary,
    by = key_columns
)

annotation <- merge(
    annotation, adastra,
    by = key_columns, all.x = TRUE
)

annotation <- merge(
    annotation, remap,
    by = key_columns, all.x = TRUE
)

stopifnot(
    nrow(annotation) == nrow(pairs),
    !anyDuplicated(annotation[, ..key_columns]),
    !anyNA(annotation$adastra_status),
    !anyNA(annotation$remap_support)
)

# Determine harmonized allelic effect directions
annotation[, mbr_direction := sign(motif_delta)]

annotation[, ape_direction :=
    sign(as.numeric(motif_fc_alt19))]

annotation[, asb_direction :=
    as.numeric(asb_direction)]

stopifnot(
    all(na.omit(annotation$asb_direction) %in% c(-1, 1))
)

# Identify statistically tested and significant ASB interactions
annotation[, significant_asb := adastra_status %in% c(
    "significant_REF",
    "significant_ALT",
    "significant_both"
)]

annotation[, tested_asb :=
    significant_asb |
    adastra_status == "tested_nonsignificant"]

# Require a significant PERFECTOS-APE motif match
ape_score <- pmax(
    suppressWarnings(as.numeric(annotation$adastra_motif_log_pref)),
    suppressWarnings(as.numeric(annotation$adastra_motif_log_palt)),
    na.rm = TRUE
)

annotation[, ape_valid :=
    !is.na(ape_score) &
    ape_score >= 3 &
    ape_direction %in% c(-1, 1)]

# Compare motifbreakR predictions with experimental ASB
annotation[, mbr_asb_concordant := fifelse(
    significant_asb &
        !direction_conflict &
        mbr_direction %in% c(-1, 1) &
        asb_direction %in% c(-1, 1),
    mbr_direction == asb_direction,
    NA
)]

# Compare PERFECTOS-APE predictions with experimental ASB
annotation[, ape_asb_concordant := fifelse(
    significant_asb &
        ape_valid &
        asb_direction %in% c(-1, 1),
    ape_direction == asb_direction,
    NA
)]

# Compare the two motif prediction methods
annotation[, mbr_ape_concordant := fifelse(
    ape_valid &
        !direction_conflict &
        mbr_direction %in% c(-1, 1),
    mbr_direction == ape_direction,
    NA
)]

# Summarize direction concordance among evaluable interactions
summarize_concordance <- function(x) {
    valid <- x[!is.na(x)]

    data.table(
        n = length(valid),
        concordant = sum(valid),
        discordant = sum(!valid),
        concordance_pct = if (length(valid) > 0L)
            round(100 * mean(valid), 2)
        else NA_real_
    )
}

concordance <- rbindlist(list(
    "motifbreakR vs ASB" =
        summarize_concordance(annotation$mbr_asb_concordant),

    "PERFECTOS-APE vs ASB" =
        summarize_concordance(annotation$ape_asb_concordant),

    "motifbreakR vs PERFECTOS-APE" =
        summarize_concordance(annotation$mbr_ape_concordant),

    "motifbreakR vs PERFECTOS-APE (significant ASB)" =
        summarize_concordance(
            annotation[significant_asb == TRUE, mbr_ape_concordant]
        )
), idcol = "comparison")

# Summarize conflicting motif predictions
conflicts <- annotation[, .(
    n_pairs = .N,
    significant_asb_pairs = sum(significant_asb)
), by = direction_conflict]

# Summarize overlap between ReMap and ADASTRA evidence
evidence_overlap <- annotation[, .(
    n_pairs = .N,
    n_snps = uniqueN(rsnp),
    n_tfs = uniqueN(tf_gene_id)
), by = .(remap_support, adastra_status)]

# Compare ReMap support among tested ASB interactions
remap_tested <- annotation[tested_asb == TRUE, .(
    n_pairs = .N,
    remap_supported = sum(remap_support),
    remap_pct = round(100 * mean(remap_support), 2)
), by = significant_asb]

# Identify interactions supported by all three effect directions
all_concordant <- annotation[
    mbr_asb_concordant == TRUE &
    ape_asb_concordant == TRUE
]

# Summarize integrated experimental evidence
summary <- data.table(
    metric = c(
        "Candidate SNP-TF pairs",
        "ReMap-supported pairs",
        "Tested ASB pairs",
        "Significant ASB pairs",
        "ReMap and significant ASB",
        "ReMap or significant ASB",
        "Conflicting motif directions",
        "Valid PERFECTOS-APE predictions",
        "Concordant motifbreakR and ASB",
        "All three directions concordant",
        "SNPs with all three directions concordant",
        "TFs with all three directions concordant"
    ),
    count = c(
        nrow(annotation),
        sum(annotation$remap_support),
        sum(annotation$tested_asb),
        sum(annotation$significant_asb),
        sum(annotation$remap_support & annotation$significant_asb),
        sum(annotation$remap_support | annotation$significant_asb),
        sum(annotation$direction_conflict),
        sum(annotation$ape_valid),
        sum(annotation$mbr_asb_concordant %in% TRUE),
        nrow(all_concordant),
        uniqueN(all_concordant$rsnp),
        uniqueN(all_concordant$tf_gene_id)
    )
)

# Save integrated SNP-TF annotations
setorder(annotation, rsnp, tf_gene_id)

write_tsv(
    annotation,
    file.path(input_dir, "snp_tf_experimental_annotation.tsv")
)

write_tsv(
    annotation[significant_asb == TRUE],
    file.path(input_dir, "adastra_significant_asb.tsv")
)

# Save QC summaries
write_tsv(
    concordance,
    file.path(qc_dir, "adastra_direction_concordance.tsv")
)

write_tsv(
    conflicts,
    file.path(qc_dir, "motif_direction_conflicts.tsv")
)

write_tsv(
    evidence_overlap,
    file.path(qc_dir, "remap_adastra_overlap.tsv")
)

write_tsv(
    remap_tested,
    file.path(qc_dir, "remap_support_among_tested_asb.tsv")
)

write_tsv(
    summary,
    file.path(qc_dir, "experimental_annotation_summary.tsv")
)

# Report integrated annotation statistics
cat("\n=== Direction concordance ===\n")
print(concordance)

cat("\n=== Motif direction conflicts ===\n")
print(conflicts)

cat("\n=== ReMap vs ADASTRA ===\n")
print(table(
    ReMap = annotation$remap_support,
    ADASTRA = annotation$adastra_status
))

cat("\n=== ReMap support among tested ASB interactions ===\n")
print(remap_tested)

cat("\n=== Integrated experimental annotation summary ===\n")
print(summary)


# Direction concordance
# Comparison                         N    Concordant    Discordant    Pct
# motifbreakR vs ASB                 87            75            12   86.21
# PERFECTOS-APE vs ASB               85            73            12   85.88
# motifbreakR vs PERFECTOS-APE     1249          1224            25   98.00
# Both methods in significant ASB    85            84             1   98.82

# Conflicting motif directions: 21 (0.12%)
# Conflicting directions among significant ASB pairs: 0

# ReMap support among tested ASB interactions
# Significant ASB: 74/87 (85.06%)
# Nonsignificant ASB: 813/1214 (66.97%)

# Integrated experimental evidence
# ReMap-supported pairs: 3631
# Significant ASB pairs: 87
# ReMap AND significant ASB: 74
# ReMap OR significant ASB: 3644
# Concordant motifbreakR and ASB: 75

# All three directions concordant
# SNP-TF pairs: 73
# Unique SNPs: 65
# Unique TFs: 45