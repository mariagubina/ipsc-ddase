library(data.table)

base <- "intermediate/v3/xie"

hits <- fread(file.path(base, "motif_hits_mapped.tsv"))
ada <- fread(file.path(base, "adastra_snp_tf_annotation.tsv"))
remap <- fread(file.path(base, "remap_snp_tf_annotation.tsv"))

# Calculate motifbreakR effect
hits[, rsnp := gsub(":", "_", sub("^chr", "", SNP_id))]
hits[, motif_delta := pctAlt - pctRef]
hits[, abs_delta := abs(motif_delta)]

# Check agreement between motif models of the same TF
qc <- hits[, .(
    n_motif_models = uniqueN(providerId),
    direction_conflict = any(motif_delta > 0) &
                         any(motif_delta < 0)
), by = .(rsnp, tf_gene_id)]

# Select the strongest motif effect per SNP-TF pair
setorder(hits, rsnp, tf_gene_id, -abs_delta, providerId)

best <- hits[, .SD[1L], by = .(rsnp, tf_gene_id)]

best <- best[, .(
    rsnp, tf_gene_id, providerId,
    geneSymbol, motif_delta, effect
)]

d <- merge(best, qc, by = c("rsnp", "tf_gene_id"))

# Add experimental annotations
d <- merge(d, ada, by = c("rsnp", "tf_gene_id"), all.x = TRUE)
d <- merge(d, remap, by = c("rsnp", "tf_gene_id"), all.x = TRUE)

stopifnot(
    nrow(d) == 17314L,
    !anyNA(d$adastra_status),
    !anyNA(d$remap_support)
)

# Harmonized directions
d[, mbr_direction := sign(motif_delta)]
d[, ape_direction := sign(as.numeric(motif_fc_alt19))]

d[, significant_asb := adastra_status %in% c(
    "significant_REF", "significant_ALT", "significant_both"
)]

d[, tested_asb := significant_asb |
    adastra_status == "tested_nonsignificant"]

# Require a significant PERFECTOS-APE motif hit
d[, ape_valid :=
    pmax(
        suppressWarnings(as.numeric(adastra_motif_log_pref)),
        suppressWarnings(as.numeric(adastra_motif_log_palt)),
        na.rm = TRUE
    ) >= 3 & ape_direction %in% c(-1, 1)
]

# Direction concordance
d[, mbr_asb_concordant := fifelse(
    significant_asb & !direction_conflict &
        mbr_direction %in% c(-1, 1) &
        asb_direction %in% c(-1, 1),
    mbr_direction == asb_direction,
    NA
)]

d[, ape_asb_concordant := fifelse(
    significant_asb & ape_valid &
        asb_direction %in% c(-1, 1),
    ape_direction == asb_direction,
    NA
)]

d[, mbr_ape_concordant := fifelse(
    ape_valid & !direction_conflict &
        mbr_direction %in% c(-1, 1),
    mbr_direction == ape_direction,
    NA
)]

summarize_concordance <- function(x) {
    valid <- x[!is.na(x)]

    data.table(
        n = length(valid),
        concordant = sum(valid),
        discordant = sum(!valid),
        concordance_pct = 100 * mean(valid)
    )
}

cat("=== Direction concordance ===\n")

print(rbindlist(list(
    "motifbreakR vs ASB" =
        summarize_concordance(d$mbr_asb_concordant),
    "PERFECTOS-APE vs ASB" =
        summarize_concordance(d$ape_asb_concordant),
    "motifbreakR vs PERFECTOS-APE" =
        summarize_concordance(d$mbr_ape_concordant),
    "motifbreakR vs PERFECTOS-APE (significant ASB)" =
        summarize_concordance(
            d[significant_asb == TRUE, mbr_ape_concordant]
        )
), idcol = "comparison"))

cat("\n=== Motif direction conflicts among significant ASBs ===\n")
print(d[significant_asb == TRUE, .N, by = direction_conflict])

cat("\n=== ReMap vs ADASTRA ===\n")
print(table(
    ReMap = d$remap_support,
    ADASTRA = d$adastra_status
))

cat("\n=== ReMap support among tested ASBs ===\n")
print(d[tested_asb == TRUE, .(
    n = .N,
    remap_supported = sum(remap_support),
    remap_pct = 100 * mean(remap_support)
), by = significant_asb])

cat("\n=== All three directions concordant ===\n")
print(d[
    mbr_asb_concordant == TRUE &
    ape_asb_concordant == TRUE,
    .(
        n_pairs = .N,
        n_snps = uniqueN(rsnp),
        n_tfs = uniqueN(tf_gene_id)
    )
])

# Save combined annotations
fwrite(
    d,
    file.path(base, "snp_tf_experimental_annotation.tsv"),
    sep = "\t"
)

fwrite(
    d[significant_asb == TRUE],
    file.path(base, "adastra_significant_asb.tsv"),
    sep = "\t"
)
