# Assess ZNF and ZFP representation among candidate and significant triplets

source("scripts/common.R")

qc_dir <- "results/qc/regulatory"

triplets <- read_tsv(
    "intermediate/regulatory/candidate_triplets.tsv"
)

results <- read_tsv(
    "results/models/regulatory/glmm_results.tsv"
)

# Integrate statistical results with candidate annotations
keys <- c("triplet_id", "rsnp", "gene_id", "tf_gene_id")

stopifnot(
    !anyDuplicated(triplets$triplet_id),
    !anyDuplicated(results$triplet_id),
    fsetequal(triplets[, ..keys], results[, ..keys])
)

d <- merge(
    triplets,
    results[, .(
        triplet_id, rsnp, gene_id, tf_gene_id,
        status, pvalue, padj, beta_tf
    )],
    by = keys
)

stopifnot(nrow(d) == nrow(triplets))

# Define a conservative symbol-based ZNF/ZFP group
d[, family := fifelse(
    grepl("^(ZNF|ZFP)", tf_symbol),
    "ZNF_ZFP", "Other"
)]

d[, tested := status == "ok" & is.finite(pvalue)]

stopifnot(all(is.finite(d[tested == TRUE]$padj)))

d[, `:=`(
    sig05 = tested & !is.na(padj) & padj < 0.05,
    sig10 = tested & !is.na(padj) & padj < 0.10
)]

# Summarize candidate representation and statistical significance
representation <- d[, .(
    n_tfs = uniqueN(tf_gene_id),
    n_triplets = .N,
    n_tested = sum(tested),
    n_nominal = sum(pvalue < 0.05, na.rm = TRUE),
    n_fdr05 = sum(sig05),
    n_fdr10 = sum(sig10),
    n_tfs_fdr05 = uniqueN(tf_gene_id[sig05]),
    n_tfs_fdr10 = uniqueN(tf_gene_id[sig10])
), by = family]

representation[, `:=`(
    candidate_pct = round(100 * n_triplets / sum(n_triplets), 2),
    fdr05_pct = round(100 * n_fdr05 / n_tested, 2),
    fdr10_pct = round(100 * n_fdr10 / n_tested, 2)
)]

cat("\n=== ZNF representation and significance ===\n")
print(representation)

# Compare ZNF representation across significance thresholds
scopes <- list(
    Candidates = d,
    Tested = d[tested == TRUE],
    Nominal = d[tested == TRUE & pvalue < 0.05],
    FDR05 = d[sig05 == TRUE],
    FDR10 = d[sig10 == TRUE]
)

composition <- rbindlist(lapply(scopes, function(x) {
    data.table(
        n_triplets = nrow(x),
        n_znf_triplets = sum(x$family == "ZNF_ZFP"),
        znf_triplet_pct = round(
            100 * mean(x$family == "ZNF_ZFP"), 2
        ),
        n_tfs = uniqueN(x$tf_gene_id),
        n_znf_tfs = uniqueN(
            x[family == "ZNF_ZFP"]$tf_gene_id
        )
    )
}), idcol = "subset")

baseline_pct <- composition[
    subset == "Tested", znf_triplet_pct
]

composition[, enrichment_fold :=
    round(znf_triplet_pct / baseline_pct, 3)]

cat("\n=== ZNF composition across significance thresholds ===\n")
print(composition)

# Summarize results for individual transcription factors
tf_summary <- d[, .(
    n_candidates = .N,
    n_tested = sum(tested),
    n_fdr05 = sum(sig05),
    n_fdr10 = sum(sig10),
    n_candidate_genes = uniqueN(gene_id),
    n_significant_genes = uniqueN(gene_id[sig05])
), by = .(tf_gene_id, tf_symbol, family)]

tf_summary[, fdr05_pct :=
    round(100 * n_fdr05 / n_tested, 2)]

setorder(tf_summary, -n_fdr05, -n_fdr10)

cat("\n=== TFs with most candidate triplets ===\n")
print(head(
    tf_summary[order(-n_candidates)], 20L
))

cat("\n=== TFs with most significant triplets ===\n")
print(head(tf_summary, 20L))

# Assess multiple TF predictions for the same SNP-gene pair
locus_summary <- d[, .(
    n_tfs = uniqueN(tf_gene_id),
    n_znf = sum(family == "ZNF_ZFP"),
    n_other = sum(family == "Other"),
    n_znf_tested = sum(family == "ZNF_ZFP" & tested),
    n_other_tested = sum(family == "Other" & tested),
    n_znf_significant = sum(family == "ZNF_ZFP" & sig05),
    n_other_significant = sum(family == "Other" & sig05)
), by = .(rsnp, gene_id, target_symbol)]

cat("\n=== Multiple ZNF predictions per SNP-gene pair ===\n")

cat("Total SNP-gene pairs:", nrow(locus_summary), "\n")
cat("Pairs with ZNF predictions:",
    sum(locus_summary$n_znf > 0), "\n")
cat("Pairs with at least two ZNF predictions:",
    sum(locus_summary$n_znf >= 2), "\n")
cat("Pairs with at least five ZNF predictions:",
    sum(locus_summary$n_znf >= 5), "\n")
cat("Pairs with at least ten ZNF predictions:",
    sum(locus_summary$n_znf >= 10), "\n")
cat("Maximum ZNF predictions per pair:",
    max(locus_summary$n_znf), "\n")
cat("Pairs with multiple significant ZNF predictions:",
    sum(locus_summary$n_znf_significant >= 2), "\n")

cat("\n=== ZNF predictions per SNP-gene pair ===\n")
print(summary(locus_summary[n_znf > 0]$n_znf))

cat("\n=== SNP-gene pairs with most significant ZNFs ===\n")
print(head(
    locus_summary[n_znf_significant > 0][
        order(-n_znf_significant, -n_znf)
    ], 20L
))

# Compare ZNF and other TFs within shared SNP-gene pairs
mixed <- locus_summary[
    n_znf_tested > 0 & n_other_tested > 0
]

mixed[, `:=`(
    znf_rate = n_znf_significant / n_znf_tested,
    other_rate = n_other_significant / n_other_tested
)]

cat("\n=== Within SNP-gene pair comparison ===\n")
cat("Pairs with both TF groups:", nrow(mixed), "\n")
cat("Mean ZNF significance rate:", mean(mixed$znf_rate), "\n")
cat("Mean other TF significance rate:", mean(mixed$other_rate), "\n")
cat("Pairs with higher ZNF significance rate:",
    sum(mixed$znf_rate > mixed$other_rate), "\n")
cat("Pairs with higher other TF significance rate:",
    sum(mixed$znf_rate < mixed$other_rate), "\n")

# Compare experimental evidence across TF groups
evidence <- rbindlist(lapply(
    scopes[c("Candidates", "FDR05", "FDR10")],
    function(x) {
        x[, .(
            n_triplets = .N,
            remap_pct = round(100 * mean(remap_support), 2),
            asb_pct = round(100 * mean(ada_support), 2),
            concordant_asb_pct = round(
                100 * mean(ada_concordant), 2
            ),
            tflink_pct = round(100 * mean(tflink_support), 2),
            any_evidence_pct = round(100 * mean(
                remap_support | ada_support | tflink_support
            ), 2),
            set_E_count = sum(set_E)
        ), by = family]
    }
), idcol = "subset")

cat("\n=== Experimental evidence by TF group ===\n")
print(evidence)

# Compare predicted motif effect categories
motif_summary <- d[, .(
    n_triplets = .N,
    n_fdr05 = sum(sig05),
    n_fdr10 = sum(sig10)
), by = .(family, effect)]

cat("\n=== Motif effect categories ===\n")
print(motif_summary)

# Inspect the most significant individual triplets
top <- d[tested == TRUE][order(pvalue)]

cat("\n=== Top 30 triplets ===\n")
print(head(top[, .(
    rsid, target_symbol, tf_symbol,
    beta_tf, padj,
    remap_support, ada_support,
    tflink_support
)], 30L))

# Save audit results
write_tsv(representation, file.path(qc_dir, "znf_representation.tsv"))
write_tsv(composition, file.path(qc_dir, "znf_composition.tsv"))
write_tsv(tf_summary, file.path(qc_dir, "znf_tf_summary.tsv"))
write_tsv(locus_summary, file.path(qc_dir, "znf_locus_summary.tsv"))
write_tsv(evidence, file.path(qc_dir, "znf_experimental_evidence.tsv"))
write_tsv(motif_summary, file.path(qc_dir, "znf_motif_effects.tsv"))
