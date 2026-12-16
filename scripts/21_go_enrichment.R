# Assess functional enrichment of significant transcription factors and target genes

source("scripts/common.R")

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(GO.db)
})

qc_dir <- "results/qc/regulatory"

triplets <- read_tsv(
    "intermediate/regulatory/candidate_triplets.tsv"
)

results <- read_tsv(
    "results/models/regulatory/glmm_results.tsv"
)

# Integrate statistical results and experimental annotations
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
        status, pvalue, padj
    )],
    by = keys
)

d <- d[status == "ok" & is.finite(pvalue)]

stopifnot(all(is.finite(d$padj)))

d[, significant := padj < 0.05]

d[, supported :=
    remap_support | ada_support | tflink_support]

stopifnot(!anyNA(d$supported))

# Summarize tested and significant triplets per gene
tf <- d[, .(
    n_tested = .N,
    n_significant = sum(significant),
    n_supported = sum(supported),
    n_significant_supported = sum(significant & supported)
), by = .(
    id = tf_gene_id,
    symbol = tf_symbol
)]

tf[, group := fifelse(
    grepl("^(ZNF|ZFP)", symbol),
    "ZNF_ZFP", "Other"
)]

targets <- d[, .(
    n_tested = .N,
    n_significant = sum(significant),
    n_supported = sum(supported),
    n_significant_supported = sum(significant & supported)
), by = .(
    id = gene_id,
    symbol = target_symbol,
    group = biotype
)]

stopifnot(
    !anyDuplicated(tf$id),
    !anyDuplicated(targets$id)
)

# Retrieve GO Biological Process annotations
ids <- union(tf$id, targets$id)

available_ids <- intersect(
    ids,
    AnnotationDbi::keys(
        org.Hs.eg.db,
        keytype = "ENSEMBL"
    )
)

annotations <- as.data.table(
    AnnotationDbi::select(
        org.Hs.eg.db,
        keys = available_ids,
        columns = c("GOALL", "ONTOLOGYALL"),
        keytype = "ENSEMBL"
    )
)

annotations <- unique(
    annotations[
        ONTOLOGYALL == "BP" & !is.na(GOALL),
        .(id = ENSEMBL, go_id = GOALL)
    ]
)

terms <- as.data.table(
    AnnotationDbi::select(
        GO.db,
        keys = intersect(
            unique(annotations$go_id),
            AnnotationDbi::keys(GO.db, keytype = "GOID")
        ),
        columns = "TERM",
        keytype = "GOID"
    )
)

setnames(terms, c("GOID", "TERM"), c("go_id", "term"))

annotations <- annotations[go_id %in% terms$go_id]

gene_sets <- split(
    annotations$id,
    annotations$go_id
)

cat("\n=== Annotation versions ===\n")
cat("org.Hs.eg.db:",
    as.character(packageVersion("org.Hs.eg.db")), "\n")
cat("GO.db:",
    as.character(packageVersion("GO.db")), "\n")

cat("\n=== GO Biological Process coverage ===\n")
cat("Candidate TFs:", nrow(tf), "\n")
cat("Annotated TFs:",
    sum(tf$id %in% annotations$id), "\n")
cat("Candidate target genes:", nrow(targets), "\n")
cat("Annotated target genes:",
    sum(targets$id %in% annotations$id), "\n")

# Combine probability distributions across strata
combine_distributions <- function(p, q) {
    out <- numeric(length(p) + length(q) - 1L)

    for (j in seq_along(q)) {
        idx <- seq_along(p) + j - 1L
        out[idx] <- out[idx] + p * q[j]
    }

    out
}

# Calculate the exact conditional enrichment probability
stratified_test <- function(N, K, n, observed) {
    distribution <- 1

    for (i in seq_along(N)) {
        q <- dhyper(
            0:min(K[i], n[i]),
            K[i],
            N[i] - K[i],
            n[i]
        )

        distribution <- combine_distributions(
            distribution, q
        )
    }

    distribution <- distribution / sum(distribution)

    min(1, sum(
        distribution[
            seq_along(distribution) - 1L >= observed
        ]
    ))
}

run_enrichment <- function(data, label, supported_only = FALSE) {
    x <- copy(data)

    # Define the eligible background and selected genes
    if (supported_only) {
        x <- x[n_supported > 0]
        x[, selected := n_significant_supported > 0]
    } else {
        x[, selected := n_significant > 0]
    }

    n_eligible <- nrow(x)
    n_selected_total <- sum(x$selected)

    # Restrict the background to genes with GO BP annotations
    x <- x[id %in% annotations$id]

    N <- nrow(x)
    n <- sum(x$selected)

    stopifnot(N > 0, n > 0, n < N)

    # Control for the number of tested triplets
    x[, candidate_bin := cut(
        n_tested,
        breaks = c(0, 5, 15, 40, 100, Inf)
    )]

    if (supported_only) {
        x[, support_bin := cut(
            n_supported,
            breaks = c(0, 5, 20, Inf)
        )]

        x[, stratum := .GRP,
          by = .(candidate_bin, support_bin, group)]
    } else {
        x[, stratum := .GRP,
          by = .(candidate_bin, group)]
    }

    n_strata <- max(x$stratum)

    N_stratum <- tabulate(
        x$stratum, nbins = n_strata
    )

    n_stratum <- tabulate(
        x$stratum[x$selected], nbins = n_strata
    )

    # Test all eligible GO terms, including terms with zero selected genes
    output <- rbindlist(lapply(
        names(gene_sets),
        function(go_id) {
            idx <- which(x$id %in% gene_sets[[go_id]])

            K <- length(idx)

            # Exclude very small and very broad gene sets
            if (K < 5L || K > 500L || K == N)
                return(NULL)

            k <- sum(x$selected[idx])

            K_stratum <- tabulate(
                x$stratum[idx],
                nbins = n_strata
            )

            expected <- n * K / N

            expected_stratified <- sum(
                n_stratum * K_stratum / N_stratum
            )

            p_standard <- phyper(
                k - 1L, K, N - K, n,
                lower.tail = FALSE
            )

            p_stratified <- stratified_test(
                N_stratum, K_stratum,
                n_stratum, k
            )

            data.table(
                analysis = label,
                go_id = go_id,
                background_genes = K,
                selected_genes = k,
                background_total = N,
                selected_total = n,
                expected = expected,
                expected_stratified = expected_stratified,
                fold_enrichment = k / expected,
                fold_enrichment_stratified =
                    if (expected_stratified > 0)
                        k / expected_stratified
                    else NA_real_,
                p_standard = p_standard,
                p_stratified = p_stratified,
                genes = paste(
                    sort(x$symbol[idx[x$selected[idx]]]),
                    collapse = ";"
                )
            )
        }
    ))

    stopifnot(nrow(output) > 0)

    output[, `:=`(
        padj_standard = p.adjust(p_standard, "BH"),
        padj_stratified = p.adjust(p_stratified, "BH")
    )]

    output <- merge(
        output, terms,
        by = "go_id",
        all.x = TRUE
    )

    setorder(output, padj_stratified, p_stratified)

    summary <- data.table(
        analysis = label,
        eligible_background = n_eligible,
        annotated_background = N,
        selected_total = n_selected_total,
        annotated_selected = n,
        n_strata = n_strata,
        n_go_terms = nrow(output),
        n_nominal_standard = sum(output$p_standard < 0.05),
        n_nominal_stratified = sum(output$p_stratified < 0.05),
        n_fdr05_standard = sum(output$padj_standard < 0.05),
        n_fdr05_stratified = sum(output$padj_stratified < 0.05)
    )

    cat("\n===", label, "===\n")

    print(summary)

    cat("\nTop GO terms after stratification:\n")

    print(head(output[, .(
        go_id, term,
        background_genes,
        selected_genes,
        expected_stratified,
        fold_enrichment_stratified,
        p_stratified,
        padj_stratified
    )], 10L))

    x[, analysis := label]

    list(
        results = output,
        summary = summary,
        universe = x
    )
}

# Perform enrichment analyses
analyses <- list(
    run_enrichment(tf, "TF_all"),
    run_enrichment(targets, "Target_all"),
    run_enrichment(tf, "TF_supported", TRUE),
    run_enrichment(targets, "Target_supported", TRUE)
)

enrichment <- rbindlist(
    lapply(analyses, function(x) x$results)
)

summary <- rbindlist(
    lapply(analyses, function(x) x$summary)
)

universe <- rbindlist(
    lapply(analyses, function(x) x$universe),
    fill = TRUE
)

# Additional correction across all four analyses
enrichment[, padj_stratified_global :=
    p.adjust(p_stratified, "BH")]

cat("\n=== Final GO enrichment summary ===\n")
print(summary)

cat("\n=== Significant stratified GO terms ===\n")

print(enrichment[
    padj_stratified < 0.05,
    .(
        analysis, go_id, term,
        selected_genes,
        fold_enrichment_stratified,
        padj_stratified,
        padj_stratified_global
    )
], nrows = 100)

# Save enrichment results and analysis background
write_tsv(
    enrichment,
    file.path(qc_dir, "go_enrichment.tsv")
)

write_tsv(
    summary,
    file.path(qc_dir, "go_enrichment_summary.tsv")
)

write_tsv(
    universe,
    file.path(qc_dir, "go_gene_universe.tsv")
)

write_tsv(
    enrichment[padj_stratified < 0.05],
    file.path(qc_dir, "go_significant_terms.tsv")
)

write_tsv(
    data.table(
        package = c("org.Hs.eg.db", "GO.db", "AnnotationDbi"),
        version = sapply(
            c("org.Hs.eg.db", "GO.db", "AnnotationDbi"),
            function(x) as.character(packageVersion(x))
        )
    ),
    file.path(qc_dir, "go_annotation_versions.tsv")
)
