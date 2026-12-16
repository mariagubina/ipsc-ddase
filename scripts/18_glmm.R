# Fit longitudinal beta-binomial GLMMs for all candidate regulatory triplets

source("scripts/model_helpers.R")

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

workers <- as.integer(config$model$threads)
max_tests <- as.integer(config$model$max_tests)
batch_size <- 200L

stopifnot(
    workers >= 1L,
    max_tests >= 0L
)

pilot <- max_tests > 0L

output_dir <- if (pilot) {
    "results/models/regulatory_pilot"
} else {
    "results/models/regulatory"
}

checkpoint_dir <- file.path(output_dir, "checkpoints")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

# Avoid nested parallelization
setDTthreads(1L)
set.seed(config$model$seed)

# Load model input and candidate triplet annotation
input_path <- file.path(input_dir, "model_input.tsv")
triplet_path <- file.path(input_dir, "candidate_triplets.tsv")

model_data <- read_tsv(input_path)
triplets <- read_tsv(triplet_path)

require_columns(model_data, c(
    "triplet_id", "rsnp", "gene_id", "tf_gene_id",
    "donor_id", "day", "alt_hap_reads", "ref_hap_reads",
    "baseline_tf", "delta_tf", "motif_delta", "biotype"
))

require_columns(triplets, c(
    "triplet_id", "rsnp", "gene_id", "tf_gene_id",
    "tf_symbol", "target_symbol", "biotype",
    "motif_delta", "n_donors"
))

stopifnot(
    !anyDuplicated(triplets$triplet_id),
    !anyDuplicated(triplets[, .(rsnp, gene_id, tf_gene_id)]),
    !anyDuplicated(model_data[, .(triplet_id, donor_id, day)]),
    all(model_data$alt_hap_reads >= 0),
    all(model_data$ref_hap_reads >= 0),
    all(
        model_data$alt_hap_reads +
        model_data$ref_hap_reads >= qc$min_depth
    ),
    setequal(model_data$triplet_id, triplets$triplet_id)
)

# Validate triplet identities against the original candidate table
key_columns <- c(
    "triplet_id", "rsnp", "gene_id", "tf_gene_id", "biotype"
)

stopifnot(fsetequal(
    unique(model_data[, ..key_columns]),
    triplets[, ..key_columns]
))

# Construct model identifiers
keys <- triplets[, .(
    triplet_id,
    rsnp,
    gene_id,
    target_symbol,
    tf_gene_id,
    tf_symbol,
    biotype,
    motif_delta,
    input_n_donors = n_donors
)]

setorder(keys, triplet_id)

# Restrict pilot runs to a deterministic subset of candidates
if (pilot) {
    keys <- head(keys, max_tests)
    model_data <- model_data[triplet_id %in% keys$triplet_id]
}

stopifnot(nrow(keys) > 0L)

# Split row indices rather than copying the complete dataset
groups <- split(
    seq_len(nrow(model_data)),
    model_data$triplet_id
)

# Record input and software signatures for reproducible checkpoints
signature <- list(
    files = tools::md5sum(c(
        input_path,
        triplet_path,
        "scripts/18_glmm.R",
        "scripts/model_helpers.R",
        "scripts/common.R"
    )),
    config = config,
    R = R.version.string,
    packages = sapply(
        c("glmmTMB", "TMB", "data.table"),
        function(x) as.character(packageVersion(x))
    ),
    batch_size = batch_size,
    pilot = pilot,
    triplet_ids = keys$triplet_id
)

signature_path <- file.path(checkpoint_dir, "signature.rds")

# Prevent reuse of checkpoints generated with different inputs or models
if (file.exists(signature_path)) {
    if (!identical(readRDS(signature_path), signature))
        stop("Checkpoint signature mismatch")
} else {
    stopifnot(length(list.files(checkpoint_dir)) == 0L)
    saveRDS(signature, signature_path)
}

# Fit one candidate triplet and record warnings and errors
fit_one <- function(i) {
    key <- keys[i]
    d <- model_data[groups[[key$triplet_id]]]

    warnings <- character()

    result <- tryCatch(
        withCallingHandlers(
            fit_primary_model(d)$result,
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),
        error = function(e) {
            data.table(
                pvalue = NA_real_,
                status = conditionMessage(e)
            )
        }
    )

    cbind(
        key,
        data.table(
            input_n_observations = nrow(d),
            warnings = paste(unique(warnings), collapse = "; ")
        ),
        result
    )
}

# Divide candidate triplets into batches
batches <- split(
    seq_len(nrow(keys)),
    ceiling(seq_len(nrow(keys)) / batch_size)
)

cat("=== Longitudinal beta-binomial GLMM ===\n")
cat("Pilot:", pilot, "\n")
cat("Candidate triplets:", nrow(keys), "\n")
cat("Model observations:", nrow(model_data), "\n")
cat("Workers:", workers, "\n")
cat("Batches:", length(batches), "\n\n")

# Fit batches with resumable checkpoints
for (j in seq_along(batches)) {
    ids <- batches[[j]]

    checkpoint <- file.path(
        checkpoint_dir,
        sprintf("batch_%03d.rds", j)
    )

    if (file.exists(checkpoint)) {
        saved <- readRDS(checkpoint)

        stopifnot(
            identical(saved$triplet_id, keys$triplet_id[ids])
        )

        cat("Batch", j, "already completed\n")
        next
    }

    started <- Sys.time()

    results <- parallel::mclapply(
        ids,
        fit_one,
        mc.cores = workers,
        mc.preschedule = TRUE
    )

    stopifnot(
        all(vapply(results, is.data.table, logical(1)))
    )

    batch_results <- rbindlist(results, fill = TRUE)

    stopifnot(
        nrow(batch_results) == length(ids),
        identical(
            batch_results$triplet_id,
            keys$triplet_id[ids]
        )
    )

    # Save the completed batch atomically
    temporary <- paste0(checkpoint, ".tmp")

    saveRDS(batch_results, temporary)

    stopifnot(file.rename(temporary, checkpoint))

    elapsed <- as.numeric(
        difftime(Sys.time(), started, units = "secs")
    )

    cat(sprintf(
        paste0(
            "Batch %d/%d | Triplets: %d | ",
            "Successful: %d | Failed: %d | %.1f s\n"
        ),
        j,
        length(batches),
        nrow(batch_results),
        sum(batch_results$status == "ok"),
        sum(batch_results$status != "ok"),
        elapsed
    ))

    flush.console()
    gc(verbose = FALSE)
}

# Combine results from all completed batches
checkpoint_files <- file.path(
    checkpoint_dir,
    sprintf("batch_%03d.rds", seq_along(batches))
)

results <- rbindlist(
    lapply(checkpoint_files, readRDS),
    fill = TRUE
)

stopifnot(
    nrow(results) == nrow(keys),
    !anyDuplicated(results$triplet_id),
    setequal(results$triplet_id, keys$triplet_id)
)

# Validate successful statistical tests
valid <- results$status == "ok"

stopifnot(
    all(is.finite(results$pvalue[valid])),
    all(results$pvalue[valid] >= 0),
    all(results$pvalue[valid] <= 1),
    all(is.na(results$pvalue[!valid]))
)

results[, `:=`(
    pilot = pilot,
    predictor = "TF_expression"
)]

setorder(results, triplet_id)

# Save unadjusted statistical results
write_tsv(
    results,
    file.path(output_dir, "glmm_raw.tsv")
)

# Apply multiple-testing correction only to the complete analysis
results[, `:=`(
    padj = NA_real_,
    padj_all_candidates = NA_real_
)]

if (!pilot && any(valid)) {
    # Primary BH correction across successfully tested triplets
    results[status == "ok",
        padj := p.adjust(pvalue, method = "BH")]

    # Conservative adjustment using all planned candidate tests
    results[status == "ok",
        padj_all_candidates := p.adjust(
            pvalue,
            method = "BH",
            n = nrow(results)
        )]
}

# Save final statistical results
write_tsv(
    results,
    file.path(output_dir, "glmm_results.tsv")
)

# Summarize model fitting status
status_summary <- results[, .(
    n_triplets = .N
), by = status]

status_summary[, pct :=
    round(100 * n_triplets / nrow(results), 2)]

setorder(status_summary, -n_triplets)

# Summarize testing success and significance
summary_table <- data.table(
    metric = c(
        "Candidate triplets",
        "Successfully tested triplets",
        "Failed triplets",
        "Triplets with fitting warnings",
        "Nominal p < 0.05",
        "BH FDR < 0.05",
        "BH FDR < 0.10",
        "All-candidate BH FDR < 0.05",
        "All-candidate BH FDR < 0.10"
    ),
    count = c(
        nrow(results),
        sum(valid),
        sum(!valid),
        sum(nzchar(results$warnings)),
        sum(results$pvalue < 0.05, na.rm = TRUE),
        if (pilot[1L]) NA_integer_ else
            sum(results$padj < 0.05, na.rm = TRUE),
        if (pilot[1L]) NA_integer_ else
            sum(results$padj < 0.10, na.rm = TRUE),
        if (pilot[1L]) NA_integer_ else
            sum(results$padj_all_candidates < 0.05, na.rm = TRUE),
        if (pilot[1L]) NA_integer_ else
            sum(results$padj_all_candidates < 0.10, na.rm = TRUE)
    )
)

# Summarize statistical results by target gene biotype
biotype_summary <- results[, .(
    n_triplets = .N,
    successful = sum(status == "ok"),
    failed = sum(status != "ok"),
    nominal_p05 = sum(pvalue < 0.05, na.rm = TRUE),
    fdr05 = if (pilot[1L]) NA_integer_ else
        sum(padj < 0.05, na.rm = TRUE),
    fdr10 = if (pilot[1L]) NA_integer_ else
        sum(padj < 0.10, na.rm = TRUE)
), by = biotype]

biotype_summary[, success_pct :=
    round(100 * successful / n_triplets, 2)]

# Save QC summaries separately from intermediate model checkpoints
summary_dir <- if (pilot) output_dir else qc_dir

write_tsv(
    summary_table,
    file.path(summary_dir, "glmm_summary.tsv")
)

write_tsv(
    status_summary,
    file.path(summary_dir, "glmm_status.tsv")
)

write_tsv(
    biotype_summary,
    file.path(summary_dir, "glmm_biotypes.tsv")
)

# Report final model fitting statistics
cat("\n=== Final model summary ===\n")
print(summary_table)

cat("\n=== Model fitting status ===\n")
print(status_summary)

cat("\n=== Statistical results by target gene biotype ===\n")
print(biotype_summary)

cat("\n=== P-value distribution ===\n")
print(summary(results$pvalue))

if (any(valid)) {
    cat("\n=== Within-donor TF coefficients ===\n")
    print(summary(results[status == "ok"]$beta_tf))

    cat("\n=== Within-donor predictor variability ===\n")
    print(summary(results[status == "ok"]$sd_delta_within))

    cat("\n=== Smallest p-values ===\n")

    print(head(
        results[status == "ok"][order(pvalue), .(
            triplet_id,
            target_symbol,
            tf_symbol,
            n_donors,
            beta_tf,
            odds_ratio,
            pvalue,
            padj
        )],
        20L
    ))
}

cat("\nGLMM analysis completed successfully\n")