# Assess the empirical type I error of the primary GLMM

source("scripts/model_helpers.R")

library(parallel)

qc_dir <- "results/qc/regulatory"

n_triplets <- 100L
n_simulations <- 100L
threads <- config$model$threads

set.seed(config$model$seed)

results <- read_tsv(
    "results/models/regulatory/glmm_results.tsv"
)

valid <- results[
    status == "ok" & is.finite(pvalue)
]

# Sample triplets independently of their statistical significance
selected <- valid[
    sample(.N, min(n_triplets, .N))
]

input <- read_tsv(
    "intermediate/regulatory/model_input.tsv"
)

input <- input[
    triplet_id %in% selected$triplet_id
]

datasets <- split(input, by = "triplet_id")

rm(input)
gc()

stopifnot(
    setequal(names(datasets), selected$triplet_id)
)

# Assign reproducible seeds to individual triplets
seeds <- setNames(
    sample.int(.Machine$integer.max, nrow(selected)),
    selected$triplet_id
)

# Simulate observations under the fitted null model
calibrate_triplet <- function(id) {
    set.seed(seeds[[id]])

    d <- prepare_model_data(datasets[[id]])

    formulas <- primary_formulas(d)

    null <- suppressWarnings(
        fit_beta_binomial(d, formulas$null)
    )

    if (!is_valid_fit(null))
        stop("Invalid original null model: ", id)

    output <- rbindlist(lapply(
        seq_len(n_simulations),
        function(i) {
            tryCatch({
                simulated <- simulate_counts(null, d)

                fitted <- suppressWarnings(
                    fit_primary_model(simulated)
                )

                data.table(
                    triplet_id = id,
                    simulation = i,
                    pvalue = fitted$result$pvalue,
                    beta_tf = fitted$result$beta_tf,
                    status = "ok"
                )
            }, error = function(e) {
                data.table(
                    triplet_id = id,
                    simulation = i,
                    pvalue = NA_real_,
                    beta_tf = NA_real_,
                    status = conditionMessage(e)
                )
            })
        }
    ))

    cat("Completed:", id, "\n")

    output
}

cat("\n=== Calibration design ===\n")
cat("Triplets:", nrow(selected), "\n")
cat("Simulations per triplet:", n_simulations, "\n")
cat("Total simulations:",
    nrow(selected) * n_simulations, "\n")
cat("Threads:", threads, "\n")

# Refit the primary GLMM to simulated null datasets
simulation_results <- mclapply(
    selected$triplet_id,
    calibrate_triplet,
    mc.cores = threads,
    mc.set.seed = FALSE,
    mc.preschedule = FALSE
)

stopifnot(all(vapply(
    simulation_results,
    is.data.table,
    logical(1)
)))

simulations <- rbindlist(simulation_results)

stopifnot(
    nrow(simulations) == nrow(selected) * n_simulations
)

successful <- simulations[
    status == "ok" & is.finite(pvalue)
]

cat("\n=== Simulation status ===\n")
print(simulations[, .N, by = status][order(-N)])

# Compare empirical and expected type I error rates
thresholds <- c(0.10, 0.05, 0.01, 0.001)

calibration <- rbindlist(lapply(
    thresholds,
    function(alpha) {
        data.table(
            alpha = alpha,
            n_simulations = nrow(successful),
            expected_positives = alpha * nrow(successful),
            observed_positives = sum(successful$pvalue < alpha),
            empirical_type1_error = mean(successful$pvalue < alpha),
            inflation_ratio = mean(successful$pvalue < alpha) / alpha,
            observed_real_rate = mean(valid$pvalue < alpha)
        )
    }
))

cat("\n=== Empirical type I error ===\n")
print(calibration)

# Summarize calibration across individual triplets
per_triplet <- simulations[, .(
    n_simulations = .N,
    n_successful = sum(status == "ok" & is.finite(pvalue)),
    n_p05 = sum(pvalue < 0.05, na.rm = TRUE),
    n_p01 = sum(pvalue < 0.01, na.rm = TRUE),
    median_pvalue = median(pvalue, na.rm = TRUE)
), by = triplet_id]

per_triplet[, type1_error05 :=
    n_p05 / n_successful]

per_triplet <- merge(
    per_triplet,
    selected[, .(
        triplet_id, rsnp, target_symbol, tf_symbol,
        n_donors, mean_depth, dispersion,
        random_intercept_var, sd_delta_within
    )],
    by = "triplet_id"
)

cat("\n=== Per-triplet type I error at alpha = 0.05 ===\n")
print(summary(per_triplet$type1_error05))

cat("\n=== Null p-value distribution ===\n")
print(summary(successful$pvalue))

cat("\n=== Null TF coefficient distribution ===\n")
print(summary(successful$beta_tf))

# Save calibration results
write_tsv(
    simulations,
    file.path(qc_dir, "glmm_null_simulations.tsv")
)

write_tsv(
    calibration,
    file.path(qc_dir, "glmm_calibration.tsv")
)

write_tsv(
    per_triplet,
    file.path(qc_dir, "glmm_calibration_per_triplet.tsv")
)

# Compare the simulated and observed p-value distributions
pdf(
    "results/figures/glmm_calibration.pdf",
    width = 8,
    height = 5
)

hist(
    successful$pvalue,
    breaks = seq(0, 1, 0.05),
    probability = TRUE,
    main = "P-values under the simulated null model",
    xlab = "P-value",
    col = "grey80",
    border = "white"
)

abline(h = 1, col = "red", lty = 2, lwd = 2)

hist(
    valid$pvalue,
    breaks = seq(0, 1, 0.05),
    probability = TRUE,
    main = "P-values in the observed data",
    xlab = "P-value",
    col = "grey80",
    border = "white"
)

abline(h = 1, col = "red", lty = 2, lwd = 2)

dev.off()
