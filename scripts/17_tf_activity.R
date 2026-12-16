# Construct longitudinal TF expression predictors and attach them to oriented ASE counts

source("scripts/common.R")

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load normalized expression, candidate triplets and oriented ASE
expression <- read_tsv("intermediate/logcpm.tsv")
triplets <- read_tsv(file.path(input_dir, "candidate_triplets.tsv"))
samples <- read_tsv("intermediate/samples.tsv")
ase <- read_tsv(file.path(input_dir, "oriented_ase.tsv"))

require_columns(triplets, c(
    "triplet_id", "rsnp", "gene_id", "tf_gene_id",
    "tf_symbol", "motif_delta", "n_donors", "biotype"
))

require_columns(samples, c(
    "sample_id", "donor_id", "day"
))

require_columns(ase, c(
    "rsnp", "gene_id", "donor_id", "day", "sample_id",
    "alt_hap_reads", "ref_hap_reads", "total_reads", "dASE"
))

stopifnot(
    !anyDuplicated(expression$gene_id),
    !anyDuplicated(samples$sample_id),
    !anyDuplicated(samples[, .(donor_id, day)]),
    !anyDuplicated(triplets$triplet_id),
    !anyDuplicated(triplets[, .(rsnp, gene_id, tf_gene_id)]),
    !anyDuplicated(ase[, .(rsnp, gene_id, donor_id, day)]),
    setequal(setdiff(names(expression), "gene_id"), samples$sample_id),
    all(ase$sample_id %in% samples$sample_id)
)

# Validate ASE sample assignments
sample_idx <- match(ase$sample_id, samples$sample_id)

stopifnot(
    all(ase$donor_id == samples$donor_id[sample_idx]),
    all(ase$day == samples$day[sample_idx])
)

# Validate haplotype-oriented allele counts
stopifnot(
    all(is.finite(ase$alt_hap_reads)),
    all(is.finite(ase$ref_hap_reads)),
    all(ase$alt_hap_reads >= 0),
    all(ase$ref_hap_reads >= 0),
    all(ase$alt_hap_reads == floor(ase$alt_hap_reads)),
    all(ase$ref_hap_reads == floor(ase$ref_hap_reads)),
    all(ase$alt_hap_reads + ase$ref_hap_reads == ase$total_reads),
    all(ase$total_reads >= qc$min_depth)
)

# Extract normalized expression of candidate transcription factors
tf_ids <- unique(triplets$tf_gene_id)

stopifnot(all(tf_ids %in% expression$gene_id))

tf <- copy(expression[gene_id %in% tf_ids])

setnames(tf, "gene_id", "tf_gene_id")

# Convert expression from wide to long format
tf <- melt(
    tf,
    id.vars = "tf_gene_id",
    variable.name = "sample_id",
    value.name = "tf_expr",
    variable.factor = FALSE
)

stopifnot(
    all(is.finite(tf$tf_expr)),
    !anyDuplicated(tf[, .(tf_gene_id, sample_id)]),
    setequal(tf$sample_id, samples$sample_id)
)

# Attach donor and time point metadata
tf <- merge(
    tf,
    samples,
    by = "sample_id"
)

stopifnot(
    nrow(tf) == length(tf_ids) * nrow(samples),
    !anyDuplicated(tf[, .(tf_gene_id, donor_id, day)])
)

# Extract baseline TF expression for every donor
baseline <- tf[day == 0, .(
    tf_gene_id,
    donor_id,
    baseline_tf = tf_expr
)]

stopifnot(
    !anyDuplicated(baseline[, .(tf_gene_id, donor_id)]),
    nrow(baseline) == length(tf_ids) * uniqueN(tf$donor_id)
)

n_tf_observations <- nrow(tf)

tf <- merge(
    tf,
    baseline,
    by = c("tf_gene_id", "donor_id"),
    all.x = TRUE
)

stopifnot(
    nrow(tf) == n_tf_observations,
    all(is.finite(tf$baseline_tf))
)

# Calculate TF expression changes relative to donor-specific baseline
tf[, delta_tf := tf_expr - baseline_tf]

stopifnot(
    all(is.finite(tf$delta_tf)),
    all(tf[day == 0]$delta_tf == 0)
)

setorder(tf, tf_gene_id, donor_id, day)

write_tsv(
    tf,
    file.path(input_dir, "tf_expression.tsv")
)

# Summarize longitudinal TF expression changes
expression_summary <- tf[, .(
    n_observations = .N,
    n_donors = uniqueN(donor_id),
    mean_delta = mean(delta_tf),
    median_delta = as.numeric(median(delta_tf)),
    sd_delta = sd(delta_tf)
), by = day]

setorder(expression_summary, day)

write_tsv(
    expression_summary,
    file.path(qc_dir, "tf_expression_changes.tsv")
)

# Calculate the expected number of model observations
pair_sizes <- ase[, .(
    n_ase = .N
), by = .(rsnp, gene_id)]

triplet_sizes <- triplets[, .(
    n_triplets = .N
), by = .(rsnp, gene_id)]

expected <- merge(
    triplet_sizes,
    pair_sizes,
    by = c("rsnp", "gene_id"),
    all.x = TRUE
)

stopifnot(
    nrow(expected) == nrow(triplet_sizes),
    !anyNA(expected$n_ase)
)

expected_n <- sum(
    as.double(expected$n_ase) * expected$n_triplets
)

# Attach candidate TFs to haplotype-oriented ASE observations
model_data <- merge(
    ase,
    triplets[, .(
        triplet_id,
        rsnp,
        gene_id,
        tf_gene_id,
        tf_symbol,
        motif_delta,
        biotype
    )],
    by = c("rsnp", "gene_id"),
    allow.cartesian = TRUE
)

stopifnot(nrow(model_data) == expected_n)

# Include configured metadata covariates when available
covariates <- unlist(config$model$covariates)

missing_covariates <- setdiff(
    covariates,
    union(names(tf), names(model_data))
)

if (length(missing_covariates) > 0L)
    stop(
        "Missing configured covariates: ",
        paste(missing_covariates, collapse = ", ")
    )

extra_cols <- intersect(
    c("batch", covariates),
    names(tf)
)

extra_cols <- setdiff(extra_cols, names(model_data))

expression_columns <- unique(c(
    "sample_id",
    "tf_gene_id",
    "tf_expr",
    "baseline_tf",
    "delta_tf",
    extra_cols
))

# Attach TF expression predictors using exact donor-day sample IDs
model_data <- merge(
    model_data,
    tf[, ..expression_columns],
    by = c("sample_id", "tf_gene_id"),
    all.x = TRUE
)

stopifnot(
    nrow(model_data) == expected_n,
    all(is.finite(model_data$tf_expr)),
    all(is.finite(model_data$baseline_tf)),
    all(is.finite(model_data$delta_tf)),
    !anyDuplicated(model_data[, .(triplet_id, donor_id, day)]),
    setequal(model_data$triplet_id, triplets$triplet_id)
)

# Validate longitudinal trajectories for every triplet and donor
trajectories <- model_data[, .(
    n_days = uniqueN(day),
    baseline = any(day == 0)
), by = .(triplet_id, donor_id)]

stopifnot(
    all(trajectories$baseline),
    all(trajectories$n_days >= qc$min_timepoints),
    all(model_data[day == 0]$delta_tf == 0),
    all(model_data[day == 0]$dASE == 0)
)

# Verify the number of informative donors for every triplet
donor_counts <- trajectories[, .(
    actual_n_donors = .N
), by = triplet_id]

donor_counts <- merge(
    triplets[, .(triplet_id, n_donors)],
    donor_counts,
    by = "triplet_id",
    all.x = TRUE
)

stopifnot(
    nrow(donor_counts) == nrow(triplets),
    !anyNA(donor_counts$actual_n_donors),
    all(donor_counts$actual_n_donors == donor_counts$n_donors),
    all(donor_counts$actual_n_donors >= qc$min_het_donors)
)

# Save the complete model input
setorder(model_data, triplet_id, donor_id, day)

write_tsv(
    model_data,
    file.path(input_dir, "model_input.tsv")
)

# Summarize model observations by time point
day_summary <- model_data[, .(
    n_observations = .N,
    n_donors = uniqueN(donor_id),
    n_triplets = uniqueN(triplet_id)
), by = day]

setorder(day_summary, day)

write_tsv(
    day_summary,
    file.path(qc_dir, "model_input_by_day.tsv")
)

# Summarize longitudinal trajectory completeness
trajectory_summary <- trajectories[, .(
    n_trajectories = .N
), by = n_days]

trajectory_summary[, pct :=
    round(100 * n_trajectories / nrow(trajectories), 2)]

setorder(trajectory_summary, n_days)

write_tsv(
    trajectory_summary,
    file.path(qc_dir, "model_input_trajectories.tsv")
)

# Summarize model observations by target gene biotype
biotype_summary <- model_data[, .(
    n_observations = .N,
    n_triplets = uniqueN(triplet_id),
    n_donors = uniqueN(donor_id),
    n_genes = uniqueN(gene_id),
    n_tfs = uniqueN(tf_gene_id)
), by = biotype]

write_tsv(
    biotype_summary,
    file.path(qc_dir, "model_input_biotypes.tsv")
)

# Summarize the complete model input
summary_table <- data.table(
    metric = c(
        "TF expression observations",
        "Model observations",
        "Candidate triplets",
        "Regulatory SNPs",
        "Target genes",
        "TF genes",
        "Donors",
        "Donor-triplet trajectories",
        "Complete four-day trajectories"
    ),
    count = c(
        nrow(tf),
        nrow(model_data),
        uniqueN(model_data$triplet_id),
        uniqueN(model_data$rsnp),
        uniqueN(model_data$gene_id),
        uniqueN(model_data$tf_gene_id),
        uniqueN(model_data$donor_id),
        nrow(trajectories),
        sum(trajectories$n_days == 4L)
    )
)

write_tsv(
    summary_table,
    file.path(qc_dir, "model_input_summary.tsv")
)

# Report longitudinal predictor and model input statistics
cat("\n=== TF expression changes by day ===\n")
print(expression_summary)

cat("\n=== Final model input ===\n")
print(summary_table)

cat("\n=== Model observations by day ===\n")
print(day_summary)

cat("\n=== Donor-triplet trajectories ===\n")
print(trajectory_summary)

cat("\n=== Model input by target gene biotype ===\n")
print(biotype_summary)

cat("\n=== TF expression distribution ===\n")
print(summary(model_data$tf_expr))
cat("SD:", sd(model_data$tf_expr), "\n")

cat("\n=== TF expression changes after baseline ===\n")
print(summary(model_data[day > 0]$delta_tf))
cat("SD:", sd(model_data[day > 0]$delta_tf), "\n")