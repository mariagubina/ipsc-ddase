# Construct longitudinal TF expression predictors.
# Join predictors to haplotype-oriented ASE counts.
# Use stable Ensembl IDs rather than gene symbols.

source("scripts/common.R")

# --------------------------------------------------
# 1. Load input datasets
# --------------------------------------------------

x <- read_tsv("intermediate/logcpm.tsv")

trip <- read_tsv(
    "intermediate/v3/xie/motif_triplets.tsv"
)

samples <- read_tsv(
    "intermediate/samples.tsv"
)

a <- read_tsv(
    "intermediate/v3/xie/oriented_ase_all_snps.tsv"
)

assert_cols(trip, c(
    "triplet_id", "rsnp", "gene_id",
    "tf_gene_id", "tf_symbol", "motif_delta"
))

assert_cols(samples, c(
    "sample_id", "donor_id", "day"
))

stopifnot(
    !anyDuplicated(x$gene_id),
    !anyDuplicated(samples$sample_id),
    !anyDuplicated(trip$triplet_id),
    !anyDuplicated(
        trip[, .(rsnp, gene_id, tf_gene_id)]
    )
)

# --------------------------------------------------
# 2. Extract normalized TF expression
# --------------------------------------------------

tf_ids <- unique(trip$tf_gene_id)

stopifnot(all(tf_ids %in% x$gene_id))

tf <- copy(x[gene_id %in% tf_ids])

setnames(tf, "gene_id", "tf_gene_id")

# Convert wide expression matrix into long format:
# one TF gene per donor-day sample.

tf <- melt(
    tf,
    id.vars = "tf_gene_id",
    variable.name = "sample_id",
    value.name = "tf_expr",
    variable.factor = FALSE
)

stopifnot(
    all(is.finite(tf$tf_expr)),
    !anyDuplicated(
        tf[, .(tf_gene_id, sample_id)]
    ),
    setequal(tf$sample_id, samples$sample_id)
)

tf <- merge(
    tf,
    samples,
    by = "sample_id"
)

stopifnot(
    nrow(tf) == length(tf_ids) * nrow(samples),
    !anyDuplicated(
        tf[, .(tf_gene_id, donor_id, day)]
    )
)

cat("=== TF expression matrix ===\n")

cat("TF genes:", uniqueN(tf$tf_gene_id), "\n")
cat("Donors:", uniqueN(tf$donor_id), "\n")
cat("Samples:", uniqueN(tf$sample_id), "\n")
cat("Observations:", nrow(tf), "\n")

# --------------------------------------------------
# 3. Calculate longitudinal TF expression changes
# --------------------------------------------------

baseline <- tf[
    day == 0,
    .(
        tf_gene_id,
        donor_id,
        baseline_tf = tf_expr
    )
]

stopifnot(
    !anyDuplicated(
        baseline[, .(tf_gene_id, donor_id)]
    ),
    nrow(baseline) ==
        length(tf_ids) * uniqueN(tf$donor_id)
)

n_before <- nrow(tf)

tf <- merge(
    tf,
    baseline,
    by = c("tf_gene_id", "donor_id")
)

stopifnot(nrow(tf) == n_before)

# Expression is already on the log2 CPM scale.
# Subtraction therefore represents a log2 change.

tf[, delta_tf := tf_expr - baseline_tf]

stopifnot(
    all(is.finite(tf$delta_tf)),
    all(tf[day == 0]$delta_tf == 0)
)

# Use stable IDs as the legacy 'tf' key.
# The human-readable symbol remains separate.

tf[, tf := tf_gene_id]

write_tsv(
    tf,
    "intermediate/v3/xie/tf_expression.tsv"
)

cat("\n=== TF expression changes by day ===\n")

print(tf[, .(
    n = .N,
    mean_delta = mean(delta_tf),
    median_delta = median(delta_tf),
    sd_delta = sd(delta_tf)
), by = day][order(day)])

# --------------------------------------------------
# 4. Attach TF candidates to oriented ASE
# --------------------------------------------------

stopifnot(
    !anyDuplicated(
        a[, .(rsnp, gene_id, donor_id, day)]
    )
)

# Calculate the expected number of observations
# before constructing the larger model input.

pair_sizes <- a[, .(
    n_ase = .N
), by = .(rsnp, gene_id)]

trip_sizes <- trip[, .(
    n_triplets = .N
), by = .(rsnp, gene_id)]

expected <- merge(
    pair_sizes,
    trip_sizes,
    by = c("rsnp", "gene_id")
)

expected_n <- sum(
    expected$n_ase * expected$n_triplets
)

cat("\nExpected model observations:",
    expected_n, "\n")

# Keep the ASE columns for downstream QC
# and sensitivity analyses.

d <- merge(
    a,
    trip[, .(
        triplet_id,
        rsnp,
        gene_id,
        tf_gene_id,
        tf_symbol,
        motif_delta
    )],
    by = c("rsnp", "gene_id"),
    allow.cartesian = TRUE
)

stopifnot(nrow(d) == expected_n)

# --------------------------------------------------
# 5. Attach the corresponding TF expression values
# --------------------------------------------------

# Metadata covariates are optional.
# Include them only if they exist.

extra_cols <- intersect(
    c(
        "batch",
        "pseudotime",
        unlist(cfg$model$covariates)
    ),
    names(tf)
)

# Avoid duplicated columns in the expression join.

extra_cols <- setdiff(extra_cols, names(d))

expr_cols <- unique(c(
    "sample_id",
    "tf_gene_id",
    "tf_expr",
    "baseline_tf",
    "delta_tf",
    extra_cols
))

d <- merge(
    d,
    tf[, ..expr_cols],
    by = c("sample_id", "tf_gene_id"),
    all.x = TRUE
)

stopifnot(
    nrow(d) == expected_n,
    all(is.finite(d$tf_expr)),
    all(is.finite(d$baseline_tf)),
    all(is.finite(d$delta_tf)),
    !anyDuplicated(
        d[, .(triplet_id, donor_id, day)]
    ),
    setequal(d$triplet_id, trip$triplet_id)
)

# Compatibility with downstream scripts that
# use rsnp + gene_id + tf as grouping keys.

d[, tf := tf_gene_id]

# --------------------------------------------------
# 6. Validate longitudinal trajectories
# --------------------------------------------------

trajectories <- d[, .(
    n_days = uniqueN(day),
    baseline = any(day == 0)
), by = .(triplet_id, donor_id)]

stopifnot(
    all(trajectories$baseline),
    all(trajectories$n_days >= q$min_timepoints),
    all(d[day == 0]$delta_tf == 0),
    all(d[day == 0]$dASE == 0)
)

# Check that donor counts agree with stage 11a.

donor_counts <- trajectories[, .(
    actual_n_donors = .N
), by = triplet_id]

donor_counts <- merge(
    donor_counts,
    trip[, .(triplet_id, n_donors)],
    by = "triplet_id"
)

stopifnot(
    nrow(donor_counts) == nrow(trip),
    all(
        donor_counts$actual_n_donors ==
        donor_counts$n_donors
    )
)

# --------------------------------------------------
# 7. Save model input
# --------------------------------------------------

setorder(d, triplet_id, donor_id, day)

write_tsv(
    d,
    "intermediate/v3/xie/model_input.tsv"
)

# --------------------------------------------------
# 8. QC summary
# --------------------------------------------------

cat("\n=== Final model input ===\n")

cat("Observations:", nrow(d), "\n")
cat("Triplets:", uniqueN(d$triplet_id), "\n")
cat("Regulatory SNPs:", uniqueN(d$rsnp), "\n")
cat("Target genes:", uniqueN(d$gene_id), "\n")
cat("TF genes:", uniqueN(d$tf_gene_id), "\n")
cat("Donors:", uniqueN(d$donor_id), "\n")

cat("\n=== Observations by day ===\n")

print(d[, .N, by = day][order(day)])

cat("\n=== Donor-triplet trajectories ===\n")

print(
    trajectories[, .N, by = n_days][order(n_days)]
)

cat("\n=== TF expression distribution ===\n")
print(summary(d$tf_expr))

cat("\n=== TF expression change distribution ===\n")
print(summary(d[day > 0]$delta_tf))

cat("\n=== Model input memory usage ===\n")
print(object.size(d), units = "MiB")

cat("\nStage 11 complete.\n")
