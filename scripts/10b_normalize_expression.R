# Normalize pseudobulk Salmon estimated counts.
# Generate continuous log2 CPM expression predictors.
# No differential expression testing is performed.

source("scripts/common.R")

suppressPackageStartupMessages(library(edgeR))

x <- read_tsv("intermediate/pseudobulk_counts.tsv")

ids <- x$gene_id

m <- as.matrix(x[, -1])
rownames(m) <- ids

# Match sample metadata to expression columns.
s <- read_tsv("intermediate/samples.tsv")
s <- s[match(colnames(m), sample_id)]

stopifnot(
    identical(s$sample_id, colnames(m)),
    !anyDuplicated(ids),
    all(is.finite(m)),
    all(m >= 0),
    all(colSums(m) > 0)
)

cat("=== Input expression matrix ===\n")
cat("Genes:", nrow(m), "\n")
cat("Samples:", ncol(m), "\n")

# Retain fractional Salmon estimated counts.
y <- DGEList(counts = m)

# TMM normalization adjusts for differences in
# library size and RNA composition.
y <- calcNormFactors(y, method = "TMM")

cat("\n=== TMM normalization factors ===\n")
print(summary(y$samples$norm.factors))

# Effective library sizes.
effective_lib <- (
    y$samples$lib.size *
    y$samples$norm.factors
)

cat("\n=== Effective library sizes ===\n")
print(summary(effective_lib))

# Generate continuous log2 CPM predictors.
logcpm <- cpm(
    y,
    log = TRUE,
    prior.count = 1
)

stopifnot(all(is.finite(logcpm)))

out <- as.data.table(
    logcpm,
    keep.rownames = "gene_id"
)

write_tsv(
    out,
    "intermediate/logcpm.tsv"
)

# Save normalization diagnostics.
qc <- data.table(
    sample_id = colnames(m),
    library_size = y$samples$lib.size,
    norm_factor = y$samples$norm.factors,
    effective_library_size = effective_lib
)

write_tsv(
    qc,
    "results/qc/expression_normalization.tsv"
)

cat("\n=== Normalized expression matrix ===\n")
cat("Genes:", nrow(logcpm), "\n")
cat("Samples:", ncol(logcpm), "\n")

cat("\n=== Log2 CPM distribution ===\n")
print(summary(as.vector(logcpm)))

cat("\nNormalization complete.\n")
