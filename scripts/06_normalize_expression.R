# Normalize pseudobulk expression using TMM and calculate log2 CPM
# No differential expression testing is performed

source("scripts/common.R")
suppressPackageStartupMessages(library(edgeR))

# Load the pseudobulk expression matrix
expression_pb <- read_tsv("intermediate/pseudobulk_counts.tsv")
gene_ids <- expression_pb$gene_id
counts <- as.matrix(expression_pb[, -1])
rownames(counts) <- gene_ids

# Load and align sample metadata
samples <- read_tsv("intermediate/samples.tsv")

stopifnot(
    !anyDuplicated(samples$sample_id),
    !anyDuplicated(colnames(counts)),
    setequal(samples$sample_id, colnames(counts))
)

samples <- samples[match(colnames(counts), sample_id)]

# Validate expression counts and sample identifiers
stopifnot(
    identical(samples$sample_id, colnames(counts)),
    !anyNA(gene_ids),
    !anyDuplicated(gene_ids),
    all(is.finite(counts)),
    all(counts >= 0),
    all(colSums(counts) > 0)
)

# Retain fractional Salmon estimated counts
dge <- DGEList(counts = counts)

# Adjust for differences in library size and RNA composition
dge <- normLibSizes(dge, method = "TMM")
norm_factors <- dge$samples$norm.factors
library_sizes <- dge$samples$lib.size
effective_sizes <- library_sizes * norm_factors

# Calculate normalized log2 CPM
logcpm <- cpm(dge, log = TRUE, prior.count = 1)
stopifnot(all(is.finite(logcpm)))

# Save normalized gene expression
expression_norm <- as.data.table(logcpm, keep.rownames = "gene_id")
write_tsv(expression_norm, "intermediate/logcpm.tsv")

# Save sample-level normalization diagnostics
normalization_qc <- data.table(
    sample_id = colnames(counts),
    library_size = library_sizes,
    norm_factor = norm_factors,
    effective_library_size = effective_sizes
)

write_tsv(normalization_qc, "results/qc/expression_normalization.tsv")

# Report normalization statistics
cat("\nTMM normalization factors:\n")
print(round(summary(norm_factors), 3))

cat("\nLibrary sizes (million counts):\n")
library_summary <- rbind(
    Original = summary(library_sizes / 1e6),
    Effective = summary(effective_sizes / 1e6)
)
print(round(library_summary, 2))

cat("\nLog2 CPM distribution:\n")
print(round(summary(as.vector(logcpm)), 3))
