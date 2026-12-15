# Shared configuration and utility functions
suppressPackageStartupMessages(library(data.table))

# Load project configuration
config <- yaml::read_yaml("config.yml")
qc <- config$qc

# Create required output directories
for (directory in c("intermediate", "results/qc", "results/models", "results/figures", "logs")) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

# Read a tab-separated table
read_tsv <- function(path) {
    fread(path, sep = "\t", na.strings = c("NA", ""), check.names = FALSE)
}

# Write a table atomically
write_tsv <- function(x, path) {
    temporary <- paste0(path, ".tmp")
    fwrite(x, temporary, sep = "\t", na = "NA")

    if (!file.rename(temporary, path))
        stop("Cannot write ", path)
}

# Verify that all required columns are present
require_columns <- function(x, columns) {
    missing <- setdiff(columns, names(x))

    if (length(missing))
        stop("Missing columns: ", paste(missing, collapse = ", "))
}

# Backward compatibility with existing scripts
cfg <- config
q <- qc
assert_cols <- require_columns