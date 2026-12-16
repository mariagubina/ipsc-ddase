# Predict allele-specific effects on transcription factor binding motifs

source("scripts/common.R")

suppressPackageStartupMessages({
    library(motifbreakR)
    library(MotifDb)
    library(BSgenome.Hsapiens.UCSC.hg19)
    library(BiocParallel)
})

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"
batch_dir <- file.path(input_dir, "motif_batches")

workers <- config$motif$threads
batch_size <- 200L
threshold <- config$motif$pvalue
genome <- BSgenome.Hsapiens.UCSC.hg19

dir.create(batch_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

# Optionally reuse completed motif predictions from a previous analysis
args <- commandArgs(trailingOnly = TRUE)

previous_dir <- NULL

if (length(args) > 0) {
    if (length(args) != 2 || args[1] != "--reuse-dir")
        stop("Usage: Rscript scripts/12a_motifbreakR.R [--reuse-dir PATH]")

    previous_dir <- args[2]
}

# Load human HOCOMOCO v13 motif models
motifs <- MotifDb::query(MotifDb::MotifDb, "Hsapiens")
metadata <- as.data.frame(S4Vectors::mcols(motifs))

keep <- (
    metadata$dataSource == "HOCOMOCOv13" &
    metadata$organism == "Hsapiens"
)

pwms <- motifs[keep]

stopifnot(length(pwms) > 0)

write_tsv(
    as.data.table(metadata[keep, ]),
    file.path(qc_dir, "motif_database.tsv")
)

cat("HOCOMOCO v13 motif models:", length(pwms), "\n")
cat("TF symbols:", uniqueN(na.omit(metadata$geneSymbol[keep])), "\n")

# Load and validate informative SNPs
vcf_path <- file.path(input_dir, "informative_snps.vcf")
vcf <- fread(vcf_path, skip = "#CHROM")
ids <- vcf$ID

stopifnot(
    nrow(vcf) > 0,
    !anyDuplicated(ids),
    config$genome == "GRCh37"
)

# Verify that SNP identifiers encode the exact coordinates and alleles
expected_ids <- paste(
    sub("^chr", "", vcf[["#CHROM"]]),
    vcf$POS, vcf$REF, vcf$ALT, sep = "_"
)

stopifnot(identical(ids, expected_ids))

# Independently validate REF alleles against the reference genome
positions <- GenomicRanges::GRanges(
    seqnames = vcf[["#CHROM"]],
    ranges = IRanges::IRanges(start = vcf$POS, width = 1)
)

reference_alleles <- as.character(BSgenome::getSeq(genome, positions))

if (any(reference_alleles != vcf$REF)) {
    print(vcf[reference_alleles != REF])
    stop("Reference allele mismatches")
}

cat("Reference allele matches:", nrow(vcf), "/", nrow(vcf), "\n")

# Define scoring parameters required for checkpoint compatibility
scoring_signature <- list(
    motifbreakR = as.character(packageVersion("motifbreakR")),
    MotifDb = as.character(packageVersion("MotifDb")),
    genome_version = as.character(
        packageVersion("BSgenome.Hsapiens.UCSC.hg19")
    ),
    motif_ids = names(pwms),
    threshold = threshold,
    method = "ic",
    filterp = TRUE
)

# Write RDS checkpoints atomically
save_checkpoint <- function(object, path) {
    temporary <- paste0(path, ".tmp")
    saveRDS(object, temporary)
    stopifnot(file.rename(temporary, path))
}

# Convert motifbreakR results to a tabular representation
convert_hits <- function(hits) {
    as.data.table(as.data.frame(hits, row.names = NULL))
}

# Recover compatible predictions from completed historical batches
read_previous_batches <- function(directory, required_ids) {
    signature <- readRDS(file.path(directory, "signature.rds"))

    # Verify scoring compatibility
    for (field in names(scoring_signature)) {
        if (!identical(signature[[field]], scoring_signature[[field]]))
            stop("Incompatible scoring parameter: ", field)
    }

    files <- list.files(
        directory,
        pattern = "^batch_.*[.]rds$",
        full.names = TRUE
    )

    stopifnot(length(files) > 0)

    processed <- character()
    tables <- list()

    for (path in files) {
        checkpoint <- readRDS(path)

        stopifnot(
            !is.null(checkpoint$snp_ids),
            !is.null(checkpoint$hits)
        )

        processed <- c(processed, checkpoint$snp_ids)

        if (length(checkpoint$hits) == 0L)
            next

        hits <- convert_hits(checkpoint$hits)

        stopifnot(all(hits$SNP_id %in% checkpoint$snp_ids))

        hits <- hits[SNP_id %in% required_ids]

        if (nrow(hits) > 0)
            tables[[length(tables) + 1L]] <- hits
    }

    # Include processed SNPs without predicted motif effects
    stopifnot(
        !anyDuplicated(processed),
        setequal(processed, signature$snp_ids)
    )

    list(
        snp_ids = intersect(processed, required_ids),
        hits = rbindlist(tables, use.names = TRUE)
    )
}

# Load previously calculated predictions when requested
previous_hits <- list()
reused_ids <- character()
source_summary <- list()

if (!is.null(previous_dir)) {
    previous_batches <- c(
        file.path(previous_dir, "motif_batches"),
        file.path(previous_dir, "v3/xie/motif_batches")
    )

    for (i in seq_along(previous_batches)) {
        previous <- read_previous_batches(previous_batches[i], ids)

        stopifnot(
            length(intersect(reused_ids, previous$snp_ids)) == 0L
        )

        reused_ids <- c(reused_ids, previous$snp_ids)
        previous_hits[[i]] <- previous$hits

        source_summary[[i]] <- data.table(
            source = paste0("Previous_", i),
            n_snps = length(previous$snp_ids),
            n_hits = nrow(previous$hits)
        )
    }
}

# Identify SNPs requiring new motif predictions
new_ids <- setdiff(ids, reused_ids)

cat("\n=== SNP selection ===\n")
cat("Informative SNPs:", length(ids), "\n")
cat("Previously processed SNPs:", length(reused_ids), "\n")
cat("SNPs requiring new predictions:", length(new_ids), "\n")

new_hits <- list()
processed_new <- character()

if (length(new_ids) > 0) {
    # Construct a VCF containing only unprocessed informative SNPs
    new_vcf <- file.path(input_dir, "new_informative_snps.vcf")
    new_vcf_gz <- paste0(new_vcf, ".gz")

    lines <- readLines(vcf_path)
    headers <- lines[startsWith(lines, "#")]
    records <- lines[!startsWith(lines, "#")]

    stopifnot(length(records) == nrow(vcf))

    writeLines(
        c(headers, records[ids %in% new_ids]),
        new_vcf
    )

    # Compress and index the VCF for motifbreakR
    stopifnot(system2(
        "bgzip", c("-c", shQuote(new_vcf)),
        stdout = new_vcf_gz
    ) == 0L)

    stopifnot(system2(
        "tabix", c("-f", "-p", "vcf", shQuote(new_vcf_gz))
    ) == 0L)

    # Import SNPs into motifbreakR
    snps <- snps.from.file(
        file = new_vcf_gz,
        search.genome = genome,
        format = "vcf"
    )

    snp_ids <- as.character(snps$SNP_id)

    stopifnot(
        !anyDuplicated(snp_ids),
        setequal(snp_ids, new_ids)
    )

    # Define independent scoring batches
    batches <- split(
        seq_along(snps),
        ceiling(seq_along(snps) / batch_size)
    )

    # Record inputs and scoring parameters for new checkpoints
    signature <- c(
        scoring_signature,
        list(
            batch_size = batch_size,
            snp_ids = snp_ids
        )
    )

    signature_file <- file.path(batch_dir, "signature.rds")

    if (file.exists(signature_file)) {
        if (!identical(readRDS(signature_file), signature))
            stop("Checkpoint signature changed; use a clean batch directory")
    } else {
        stopifnot(length(list.files(
            batch_dir, pattern = "^batch_.*[.]rds$"
        )) == 0L)

        save_checkpoint(signature, signature_file)
    }

    # Score new SNPs and preserve completed batches
    for (i in seq_along(batches)) {
        idx <- batches[[i]]

        path <- file.path(
            batch_dir, sprintf("batch_%03d.rds", i)
        )

        cat(sprintf(
            "\nBatch %d/%d: %d SNPs\n",
            i, length(batches), length(idx)
        ))

        if (file.exists(path)) {
            checkpoint <- readRDS(path)

            stopifnot(identical(
                checkpoint$snp_ids,
                snp_ids[idx]
            ))

            cat("Checkpoint reused\n")
        } else {
            hits <- motifbreakR(
                snpList = snps[idx],
                pwmList = pwms,
                threshold = threshold,
                method = "ic",
                filterp = TRUE,
                BPPARAM = MulticoreParam(workers)
            )

            checkpoint <- list(
                snp_ids = snp_ids[idx],
                hits = hits
            )

            save_checkpoint(checkpoint, path)
        }

        processed_new <- c(processed_new, checkpoint$snp_ids)

        cat("Motif hits:", length(checkpoint$hits), "\n")

        if (length(checkpoint$hits) > 0) {
            hits <- convert_hits(checkpoint$hits)

            stopifnot(all(hits$SNP_id %in% checkpoint$snp_ids))

            new_hits[[length(new_hits) + 1L]] <- hits
        }

        rm(checkpoint)
        invisible(gc())
    }
}

# Verify complete coverage of the current SNP selection
processed <- c(reused_ids, processed_new)

stopifnot(
    !anyDuplicated(processed),
    setequal(processed_new, new_ids),
    setequal(processed, ids)
)

# Combine historical and newly calculated predictions
new_hits <- rbindlist(new_hits, use.names = TRUE)
tables <- c(previous_hits, list(new_hits))
tables <- Filter(function(x) nrow(x) > 0L, tables)

if (length(tables) == 0L)
    stop("No motif effects predicted for informative SNPs")

# Require consistent motifbreakR output columns
for (table in tables) {
    stopifnot(setequal(names(table), names(tables[[1L]])))
}

hits <- rbindlist(tables, use.names = TRUE)

require_columns(hits, c(
    "SNP_id", "REF", "ALT", "geneSymbol",
    "providerId", "pctRef", "pctAlt", "effect"
))

# Verify allele consistency after combining predictions
vcf_idx <- match(hits$SNP_id, ids)

stopifnot(
    !anyNA(vcf_idx),
    all(hits$REF == vcf$REF[vcf_idx]),
    all(hits$ALT == vcf$ALT[vcf_idx])
)

# Save the complete motif prediction table
write_tsv(hits, file.path(input_dir, "motif_hits_raw.tsv"))

# Summarize prediction sources
source_summary[[length(source_summary) + 1L]] <- data.table(
    source = "New",
    n_snps = length(new_ids),
    n_hits = nrow(new_hits)
)

source_summary <- rbindlist(source_summary)

write_tsv(
    source_summary,
    file.path(qc_dir, "motif_prediction_sources.tsv")
)

# Summarize prediction results
summary <- data.table(
    metric = c(
        "Processed SNPs",
        "Reused SNPs",
        "New SNPs",
        "Total motif hits",
        "SNPs with motif hits",
        "SNPs without motif hits",
        "TF symbols",
        "SNP-TF combinations"
    ),
    count = c(
        length(processed),
        length(reused_ids),
        length(new_ids),
        nrow(hits),
        uniqueN(hits$SNP_id),
        length(setdiff(ids, hits$SNP_id)),
        uniqueN(na.omit(hits$geneSymbol)),
        uniqueN(hits, by = c("SNP_id", "geneSymbol"))
    )
)

write_tsv(summary, file.path(qc_dir, "motif_prediction_summary.tsv"))

cat("\n=== Prediction sources ===\n")
print(source_summary)

cat("\n=== Motif prediction summary ===\n")
print(summary)

cat("\n=== Effect categories ===\n")
print(table(hits$effect))

# Motif prediction summary
# SNPs with motif hits: 4352 (94.32%)
# SNPs without motif hits: 262 (5.68%)
# Total motif hits: 27878
# Unique TF symbols: 974
# Unique SNP-TF symbol pairs: 26422

# Effect categories
# Strong: 21648 (77.65%)
# Weak: 6230 (22.35%)