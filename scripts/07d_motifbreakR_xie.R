source("scripts/common.R")

suppressPackageStartupMessages({
    library(motifbreakR)
    library(MotifDb)
    library(BSgenome.Hsapiens.UCSC.hg19)
    library(BiocParallel)
    library(data.table)
})

# --------------------------------------------------
# Configuration
# --------------------------------------------------

workers <- 4L
batch_size <- 200L

outdir <- "intermediate/v3/xie/motif_batches"

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

vcf_plain <- "intermediate/v3/xie/new_informative_snps.vcf"
vcf_gz <- paste0(vcf_plain, ".gz")

genome <- BSgenome.Hsapiens.UCSC.hg19

# --------------------------------------------------
# Load HOCOMOCO v13
# --------------------------------------------------

cat("=== Loading HOCOMOCO v13 ===\n")

m <- MotifDb::query(MotifDb::MotifDb, "Hsapiens")
meta <- as.data.frame(S4Vectors::mcols(m))

keep <- (
    meta$dataSource == "HOCOMOCOv13" &
    meta$organism == "Hsapiens"
)

pwms <- m[keep]

stopifnot(length(pwms) > 0)

cat("Motif models:", length(pwms), "\n")
cat(
    "Unique TF symbols:",
    length(unique(na.omit(meta$geneSymbol[keep]))),
    "\n"
)

# Preserve the complete motif annotation for subsequent
# TF identifier harmonization.

fwrite(
    as.data.table(meta[keep, ]),
    "results/qc/xie/motif_database.tsv",
    sep = "\t"
)

# --------------------------------------------------
# Independently validate VCF reference alleles
# --------------------------------------------------

cat("\n=== Reference allele validation ===\n")

v <- fread(
    vcf_plain,
    skip = "#CHROM",
    header = TRUE
)

stopifnot(!anyDuplicated(v$ID))

gr <- GenomicRanges::GRanges(
    seqnames = v[["#CHROM"]],
    ranges = IRanges::IRanges(
        start = v$POS,
        width = 1
    )
)

ref <- as.character(BSgenome::getSeq(genome, gr))

cat("VCF records:", nrow(v), "\n")
cat("REF matches:", sum(ref == v$REF), "\n")
cat("REF mismatches:", sum(ref != v$REF), "\n")

if (any(ref != v$REF)) {
    print(v[ref != REF])
    stop("Reference allele mismatches")
}

# --------------------------------------------------
# Import SNPs
# --------------------------------------------------

snps <- snps.from.file(
    file = vcf_gz,
    search.genome = genome,
    format = "vcf"
)

cat("Imported SNPs:", length(snps), "\n")

stopifnot(length(snps) == nrow(v))

stopifnot(
    setequal(as.character(snps$SNP_id), v$ID)
)

# --------------------------------------------------
# Define batches
# --------------------------------------------------

batches <- split(
    seq_along(snps),
    ceiling(seq_along(snps) / batch_size)
)

n_batches <- length(batches)

cat("\n=== Batch configuration ===\n")
cat("Workers:", workers, "\n")
cat("Batch size:", batch_size, "\n")
cat("Total batches:", n_batches, "\n")

# --------------------------------------------------
# Checkpoint compatibility
# --------------------------------------------------
# Prevent accidental reuse of results generated using
# different inputs, package versions or parameters.

signature <- list(
    vcf_md5 = tools::md5sum(vcf_plain),
    compressed_vcf_md5 = tools::md5sum(vcf_gz),
    script_md5 = tools::md5sum(
        "scripts/07d_motifbreakR_xie.R"
    ),
    motifbreakR = as.character(
        packageVersion("motifbreakR")
    ),
    MotifDb = as.character(
        packageVersion("MotifDb")
    ),
    genome_version = as.character(
        packageVersion("BSgenome.Hsapiens.UCSC.hg19")
    ),
    motif_ids = names(pwms),
    threshold = cfg$motif$pvalue,
    method = "ic",
    filterp = TRUE,
    batch_size = batch_size,
    snp_ids = as.character(snps$SNP_id)
)


# Verify compatibility with V1 predictions
previous_v1 <- readRDS("intermediate/motif_batches/signature.rds")

fields <- c(
    "motifbreakR", "MotifDb", "genome_version",
    "motif_ids", "threshold", "method", "filterp"
)

for (field in fields) {
    stopifnot(
        field %in% names(previous_v1),
        identical(signature[[field]], previous_v1[[field]])
    )
}

stopifnot(
    length(intersect(
        signature$snp_ids, previous_v1$snp_ids
    )) == 0
)

cat("V1 motif prediction compatibility: PASS\n")

signature_file <- file.path(
    outdir, "signature.rds"
)

if (file.exists(signature_file)) {

    previous <- readRDS(signature_file)

    if (!identical(previous, signature)) {
        stop(
            "Checkpoint signature changed. ",
            "Use a new batch directory or review ",
            "the existing checkpoints."
        )
    }

} else {

    if (length(list.files(
        outdir,
        pattern = "^batch_.*[.]rds$"
    )) > 0) {
        stop("Existing batches without a signature")
    }

    saveRDS(signature, signature_file)

}

# --------------------------------------------------
# Score each batch independently
# --------------------------------------------------

start_time <- Sys.time()

for (i in seq_along(batches)) {

    outfile <- file.path(
        outdir,
        sprintf("batch_%03d.rds", i)
    )

    idx <- batches[[i]]

    cat(sprintf(
        "\n[%d/%d] %d SNPs\n",
        i, n_batches, length(idx)
    ))

    # Reuse a completed checkpoint.
    if (file.exists(outfile)) {

        checkpoint <- readRDS(outfile)

        stopifnot(identical(
            checkpoint$snp_ids,
            as.character(snps$SNP_id[idx])
        ))

        cat(
            "Checkpoint reused:",
            length(checkpoint$hits),
            "hits\n"
        )

        rm(checkpoint)
        next
    }

    # Perform motif scoring.
    tm <- system.time({

        mb <- motifbreakR(
            snpList = snps[idx],
            pwmList = pwms,
            threshold = cfg$motif$pvalue,
            filterp = TRUE,
            method = "ic",
            BPPARAM = MulticoreParam(workers)
        )

    })

    # Save the raw GRanges object before conversion.
    checkpoint <- list(
        snp_ids = as.character(snps$SNP_id[idx]),
        hits = mb,
        elapsed = unname(tm["elapsed"])
    )

    # Atomic write: incomplete temporary files are
    # not treated as completed checkpoints.
    tmp <- paste0(outfile, ".tmp")

    saveRDS(checkpoint, tmp)

    stopifnot(file.rename(tmp, outfile))

    cat("Motif hits:", length(mb), "\n")
    cat("Batch elapsed:", tm["elapsed"], "seconds\n")

    cat(
        "Session elapsed:",
        round(as.numeric(difftime(
            Sys.time(),
            start_time,
            units = "mins"
        )), 2),
        "minutes\n"
    )

    # Release batch-specific objects before continuing.
    rm(mb, checkpoint)
    invisible(gc())
}

# --------------------------------------------------
# Combine completed batches
# --------------------------------------------------

cat("\n=== Combining completed batches ===\n")

files <- file.path(
    outdir,
    sprintf("batch_%03d.rds", seq_len(n_batches))
)

stopifnot(all(file.exists(files)))

checkpoints <- lapply(files, readRDS)

# Confirm that every input SNP was processed exactly once.
processed <- unlist(
    lapply(checkpoints, function(x) x$snp_ids),
    use.names = FALSE
)

stopifnot(
    !anyDuplicated(processed),
    setequal(processed, v$ID)
)

# Convert GRanges objects without duplicate row names.
tables <- lapply(checkpoints, function(x) {

    as.data.table(
        as.data.frame(
            x$hits,
            row.names = NULL
        )
    )

})

z <- rbindlist(tables, use.names = TRUE)

stopifnot(
    nrow(z) == sum(vapply(
        checkpoints,
        function(x) length(x$hits),
        integer(1)
    ))
)

stopifnot(nrow(z) > 0)

# --------------------------------------------------
# Validate final motif predictions
# --------------------------------------------------

assert_cols(
    z,
    c(
        "SNP_id", "REF", "ALT",
        "geneSymbol", "providerId",
        "pctRef", "pctAlt", "effect"
    )
)

stopifnot(all(z$SNP_id %in% v$ID))

alleles <- merge(
    z[, .(SNP_id, REF, ALT)],
    v[, .(ID, REF, ALT)],
    by.x = "SNP_id",
    by.y = "ID"
)

stopifnot(
    nrow(alleles) == nrow(z),
    all(alleles$REF.x == alleles$REF.y),
    all(alleles$ALT.x == alleles$ALT.y)
)

# --------------------------------------------------
# Save complete raw results
# --------------------------------------------------

fwrite(
    z,
    "intermediate/v3/xie/motif_hits_new.tsv.tmp",
    sep = "\t"
)

stopifnot(file.rename(
    "intermediate/v3/xie/motif_hits_new.tsv.tmp",
    "intermediate/v3/xie/motif_hits_new.tsv"
))

# Batch-level performance summary.
audit <- rbindlist(lapply(
    seq_along(checkpoints),
    function(i) {
        data.table(
            batch = i,
            n_snps = length(checkpoints[[i]]$snp_ids),
            n_hits = length(checkpoints[[i]]$hits),
            elapsed_seconds = checkpoints[[i]]$elapsed
        )
    }
))

fwrite(
    audit,
    "results/qc/xie/motif_batch_summary.tsv",
    sep = "\t"
)

# --------------------------------------------------
# Final summary
# --------------------------------------------------

cat("\n=== Final results ===\n")

cat("Processed SNPs:", length(processed), "\n")
cat("Total motif hits:", nrow(z), "\n")
cat("SNPs with hits:", uniqueN(z$SNP_id), "\n")
cat("Unique TF symbols:", uniqueN(z$geneSymbol), "\n")

cat(
    "Unique SNP-TF combinations:",
    uniqueN(z, by = c("SNP_id", "geneSymbol")),
    "\n"
)

cat("\nEffect categories:\n")
print(table(z$effect, useNA = "ifany"))

cat(
    "\nTotal motif scoring time:",
    round(sum(audit$elapsed_seconds) / 60, 2),
    "minutes\n"
)

cat("\nFull motif scoring completed successfully.\n")
