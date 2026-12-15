source("scripts/model_helpers.R")

base <- "intermediate/v3/xie"
out <- "results/models/xie"
cache <- file.path(out, "checkpoints")

dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(cache, recursive = TRUE, showWarnings = FALSE)

workers <- 4L
batch_size <- 200L
setDTthreads(1L)

# Load V3 model input
path <- file.path(base, "model_input.tsv")
d <- read_tsv(path)

stopifnot(
    nrow(d) == 1656736L,
    uniqueN(d$triplet_id) == 18012L,
    !anyDuplicated(d[, .(triplet_id, donor_id, day)]),
    all(d$alt_hap_reads >= 0),
    all(d$ref_hap_reads >= 0),
    all(d$alt_hap_reads + d$ref_hap_reads > 0),
    all(d$tf == d$tf_gene_id)
)

keys <- unique(d[, .(
    triplet_id, rsnp, gene_id, tf_gene_id, tf
)])

setorder(keys, triplet_id)
stopifnot(nrow(keys) == 18012L)

# Split row indices rather than copying the full dataset
groups <- split(seq_len(nrow(d)), d$triplet_id)

# Checkpoint signature
signature <- list(
    files = tools::md5sum(c(
        path,
        "scripts/23a_glmm_xie.R",
        "scripts/model_helpers.R",
        "scripts/common.R"
    )),
    config = cfg,
    qc = q,
    R = R.version.string,
    packages = sapply(
        c("glmmTMB", "TMB", "data.table"),
        function(x) as.character(packageVersion(x))
    ),
    batch_size = batch_size
)

signature_file <- file.path(cache, "signature.rds")

if (file.exists(signature_file)) {
    stopifnot(identical(readRDS(signature_file), signature))
} else {
    stopifnot(length(list.files(cache)) == 0L)
    saveRDS(signature, signature_file)
}

# Fit one triplet
fit_one <- function(i) {
    k <- keys[i]
    x <- d[groups[[k$triplet_id]]]
    warnings <- character()

    result <- tryCatch(
        withCallingHandlers(
            primary(x)$result,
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
        k,
        data.table(
            motif_delta = x$motif_delta[1],
            warnings = paste(unique(warnings), collapse = "; ")
        ),
        result
    )
}

# Construct batches
batches <- split(
    seq_len(nrow(keys)),
    ceiling(seq_len(nrow(keys)) / batch_size)
)

cat("=== V3 Xie GLMM ===\n")
cat("Triplets:", nrow(keys), "\n")
cat("Observations:", nrow(d), "\n")
cat("Workers:", workers, "\n")
cat("Batches:", length(batches), "\n\n")

# Fit models with resumable checkpoints
for (j in seq_along(batches)) {
    ids <- batches[[j]]
    checkpoint <- file.path(
        cache, sprintf("batch_%03d.rds", j)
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

    res <- parallel::mclapply(
        ids,
        fit_one,
        mc.cores = workers,
        mc.preschedule = TRUE
    )

    stopifnot(all(vapply(res, is.data.table, logical(1))))

    r <- rbindlist(res, fill = TRUE)

    stopifnot(
        nrow(r) == length(ids),
        identical(r$triplet_id, keys$triplet_id[ids])
    )

    temporary <- paste0(checkpoint, ".tmp")
    saveRDS(r, temporary)
    stopifnot(file.rename(temporary, checkpoint))

    elapsed <- as.numeric(
        difftime(Sys.time(), started, units = "secs")
    )

    cat(sprintf(
        "Batch %d/%d | models: %d | valid: %d | failed: %d | %.1f s\n",
        j, length(batches), nrow(r),
        sum(!is.na(r$pvalue)),
        sum(is.na(r$pvalue)), elapsed
    ))

    flush.console()
    gc(verbose = FALSE)
}

# Combine completed batches
files <- file.path(
    cache,
    sprintf("batch_%03d.rds", seq_along(batches))
)

r <- rbindlist(lapply(files, readRDS), fill = TRUE)

stopifnot(
    nrow(r) == 18012L,
    !anyDuplicated(r$triplet_id),
    setequal(r$triplet_id, keys$triplet_id)
)

r[, `:=`(
    pilot = FALSE,
    predictor = "TF_expression"
)]

write_tsv(r, file.path(out, "glmm_raw.tsv"))

cat("\n=== Final model summary ===\n")
cat("Total models:", nrow(r), "\n")
cat("Successful:", sum(!is.na(r$pvalue)), "\n")
cat("Failed:", sum(is.na(r$pvalue)), "\n")
cat("Nominal p < 0.05:", sum(r$pvalue < 0.05, na.rm = TRUE), "\n")

cat("\n=== Model status ===\n")
print(r[, .N, by = status][order(-N)])

cat("\n=== P-value distribution ===\n")
print(summary(r$pvalue))

cat("\nGLMM completed successfully.\n")
