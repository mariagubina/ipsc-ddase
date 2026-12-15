library(data.table)

base <- "intermediate/v3/xie"

# Load checkpoint signatures
sig1 <- readRDS("intermediate/motif_batches/signature.rds")
sig3 <- readRDS(file.path(base, "motif_batches/signature.rds"))

# Verify compatibility of motif scoring parameters
fields <- c("motifbreakR", "MotifDb", "genome_version",
            "motif_ids", "threshold", "method", "filterp")

for (field in fields) {
    stopifnot(field %in% names(sig1), field %in% names(sig3))
    stopifnot(identical(sig1[[field]], sig3[[field]]))
}

# Load complete V3 SNP set
v <- fread(file.path(base, "informative_snps.vcf"), skip = "#CHROM")
ids <- v$ID

shared <- intersect(ids, sig1$snp_ids)
new <- setdiff(ids, sig1$snp_ids)

stopifnot(!anyDuplicated(ids))
stopifnot(setequal(new, sig3$snp_ids))
stopifnot(length(intersect(sig1$snp_ids, sig3$snp_ids)) == 0)

# Load motif predictions
old_hits <- fread("intermediate/motif_hits_raw.tsv")
new_hits <- fread(file.path(base, "motif_hits_new.tsv"))

stopifnot(setequal(names(old_hits), names(new_hits)))
stopifnot(all(old_hits$SNP_id %in% sig1$snp_ids))
stopifnot(all(new_hits$SNP_id %in% new))

# Retain V1 predictions for shared SNPs
old_hits <- old_hits[SNP_id %in% shared]

# Combine predictions
z <- rbindlist(list(old_hits, new_hits), use.names = TRUE)

stopifnot(all(z$SNP_id %in% ids))

# Validate reference and alternative alleles
alleles <- merge(
    z[, .(SNP_id, REF, ALT)],
    v[, .(ID, REF, ALT)],
    by.x = "SNP_id", by.y = "ID"
)

stopifnot(
    nrow(alleles) == nrow(z),
    all(alleles$REF.x == alleles$REF.y),
    all(alleles$ALT.x == alleles$ALT.y)
)

# Save merged predictions
fwrite(z, file.path(base, "motif_hits_raw.tsv"), sep = "\t")

# Summarize results
cat("=== Compatibility checks: PASS ===\n")
cat("Processed SNPs:", length(ids), "\n")
cat("Reused SNPs:", length(shared), "\n")
cat("New SNPs:", length(new), "\n")
cat("Reused motif hits:", nrow(old_hits), "\n")
cat("New motif hits:", nrow(new_hits), "\n")
cat("Total motif hits:", nrow(z), "\n")
cat("SNPs with hits:", uniqueN(z$SNP_id), "\n")
cat("SNPs without hits:", length(setdiff(ids, z$SNP_id)), "\n")
cat("Unique TF symbols:", uniqueN(na.omit(z$geneSymbol)), "\n")
cat("Unique SNP-TF combinations:",
    uniqueN(z, by = c("SNP_id", "geneSymbol")), "\n")

cat("\nEffect categories:\n")
print(table(z$effect))

cat("\nMerge completed successfully.\n")