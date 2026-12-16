# Convert candidate regulatory SNP coordinates to GRCh38 for ADASTRA annotation

source("scripts/common.R")

suppressPackageStartupMessages({
    library(GenomicRanges)
    library(rtracklayer)
})

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load candidate SNPs and regulatory variant annotation
hits <- read_tsv(file.path(input_dir, "motif_hits_mapped.tsv"))
reg <- read_tsv(file.path(input_dir, "regulatory_snps.tsv"))

require_columns(hits, "SNP_id")
require_columns(reg, c(
    "variant_id", "rsid", "chrom", "pos", "ref", "alt"
))

stopifnot(
    config$genome == "GRCh37",
    config$adastra_build == "GRCh38"
)

ids <- unique(hits$SNP_id)

snps <- unique(reg[variant_id %in% ids, .(
    rsnp = variant_id,
    rsid,
    chr19 = paste0("chr", sub("^chr", "", chrom)),
    pos19 = as.integer(pos),
    ref19 = ref,
    alt19 = alt
)])

# Validate SNP coordinates and allele identities
stopifnot(
    !anyDuplicated(snps$rsnp),
    setequal(snps$rsnp, ids),
    all(snps$chr19 %in% paste0("chr", 1:22)),
    all(snps$pos19 > 0),
    all(snps$ref19 %in% c("A", "C", "G", "T")),
    all(snps$alt19 %in% c("A", "C", "G", "T")),
    all(snps$ref19 != snps$alt19)
)

expected_ids <- paste(
    sub("^chr", "", snps$chr19),
    snps$pos19,
    snps$ref19,
    snps$alt19,
    sep = "_"
)

stopifnot(identical(snps$rsnp, expected_ids))

# Construct single-nucleotide intervals on the forward strand
gr <- GRanges(
    seqnames = snps$chr19,
    ranges = IRanges(start = snps$pos19, width = 1),
    strand = "+"
)

# Load forward and reverse liftOver chains
forward <- import.chain(config$chain_forward)
reverse <- import.chain(config$chain)

# Convert GRCh37 coordinates to GRCh38
lifted <- liftOver(gr, forward)

snps[, n_mappings := lengths(lifted)]

snps[, lift_status := fcase(
    n_mappings == 0L, "unmapped",
    n_mappings > 1L, "multiple_mappings",
    default = "unique"
)]

snps[, `:=`(
    chr38 = NA_character_,
    pos38 = NA_integer_,
    lift_strand = NA_character_,
    roundtrip_pass = FALSE
)]

# Extract uniquely mapped intervals
i <- which(snps$n_mappings == 1L)

if (length(i) > 0L) {
    mapped <- unlist(lifted[i], use.names = FALSE)

    stopifnot(length(mapped) == length(i))

    snps[i, `:=`(
        chr38 = as.character(seqnames(mapped)),
        pos38 = start(mapped),
        lift_strand = as.character(strand(mapped))
    )]

    # Require single-nucleotide autosomal mappings
    valid <- (
        width(mapped) == 1L &
        as.character(seqnames(mapped)) %in% paste0("chr", 1:22) &
        as.character(strand(mapped)) %in% c("+", "-")
    )

    snps[i[!valid], lift_status := "invalid_interval"]

    i <- i[valid]
    mapped <- mapped[valid]

    # Validate mappings by converting coordinates back to GRCh37
    if (length(i) > 0L) {
        back <- liftOver(mapped, reverse)

        j <- which(lengths(back) == 1L)

        if (length(j) > 0L) {
            returned <- unlist(back[j], use.names = FALSE)

            same <- (
                as.character(seqnames(returned)) == snps$chr19[i[j]] &
                start(returned) == snps$pos19[i[j]] &
                width(returned) == 1L &
                as.character(strand(returned)) == "+"
            )

            snps[i[j], roundtrip_pass := same]
        }
    }
}

# Classify coordinate conversion results
snps[
    lift_status == "unique" & !roundtrip_pass,
    lift_status := "roundtrip_failed"
]

snps[
    lift_status == "unique" & roundtrip_pass,
    lift_status := "PASS"
]

# Orient original GRCh37 alleles relative to GRCh38
snps[, `:=`(
    ref19_on_hg38 = NA_character_,
    alt19_on_hg38 = NA_character_
)]

snps[lift_status == "PASS", `:=`(
    ref19_on_hg38 = ref19,
    alt19_on_hg38 = alt19
)]

# Complement alleles for reverse-strand mappings
snps[lift_status == "PASS" & lift_strand == "-", `:=`(
    ref19_on_hg38 = chartr("ACGT", "TGCA", ref19),
    alt19_on_hg38 = chartr("ACGT", "TGCA", alt19)
)]

# Generate BED-compatible coordinates for validated mappings
snps[, `:=`(
    start38 = NA_integer_,
    end38 = NA_integer_
)]

snps[lift_status == "PASS", `:=`(
    start38 = pos38 - 1L,
    end38 = pos38
)]

# Validate final coordinate conversion results
passed <- snps[lift_status == "PASS"]

stopifnot(
    nrow(snps) == length(ids),
    !anyDuplicated(snps$rsnp),
    all(passed$roundtrip_pass),
    all(passed$n_mappings == 1L),
    all(passed$end38 - passed$start38 == 1L),
    all(passed$ref19_on_hg38 != passed$alt19_on_hg38)
)

# Save mappings, including failed coordinate conversions
write_tsv(
    snps,
    file.path(input_dir, "adastra_snp_liftover.tsv")
)

# Summarize coordinate conversion and strand orientation
summary <- snps[, .(
    n_snps = .N
), by = .(lift_status, lift_strand)]

summary[, pct := round(100 * n_snps / nrow(snps), 2)]

write_tsv(
    summary,
    file.path(qc_dir, "adastra_liftover_summary.tsv")
)

# Report coordinate conversion statistics
cat("\n=== LiftOver status ===\n")
print(snps[, .N, by = lift_status])

cat("\n=== Strand orientation ===\n")
print(passed[, .N, by = lift_strand])

cat("\nSuccessful mappings (%):",
    round(100 * nrow(passed) / nrow(snps), 2), "\n")

cat("Chromosome changes:",
    sum(passed$chr19 != passed$chr38), "\n")

if (nrow(passed) != nrow(snps)) {
    cat("\n=== Failed mappings ===\n")
    print(snps[lift_status != "PASS"])
}