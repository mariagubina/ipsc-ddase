suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(rtracklayer)
})

base <- "intermediate/v3/xie"

# Load candidate SNPs
hits <- fread(file.path(base, "motif_hits_mapped.tsv"))
reg <- fread(file.path(base, "regulatory_snps.tsv"))

ids <- unique(gsub(":", "_", sub("^chr", "", hits$SNP_id)))

s <- unique(reg[variant_id %in% ids, .(
    rsnp = variant_id,
    rsid,
    chr19 = paste0("chr", sub("^chr", "", chrom)),
    pos19 = as.integer(pos),
    ref19 = ref,
    alt19 = alt
)])

stopifnot(
    nrow(s) == 4015L,
    !anyDuplicated(s$rsnp),
    setequal(s$rsnp, ids),
    all(s$ref19 %in% c("A", "C", "G", "T")),
    all(s$alt19 %in% c("A", "C", "G", "T")),
    all(s$ref19 != s$alt19)
)

# Construct single-nucleotide intervals
gr <- GRanges(
    seqnames = s$chr19,
    ranges = IRanges(start = s$pos19, width = 1),
    strand = "+"
)

# Load forward and reverse chains
forward <- import.chain("reference/hg19ToHg38.over.chain")
reverse <- import.chain("reference/hg38ToHg19.over.chain")

# Convert coordinates to hg38
lifted <- liftOver(gr, forward)

s[, n_mappings := lengths(lifted)]
s[, lift_status := fcase(
    n_mappings == 0L, "unmapped",
    n_mappings > 1L, "multiple_mappings",
    default = "unique"
)]

s[, `:=`(
    chr38 = NA_character_,
    pos38 = NA_integer_,
    lift_strand = NA_character_,
    roundtrip_pass = FALSE
)]

i <- which(s$n_mappings == 1L)
g <- unlist(lifted[i], use.names = FALSE)

stopifnot(length(g) == length(i))

s[i, `:=`(
    chr38 = as.character(seqnames(g)),
    pos38 = start(g),
    lift_strand = as.character(strand(g))
)]

# Require single-base autosomal mappings
valid <- width(g) == 1L &
    as.character(seqnames(g)) %in% paste0("chr", 1:22)

s[i[!valid], lift_status := "invalid_interval"]

# Convert hg38 coordinates back to hg19
i <- i[valid]
g <- g[valid]

back <- liftOver(g, reverse)

j <- which(lengths(back) == 1L)
b <- unlist(back[j], use.names = FALSE)

same <- as.character(seqnames(b)) == s$chr19[i[j]] &
    start(b) == s$pos19[i[j]] &
    width(b) == 1L &
    as.character(strand(b)) == "+"

s[i[j], roundtrip_pass := same]

s[lift_status == "unique" & !roundtrip_pass,
  lift_status := "roundtrip_failed"]

s[lift_status == "unique" & roundtrip_pass,
  lift_status := "PASS"]

# Orient original alleles relative to hg38
s[, `:=`(
    ref19_on_hg38 = ref19,
    alt19_on_hg38 = alt19
)]

s[lift_strand == "-", `:=`(
    ref19_on_hg38 = chartr("ACGT", "TGCA", ref19),
    alt19_on_hg38 = chartr("ACGT", "TGCA", alt19)
)]

# BED-compatible hg38 coordinates
s[, `:=`(
    start38 = pos38 - 1L,
    end38 = pos38
)]

# Save coordinate conversion results
fwrite(
    s,
    file.path(base, "adastra_snp_liftover.tsv"),
    sep = "\t"
)

# QC summary
cat("=== LiftOver status ===\n")
print(s[, .N, by = lift_status])

cat("\n=== Strand orientation ===\n")
print(s[lift_status == "PASS", .N, by = lift_strand])

cat("\n=== Chromosome changes ===\n")
print(s[lift_status == "PASS" & chr19 != chr38])

cat("\n=== Example mappings ===\n")
print(head(s[lift_status == "PASS", .(
    rsnp, rsid, chr19, pos19,
    chr38, pos38, lift_strand,
    ref19_on_hg38, alt19_on_hg38
)], 10))

cat("\n=== Failed mappings ===\n")
print(s[lift_status != "PASS"])

cat("\nLiftOver completed successfully.\n")
