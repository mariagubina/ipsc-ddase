# Map ADASTRA protein files to candidate transcription factor genes

source("scripts/common.R")

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load validated TF mappings and expression annotation
tf_mapping <- read_tsv(file.path(input_dir, "tf_mapping.tsv"))
expr <- read_tsv("results/qc/expression_gene_annotation.tsv")
hits <- read_tsv(file.path(input_dir, "motif_hits_mapped.tsv"))

require_columns(tf_mapping, c(
    "providerId", "proteinId", "tf_gene_id"
))
require_columns(expr, c("gene_id", "gtf_symbol"))
require_columns(hits, c("SNP_id", "tf_gene_id"))

pairs <- unique(hits[, .(SNP_id, tf_gene_id)])
candidate_tfs <- unique(pairs$tf_gene_id)

stopifnot(
    !anyDuplicated(tf_mapping$providerId),
    !anyDuplicated(expr$gene_id),
    setequal(tf_mapping$tf_gene_id, candidate_tfs)
)

# Load UniProt entry names and accessions
uniprot <- read_tsv(config$uniprot)

require_columns(uniprot, c(
    "Entry", "Entry Name", "Gene Names (primary)"
))

uniprot <- uniprot[, .(
    accession = Entry,
    entry = get("Entry Name"),
    symbol = get("Gene Names (primary)")
)]

stopifnot(
    !anyDuplicated(uniprot$accession),
    !anyDuplicated(uniprot$entry)
)

# Identify TF-specific files in the ADASTRA archive
files <- unzip(config$adastra, list = TRUE)$Name
files <- files[grepl("^TF/.*\\.tsv$", files)]

stopifnot(
    length(files) > 0L,
    !anyDuplicated(files)
)

adastra <- data.table(
    file = files,
    entry = sub("\\.tsv$", "", basename(files))
)

# Match ADASTRA file names to UniProt entry names
adastra <- merge(
    adastra, uniprot,
    by = "entry", all.x = TRUE
)

stopifnot(nrow(adastra) == length(files))

# Recover previously validated HOCOMOCO accession mappings
hocomoco <- unique(tf_mapping[
    !is.na(proteinId) & nzchar(proteinId),
    .(proteinId, tf_gene_id)
])

hocomoco_ids <- split(
    hocomoco$tf_gene_id,
    hocomoco$proteinId
)

# Independently map UniProt accessions to Ensembl gene IDs
accessions <- intersect(
    na.omit(adastra$accession),
    AnnotationDbi::keys(org.Hs.eg.db, keytype = "UNIPROT")
)

db_ids <- list()

if (length(accessions) > 0L) {
    db <- as.data.table(suppressMessages(
        AnnotationDbi::select(
            org.Hs.eg.db,
            keys = accessions,
            columns = "ENSEMBL",
            keytype = "UNIPROT"
        )
    ))

    db <- unique(db[!is.na(ENSEMBL) & nzchar(ENSEMBL)])

    db_ids <- split(db$ENSEMBL, db$UNIPROT)
}

# Initialize protein-to-gene mappings
adastra[, `:=`(
    tf_gene_id = NA_character_,
    mapping_status = "unmapped",
    hocomoco_candidates = "",
    uniprot_candidates = ""
)]

# Resolve ADASTRA protein identifiers
for (i in seq_len(nrow(adastra))) {
    accession <- adastra$accession[i]

    if (is.na(accession) || !nzchar(accession))
        next

    h <- sort(unique(hocomoco_ids[[accession]]))
    d <- sort(unique(db_ids[[accession]]))

    adastra[i, `:=`(
        hocomoco_candidates = paste(h, collapse = ";"),
        uniprot_candidates = paste(d, collapse = ";")
    )]

    if (length(h) == 1L) {
        # Accept HOCOMOCO mappings unless contradicted by org.Hs.eg.db
        if (length(d) == 0L || h %in% d) {
            adastra[i, `:=`(
                tf_gene_id = h,
                mapping_status = "hocomoco_accession"
            )]
        } else {
            adastra[i, mapping_status := "conflicting_accession"]
        }

    } else if (length(d) == 1L && length(h) == 0L) {
        adastra[i, `:=`(
            tf_gene_id = d,
            mapping_status = "unique_uniprot"
        )]

    } else if (length(d) > 1L && length(h) == 0L) {
        # Resolve ambiguity using expression availability and gene symbols
        available <- expr[gene_id %in% d]

        if (
            nrow(available) == 1L &&
            isTRUE(available$gtf_symbol == adastra$symbol[i])
        ) {
            adastra[i, `:=`(
                tf_gene_id = available$gene_id,
                mapping_status = "rescued_expression_symbol"
            )]
        } else {
            adastra[i, mapping_status := "ambiguous_uniprot"]
        }

    } else {
        adastra[i, mapping_status := "unresolved_accession"]
    }
}

# Retain ADASTRA files corresponding to candidate TFs
adastra[, candidate_tf :=
    !is.na(tf_gene_id) &
    tf_gene_id %in% candidate_tfs]

valid <- adastra[candidate_tf == TRUE]

# Identify candidate TFs represented by multiple ADASTRA files
valid[, n_files := uniqueN(file), by = tf_gene_id]

# Save the complete mapping for inspection
write_tsv(
    adastra,
    file.path(qc_dir, "adastra_tf_mapping_all.tsv")
)

# Prevent silent selection of one file for genes with multiple files
if (any(valid$n_files > 1L)) {
    print(valid[n_files > 1L])
    stop("Multiple ADASTRA files per TF require explicit resolution")
}

stopifnot(
    !anyDuplicated(valid$tf_gene_id),
    !anyDuplicated(valid$file),
    all(valid$tf_gene_id %in% candidate_tfs)
)

# Save candidate TF mappings
write_tsv(
    valid,
    file.path(input_dir, "adastra_tf_mapping.tsv")
)

# Identify candidate TFs without an available ADASTRA file
uncovered <- expr[
    gene_id %in% setdiff(candidate_tfs, valid$tf_gene_id),
    .(gene_id, gtf_symbol)
]

write_tsv(
    uncovered,
    file.path(qc_dir, "adastra_uncovered_tfs.tsv")
)

# Summarize identifier mapping
mapping_summary <- adastra[, .(
    n_files = .N,
    candidate_files = sum(candidate_tf)
), by = mapping_status]

setorder(mapping_summary, -n_files)

write_tsv(
    mapping_summary,
    file.path(qc_dir, "adastra_tf_mapping_status.tsv")
)

# Summarize candidate interaction coverage
covered_pairs <- pairs[tf_gene_id %in% valid$tf_gene_id]

summary <- data.table(
    metric = c(
        "ADASTRA TF files",
        "Files with UniProt accessions",
        "Files mapped to Ensembl genes",
        "Candidate TF genes",
        "Candidate TF genes with ADASTRA files",
        "Candidate TF genes without ADASTRA files",
        "Candidate SNP-TF pairs",
        "SNP-TF pairs with available TF files"
    ),
    count = c(
        nrow(adastra),
        sum(!is.na(adastra$accession)),
        sum(!is.na(adastra$tf_gene_id)),
        length(candidate_tfs),
        uniqueN(valid$tf_gene_id),
        nrow(uncovered),
        nrow(pairs),
        nrow(covered_pairs)
    )
)

write_tsv(
    summary,
    file.path(qc_dir, "adastra_tf_coverage.tsv")
)

# Report mapping and coverage statistics
cat("\n=== ADASTRA identifier mapping ===\n")
print(mapping_summary)

cat("\n=== ADASTRA TF coverage ===\n")
print(summary)

cat("\nCandidate TF coverage (%):",
    round(100 * uniqueN(valid$tf_gene_id) / length(candidate_tfs), 2),
    "\n")

cat("Candidate SNP-TF pair coverage (%):",
    round(100 * nrow(covered_pairs) / nrow(pairs), 2),
    "\n")

# === ADASTRA TF coverage ===
#                                      metric count
#                                      <char> <int>
# 1:                         ADASTRA TF files  1140
# 2:            Files with UniProt accessions  1135
# 3:            Files mapped to Ensembl genes  1097
# 4:                       Candidate TF genes   515
# 5:    Candidate TF genes with ADASTRA files   377
# 6: Candidate TF genes without ADASTRA files   138
# 7:                   Candidate SNP-TF pairs 17584
# 8:     SNP-TF pairs with available TF files 14359

# Candidate TF coverage (%): 73.2
# Candidate SNP-TF pair coverage (%): 81.66