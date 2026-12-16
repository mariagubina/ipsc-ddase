# Map transcription factor motif models to expressed Ensembl genes

source("scripts/common.R")

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(rtracklayer)
})

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load motif predictions, motif metadata and expression gene IDs
hits <- read_tsv(file.path(input_dir, "motif_hits_raw.tsv"))
metadata <- read_tsv(file.path(qc_dir, "motif_database.tsv"))
expression_ids <- fread("intermediate/logcpm.tsv", select = "gene_id")

require_columns(hits, c("SNP_id", "providerId", "geneSymbol"))
require_columns(metadata, c("providerId", "geneSymbol", "geneId", "proteinId"))

stopifnot(!anyDuplicated(expression_ids$gene_id))

# Load gene annotation without restricting chromosomes or gene biotypes
gtf <- rtracklayer::import(
    config$gtf,
    format = "gtf",
    feature.type = "gene"
)

annotation <- as.data.table(
    as.data.frame(S4Vectors::mcols(gtf))
)

require_columns(annotation, c("gene_id", "gene_name", "gene_biotype"))

annotation <- unique(annotation[, .(
    gene_id,
    gtf_symbol = gene_name,
    biotype = gene_biotype
)])

stopifnot(!anyDuplicated(annotation$gene_id))

# Annotate genes represented in the expression matrix
expression_annotation <- merge(
    expression_ids, annotation,
    by = "gene_id", all.x = TRUE
)

stopifnot(
    nrow(expression_annotation) == nrow(expression_ids),
    setequal(expression_annotation$gene_id, expression_ids$gene_id)
)

write_tsv(
    expression_annotation,
    "results/qc/expression_gene_annotation.tsv"
)

cat("Expression genes:", nrow(expression_annotation), "\n")
cat(
    "Expression genes annotated in GTF:",
    sum(!is.na(expression_annotation$biotype)), "\n"
)

# Select motif models represented in the predictions
motif_ids <- unique(hits$providerId)

models <- unique(metadata[
    providerId %in% motif_ids,
    .(providerId, geneSymbol, geneId, proteinId)
])

stopifnot(
    !anyDuplicated(models$providerId),
    setequal(models$providerId, motif_ids)
)

cat("Motif models to map:", nrow(models), "\n")
cat("Annotation database version:",
    as.character(packageVersion("org.Hs.eg.db")), "\n")

# Retrieve Ensembl identifiers for all available Entrez or UniProt IDs
build_lookup <- function(ids, keytype) {
    ids <- unique(na.omit(as.character(ids)))
    ids <- ids[nzchar(ids)]

    valid_ids <- intersect(
        ids, AnnotationDbi::keys(org.Hs.eg.db, keytype = keytype)
    )

    if (length(valid_ids) == 0L)
        return(list())

    mapping <- as.data.table(suppressMessages(
        AnnotationDbi::select(
            org.Hs.eg.db,
            keys = valid_ids,
            columns = "ENSEMBL",
            keytype = keytype
        )
    ))

    mapping <- mapping[!is.na(ENSEMBL)]

    lapply(
        split(mapping$ENSEMBL, mapping[[keytype]]),
        function(x) sort(unique(x))
    )
}

entrez_lookup <- build_lookup(models$geneId, "ENTREZID")
uniprot_lookup <- build_lookup(models$proteinId, "UNIPROT")

# Retrieve candidate Ensembl IDs for a single source identifier
get_candidates <- function(id, lookup) {
    id <- as.character(id)

    if (is.na(id) || !nzchar(id))
        return(character())

    candidates <- lookup[[id]]

    if (is.null(candidates))
        return(character())

    candidates
}

# Resolve motif model identifiers using both annotation methods
mapping <- rbindlist(lapply(seq_len(nrow(models)), function(i) {
    entrez <- get_candidates(models$geneId[i], entrez_lookup)
    uniprot <- get_candidates(models$proteinId[i], uniprot_lookup)

    shared <- intersect(entrez, uniprot)
    combined <- union(entrez, uniprot)

    tf_gene_id <- NA_character_

    if (length(shared) == 1L) {
        status <- "unique_consensus"
        tf_gene_id <- shared

    } else if (length(shared) > 1L) {
        status <- "ambiguous_consensus"

    } else if (length(entrez) > 0L && length(uniprot) > 0L) {
        status <- "conflicting_methods"

    } else if (length(combined) == 1L) {
        status <- "unique_single_method"
        tf_gene_id <- combined

    } else if (length(combined) > 1L) {
        status <- "ambiguous_single_method"

    } else {
        status <- "unmapped"
    }

    data.table(
        providerId = models$providerId[i],
        geneSymbol = models$geneSymbol[i],
        geneId = models$geneId[i],
        proteinId = models$proteinId[i],
        tf_gene_id = tf_gene_id,
        mapping_status = status,
        entrez_candidates = paste(entrez, collapse = ";"),
        uniprot_candidates = paste(uniprot, collapse = ";")
    )
}))

stopifnot(
    !anyDuplicated(mapping$providerId),
    setequal(mapping$providerId, motif_ids)
)

mapping[, original_mapping_status := mapping_status]

# Convert stored candidate identifiers to a character vector
parse_ids <- function(x) {
    if (is.na(x) || !nzchar(x))
        return(character())

    unique(strsplit(x, ";", fixed = TRUE)[[1]])
}

# Resolve ambiguous mappings using expression availability and gene symbols
ambiguous <- which(mapping$mapping_status %in% c(
    "ambiguous_consensus",
    "ambiguous_single_method"
))

for (i in ambiguous) {
    entrez <- parse_ids(mapping$entrez_candidates[i])
    uniprot <- parse_ids(mapping$uniprot_candidates[i])

    candidates <- if (
        mapping$mapping_status[i] == "ambiguous_consensus"
    ) {
        intersect(entrez, uniprot)
    } else {
        union(entrez, uniprot)
    }

    available <- expression_annotation[gene_id %in% candidates]

    # Require exactly one candidate represented in the expression matrix
    if (nrow(available) != 1L)
        next

    # Require agreement between HOCOMOCO and GTF gene symbols
    if (!isTRUE(available$gtf_symbol == mapping$geneSymbol[i]))
        next

    mapping[i, `:=`(
        tf_gene_id = available$gene_id,
        mapping_status = "rescued_expression_symbol"
    )]
}

# Attach gene annotation to mapped transcription factors
mapping[, gtf_symbol :=
    annotation$gtf_symbol[match(tf_gene_id, annotation$gene_id)]]

mapping[, biotype :=
    annotation$biotype[match(tf_gene_id, annotation$gene_id)]]

# Identify TFs represented in the expression matrix
mapping[, expression_available :=
    !is.na(tf_gene_id) &
    tf_gene_id %in% expression_ids$gene_id]

# Restrict candidate transcription factors to protein-coding genes
mapping[, protein_coding :=
    !is.na(biotype) & biotype == "protein_coding"]

mapping[, eligible_tf :=
    expression_available & protein_coding]

valid <- mapping[eligible_tf == TRUE]

if (nrow(valid) == 0L)
    stop("No eligible transcription factor mappings")

# Attach Ensembl TF identifiers to motif predictions
mapped <- merge(
    hits,
    valid[, .(providerId, tf_gene_id, mapping_status)],
    by = "providerId"
)

stopifnot(
    nrow(mapped) == nrow(hits[providerId %in% valid$providerId]),
    all(mapped$tf_gene_id %in% expression_ids$gene_id)
)

# Save complete and filtered mapping tables
write_tsv(mapping, file.path(input_dir, "tf_mapping_all.tsv"))
write_tsv(valid, file.path(input_dir, "tf_mapping.tsv"))
write_tsv(mapped, file.path(input_dir, "motif_hits_mapped.tsv"))

# Summarize identifier mapping and expression availability
status_summary <- mapping[, .(
    motif_models = .N
), by = .(
    mapping_status,
    expression_available,
    protein_coding,
    eligible_tf
)]

setorder(status_summary, mapping_status, -eligible_tf)

write_tsv(
    status_summary,
    file.path(qc_dir, "tf_mapping_status.tsv")
)

# Summarize retained transcription factors and motif predictions
summary <- data.table(
    metric = c(
        "Input motif models",
        "Successfully mapped motif models",
        "Motif models with expression available",
        "Eligible motif models",
        "Rescued motif models",
        "Input motif hits",
        "Retained motif hits",
        "Regulatory SNPs",
        "Unique TF genes",
        "Unique SNP-TF pairs"
    ),
    count = c(
        nrow(models),
        sum(!is.na(mapping$tf_gene_id)),
        sum(mapping$expression_available),
        nrow(valid),
        sum(valid$mapping_status == "rescued_expression_symbol"),
        nrow(hits),
        nrow(mapped),
        uniqueN(mapped$SNP_id),
        uniqueN(mapped$tf_gene_id),
        uniqueN(mapped, by = c("SNP_id", "tf_gene_id"))
    )
)

write_tsv(summary, file.path(qc_dir, "tf_mapping_summary.tsv"))

# Report identifier mapping statistics
cat("\n=== Mapping status ===\n")
print(status_summary)

cat("\n=== Resolved ambiguous mappings ===\n")
print(mapping[
    mapping_status == "rescued_expression_symbol",
    .(providerId, geneSymbol, tf_gene_id, eligible_tf)
])

cat("\n=== Final TF mapping summary ===\n")
print(summary)

# === Final TF mapping summary ===
#                                     metric count
#                                     <char> <int>
#  1:                     Input motif models  1268
#  2:       Successfully mapped motif models  1216
#  3: Motif models with expression available   665
#  4:                  Eligible motif models   665
#  5:                   Rescued motif models    22
#  6:                       Input motif hits 27878
#  7:                    Retained motif hits 18640
#  8:                        Regulatory SNPs  4060
#  9:                        Unique TF genes   515
# 10:                    Unique SNP-TF pairs 17584