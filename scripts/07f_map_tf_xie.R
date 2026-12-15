suppressPackageStartupMessages({
    library(data.table)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

base <- "intermediate/v3/xie"

# Load motif predictions and expression annotation
old <- fread("results/qc/tf_mapping_final_qc.tsv")
hits <- fread(file.path(base, "motif_hits_raw.tsv"))
meta <- fread("results/qc/xie/motif_database.tsv")
expr <- fread("results/qc/expression_gene_annotation.tsv")
logcpm <- fread("intermediate/logcpm.tsv")

stopifnot(!anyDuplicated(expr$gene_id))
stopifnot(setequal(expr$gene_id, logcpm$gene_id))

ids <- unique(hits$providerId)
new_ids <- setdiff(ids, old$providerId)

m <- unique(meta[providerId %in% new_ids,
                 .(providerId, geneSymbol, geneId, proteinId)])

stopifnot(!anyDuplicated(m$providerId))
stopifnot(setequal(m$providerId, new_ids))

cat("New motif models:", nrow(m), "\n")
cat("Annotation database:",
    as.character(packageVersion("org.Hs.eg.db")), "\n")

# Retrieve Ensembl IDs from Entrez and UniProt
get_candidates <- function(id, keytype) {
    id <- as.character(id)
    if (is.na(id) || !nzchar(id)) return(character())
    if (!id %in% keys(org.Hs.eg.db, keytype = keytype)) {
        return(character())
    }

    z <- suppressMessages(AnnotationDbi::select(
        org.Hs.eg.db, keys = id,
        columns = "ENSEMBL", keytype = keytype
    ))

    sort(unique(na.omit(z$ENSEMBL)))
}

# Resolve new motif models
new_mapping <- rbindlist(lapply(seq_len(nrow(m)), function(i) {
    e <- get_candidates(m$geneId[i], "ENTREZID")
    u <- get_candidates(m$proteinId[i], "UNIPROT")

    shared <- intersect(e, u)
    combined <- union(e, u)
    tf_gene_id <- NA_character_

    if (length(shared) == 1) {
        status <- "unique_consensus"
        tf_gene_id <- shared
    } else if (length(shared) > 1) {
        status <- "ambiguous_consensus"
    } else if (length(e) > 0 && length(u) > 0) {
        status <- "conflicting_methods"
    } else if (length(combined) == 1) {
        status <- "unique_single_method"
        tf_gene_id <- combined
    } else if (length(combined) > 1) {
        status <- "ambiguous_single_method"
    } else {
        status <- "unmapped"
    }

    data.table(
        providerId = m$providerId[i],
        geneSymbol = m$geneSymbol[i],
        tf_gene_id = tf_gene_id,
        mapping_status = status,
        entrez_candidates = paste(e, collapse = ";"),
        uniprot_candidates = paste(u, collapse = ";")
    )
}))

# Combine V1 and V3 mappings
mapping <- rbindlist(
    list(old[providerId %in% ids], new_mapping),
    use.names = TRUE, fill = TRUE
)

stopifnot(!anyDuplicated(mapping$providerId))
stopifnot(setequal(mapping$providerId, ids))

mapping[, original_mapping_status := mapping_status]

# Resolve ambiguous mappings using expression annotation
parse_ids <- function(x) {
    if (is.na(x) || !nzchar(x)) return(character())
    unique(strsplit(x, ";", fixed = TRUE)[[1]])
}

ambiguous <- which(mapping$mapping_status %in% c(
    "ambiguous_consensus", "ambiguous_single_method"
))

for (i in ambiguous) {
    e <- parse_ids(mapping$entrez_candidates[i])
    u <- parse_ids(mapping$uniprot_candidates[i])

    candidates <- if (mapping$mapping_status[i] == "ambiguous_consensus") {
        intersect(e, u)
    } else {
        union(e, u)
    }

    available <- expr[gene_id %in% candidates]

    if (nrow(available) != 1L) next
    if (!isTRUE(available$original_symbol == mapping$geneSymbol[i])) next

    mapping[i, `:=`(
        tf_gene_id = available$gene_id,
        mapping_status = "rescued_expression_symbol"
    )]
}

# Retain TFs represented in the expression matrix
mapping[, expression_available :=
    !is.na(tf_gene_id) &
    nzchar(tf_gene_id) &
    tf_gene_id %in% logcpm$gene_id]

valid <- mapping[expression_available == TRUE]

# Attach stable Ensembl IDs to motif predictions
mapped <- merge(
    hits,
    valid[, .(providerId, tf_gene_id, mapping_status)],
    by = "providerId"
)

stopifnot(
    nrow(mapped) == nrow(hits[providerId %in% valid$providerId]),
    all(mapped$tf_gene_id %in% logcpm$gene_id)
)

# Save complete and filtered mapping tables
fwrite(mapping, file.path(base, "tf_mapping_all.tsv"), sep = "\t")
fwrite(valid, file.path(base, "tf_mapping.tsv"), sep = "\t")
fwrite(mapped, file.path(base, "motif_hits_mapped.tsv"), sep = "\t")

# QC summary
cat("\n=== Mapping status ===\n")
print(mapping[, .N, by = .(mapping_status, expression_available)])

cat("\n=== Rescued mappings ===\n")
print(mapping[mapping_status == "rescued_expression_symbol",
              .(providerId, geneSymbol, tf_gene_id)])

cat("\n=== Final mapping summary ===\n")
cat("Raw motif hits:", nrow(hits), "\n")
cat("Retained motif hits:", nrow(mapped), "\n")
cat("Retained motif models:", uniqueN(mapped$providerId), "\n")
cat("Regulatory SNPs:", uniqueN(mapped$SNP_id), "\n")
cat("Unique TF genes:", uniqueN(mapped$tf_gene_id), "\n")
cat("Unique SNP-TF pairs:",
    uniqueN(mapped, by = c("SNP_id", "tf_gene_id")), "\n")

cat("Rescued motif hits:",
    nrow(mapped[mapping_status == "rescued_expression_symbol"]), "\n")

cat("\nTF mapping completed successfully.\n")