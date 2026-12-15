suppressPackageStartupMessages({
    library(data.table)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

base <- "intermediate/v3/xie"
archive <- "reference/adastra/ADASTRA.v.6.1.Mabel.zip"

# Load existing TF mappings
mapping <- fread(file.path(base, "tf_mapping.tsv"))
meta <- fread("results/qc/xie/motif_database.tsv")
expr <- fread("results/qc/expression_gene_annotation.tsv")
hits <- fread(file.path(base, "motif_hits_mapped.tsv"))

pairs <- unique(hits[, .(SNP_id, tf_gene_id)])

# Load UniProt entry names and accessions
u <- fread("reference/adastra/uniprot_human.tsv")

stopifnot(identical(names(u), c(
    "Entry", "Entry Name", "Gene Names (primary)"
)))

setnames(u, c("accession", "entry", "symbol"))

stopifnot(
    !anyDuplicated(u$accession),
    !anyDuplicated(u$entry)
)

# Identify ADASTRA TF files
files <- unzip(archive, list = TRUE)$Name
files <- files[grepl("^TF/.*\\.tsv$", files)]

a <- data.table(
    file = files,
    entry = sub("\\.tsv$", "", basename(files))
)

# Match UniProt entry names
a <- merge(a, u, by = "entry", all.x = TRUE)

# Recover accession-based HOCOMOCO mappings
m <- merge(
    mapping[, .(providerId, tf_gene_id)],
    meta[, .(providerId, proteinId)],
    by = "providerId"
)

m <- unique(m[!is.na(proteinId) & nzchar(proteinId)])

hocomoco_ids <- split(m$tf_gene_id, m$proteinId)

# Independently map UniProt accessions to Ensembl
accessions <- intersect(
    na.omit(a$accession),
    AnnotationDbi::keys(org.Hs.eg.db, keytype = "UNIPROT")
)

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

# Resolve protein-to-gene mappings
a[, `:=`(
    tf_gene_id = NA_character_,
    mapping_status = "unmapped"
)]

for (i in seq_len(nrow(a))) {
    ac <- a$accession[i]

    if (is.na(ac)) next

    h <- unique(hocomoco_ids[[ac]])
    d <- unique(db_ids[[ac]])

    if (length(h) == 1L) {
        if (length(d) == 0L || h %in% d) {
            a[i, `:=`(
                tf_gene_id = h,
                mapping_status = "hocomoco_accession"
            )]
        } else {
            a[i, mapping_status := "conflicting_accession"]
        }
    } else if (length(d) == 1L && length(h) == 0L) {
        a[i, `:=`(
            tf_gene_id = d,
            mapping_status = "unique_uniprot"
        )]
    } else if (length(d) > 1L && length(h) == 0L) {
        available <- expr[gene_id %in% d]

        if (nrow(available) == 1L &&
            isTRUE(available$original_symbol == a$symbol[i])) {
            a[i, `:=`(
                tf_gene_id = available$gene_id,
                mapping_status = "rescued_expression_symbol"
            )]
        } else {
            a[i, mapping_status := "ambiguous_uniprot"]
        }
    } else {
        a[i, mapping_status := "unresolved_accession"]
    }
}

# Retain TFs relevant to our analysis
a[, candidate_tf := tf_gene_id %in% pairs$tf_gene_id]

valid <- a[candidate_tf == TRUE]

# Identify genes represented by multiple protein files
valid[, n_files := uniqueN(file), by = tf_gene_id]

# Save complete mapping and candidate TF files
fwrite(a, "results/qc/xie/adastra_tf_mapping_all.tsv", sep = "\t")

fwrite(valid, file.path(base, "adastra_tf_mapping.tsv"), sep = "\t")

# QC summary
cat("=== Mapping status ===\n")
print(a[, .N, by = mapping_status])

cat("\n=== ADASTRA coverage ===\n")
cat("Candidate TF genes:", uniqueN(pairs$tf_gene_id), "\n")
cat("Mapped TF genes:", uniqueN(valid$tf_gene_id), "\n")
cat("Mapped TF files:", nrow(valid), "\n")
cat("Covered SNP-TF pairs:",
    nrow(pairs[tf_gene_id %in% valid$tf_gene_id]), "\n")

cat("\n=== TFs represented by multiple files ===\n")
print(valid[n_files > 1L])

cat("\n=== Candidate TFs without mapped files ===\n")
print(expr[
    gene_id %in% setdiff(pairs$tf_gene_id, valid$tf_gene_id),
    .(gene_id, original_symbol)
])

cat("\nTF mapping completed successfully.\n")
