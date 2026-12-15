suppressPackageStartupMessages({
    library(data.table)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

base <- "intermediate/v3/xie"
archive <- "reference/tflink/TFLink_human_netzschleuder.csv.zip"

# Read TFLink nodes directly from ZIP
con <- unz(archive, "nodes.csv")

nodes <- as.data.table(read.csv(
    con,
    check.names = FALSE,
    colClasses = "character",
    strip.white = TRUE
))


setnames(nodes, trimws(sub("^#", "", names(nodes))))
setnames(nodes, c("index", "gene_id"), c("node_id", "entrez_id"))

stopifnot(!anyDuplicated(nodes$node_id))

# Map identifiers to Ensembl
map_to_ensembl <- function(ids, keytype) {
    valid <- intersect(
        ids,
        AnnotationDbi::keys(org.Hs.eg.db, keytype = keytype)
    )

    d <- as.data.table(suppressMessages(
        AnnotationDbi::select(
            org.Hs.eg.db,
            keys = valid,
            columns = "ENSEMBL",
            keytype = keytype
        )
    ))

    d <- unique(d[!is.na(ENSEMBL)])
    split(d$ENSEMBL, d[[keytype]])
}

entrez_map <- map_to_ensembl(nodes$entrez_id, "ENTREZID")
uniprot_map <- map_to_ensembl(nodes$uniprot, "UNIPROT")

# Resolve mappings using both identifiers
nodes[, `:=`(
    ensembl_id = NA_character_,
    mapping_status = "unmapped"
)]

for (i in seq_len(nrow(nodes))) {
    e <- unique(entrez_map[[nodes$entrez_id[i]]])
    u <- unique(uniprot_map[[nodes$uniprot[i]]])

    if (length(e) > 0L && length(u) > 0L) {
        shared <- intersect(e, u)

        if (length(shared) == 1L) {
            nodes[i, `:=`(
                ensembl_id = shared,
                mapping_status = "unique_consensus"
            )]
        } else if (length(shared) > 1L) {
            nodes[i, mapping_status := "ambiguous_consensus"]
        } else {
            nodes[i, mapping_status := "conflicting_identifiers"]
        }

    } else if (length(e) == 1L) {
        nodes[i, `:=`(
            ensembl_id = e,
            mapping_status = "unique_entrez"
        )]

    } else if (length(u) == 1L) {
        nodes[i, `:=`(
            ensembl_id = u,
            mapping_status = "unique_uniprot"
        )]

    } else if (length(e) > 1L || length(u) > 1L) {
        nodes[i, mapping_status := "ambiguous_single_method"]
    }
}

# Check symbols against expression annotation
expr <- fread("results/qc/expression_gene_annotation.tsv")

nodes[, expression_symbol :=
    expr$original_symbol[match(ensembl_id, expr$gene_id)]]

nodes[, symbol_match := name == expression_symbol]

# Load informative SNP-gene pairs
ase <- unique(fread(
    file.path(base, "oriented_ase_all_snps.tsv"),
    select = c("rsnp", "gene_id")
))

# Load predicted SNP-TF pairs
hits <- fread(file.path(base, "motif_hits_mapped.tsv"))

hits[, rsnp := gsub(":", "_", sub("^chr", "", SNP_id))]
snp_tf <- unique(hits[, .(rsnp, tf_gene_id)])

# Construct candidate triplets
triplets <- merge(
    ase, snp_tf,
    by = "rsnp",
    allow.cartesian = TRUE
)

# Extract unique TF-target gene pairs
queries <- triplets[, .(
    n_regulatory_snps = uniqueN(rsnp)
), by = .(
    tf_gene_id,
    target_gene_id = gene_id
)]

mapped <- unique(nodes[!is.na(ensembl_id), ensembl_id])

queries[, `:=`(
    tf_node_available = tf_gene_id %in% mapped,
    target_node_available = target_gene_id %in% mapped
)]

# Save mappings and queries
fwrite(
    nodes,
    file.path(base, "tflink_node_mapping.tsv"),
    sep = "\t"
)

fwrite(
    queries,
    file.path(base, "tflink_queries.tsv"),
    sep = "\t"
)

# QC summary
cat("=== TFLink node mapping ===\n")
print(nodes[, .N, by = mapping_status])

cat("\n=== Candidate interactions ===\n")
cat("SNP-TF-gene triplets:", nrow(triplets), "\n")
cat("Unique TF-gene pairs:", nrow(queries), "\n")
cat("Unique TFs:", uniqueN(queries$tf_gene_id), "\n")
cat("Unique target genes:", uniqueN(queries$target_gene_id), "\n")

cat("\n=== TFLink node coverage ===\n")
print(queries[, .N, by = .(
    tf_node_available,
    target_node_available
)])

cat("\n=== Symbol agreement ===\n")
print(nodes[!is.na(symbol_match), .N, by = symbol_match])
