# Map TFLink network nodes to Ensembl genes and construct candidate TF-target pairs

source("scripts/common.R")

suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Hs.eg.db)
})

input_dir <- "intermediate/regulatory"
qc_dir <- "results/qc/regulatory"

# Load TFLink nodes directly from the ZIP archive
connection <- unz(config$tflink, "nodes.csv")

nodes <- as.data.table(read.csv(
    connection,
    check.names = FALSE,
    colClasses = "character",
    strip.white = TRUE
))


setnames(nodes, trimws(sub("^#", "", names(nodes))))

require_columns(nodes, c(
    "index", "gene_id", "uniprot", "name"
))

setnames(
    nodes,
    c("index", "gene_id"),
    c("node_id", "entrez_id")
)

stopifnot(
    !anyDuplicated(nodes$node_id),
    !anyNA(nodes$node_id),
    all(nzchar(nodes$node_id))
)

# Map Entrez and UniProt identifiers to Ensembl gene IDs
map_to_ensembl <- function(ids, keytype) {
    ids <- unique(na.omit(ids))
    ids <- ids[nzchar(ids)]

    valid <- intersect(
        ids,
        AnnotationDbi::keys(org.Hs.eg.db, keytype = keytype)
    )

    if (length(valid) == 0L)
        return(list())

    mapping <- as.data.table(suppressMessages(
        AnnotationDbi::select(
            org.Hs.eg.db,
            keys = valid,
            columns = "ENSEMBL",
            keytype = keytype
        )
    ))

    mapping <- unique(
        mapping[!is.na(ENSEMBL) & nzchar(ENSEMBL)]
    )

    split(mapping$ENSEMBL, mapping[[keytype]])
}

entrez_map <- map_to_ensembl(nodes$entrez_id, "ENTREZID")
uniprot_map <- map_to_ensembl(nodes$uniprot, "UNIPROT")

# Retrieve candidate Ensembl identifiers
get_candidates <- function(id, mapping) {
    if (is.na(id) || !nzchar(id))
        return(character())

    sort(unique(mapping[[id]]))
}

# Initialize node mapping
nodes[, `:=`(
    ensembl_id = NA_character_,
    mapping_status = "unmapped",
    entrez_candidates = "",
    uniprot_candidates = ""
)]

# Resolve node identifiers using both annotation methods
for (i in seq_len(nrow(nodes))) {
    entrez <- get_candidates(nodes$entrez_id[i], entrez_map)
    uniprot <- get_candidates(nodes$uniprot[i], uniprot_map)

    nodes[i, `:=`(
        entrez_candidates = paste(entrez, collapse = ";"),
        uniprot_candidates = paste(uniprot, collapse = ";")
    )]

    if (length(entrez) > 0L && length(uniprot) > 0L) {
        shared <- intersect(entrez, uniprot)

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

    } else if (length(entrez) == 1L) {
        nodes[i, `:=`(
            ensembl_id = entrez,
            mapping_status = "unique_entrez"
        )]

    } else if (length(uniprot) == 1L) {
        nodes[i, `:=`(
            ensembl_id = uniprot,
            mapping_status = "unique_uniprot"
        )]

    } else if (length(entrez) > 1L || length(uniprot) > 1L) {
        nodes[i, mapping_status := "ambiguous_single_method"]
    }
}

# Check gene symbol agreement without restricting node mappings
expr <- read_tsv("results/qc/expression_gene_annotation.tsv")

require_columns(expr, c("gene_id", "gtf_symbol"))
stopifnot(!anyDuplicated(expr$gene_id))

nodes[, expression_symbol :=
    expr$gtf_symbol[match(ensembl_id, expr$gene_id)]]

nodes[, symbol_match := name == expression_symbol]

# Load informative SNP-gene pairs
ase <- read_tsv(file.path(input_dir, "informative_pairs.tsv"))

require_columns(ase, c("rsnp", "gene_id"))

snp_gene <- unique(ase[, .(rsnp, gene_id)])

# Load predicted SNP-TF pairs
hits <- read_tsv(file.path(
    input_dir, "snp_tf_experimental_annotation.tsv"
))

require_columns(hits, c("rsnp", "tf_gene_id"))

snp_tf <- unique(hits[, .(rsnp, tf_gene_id)])

stopifnot(
    !anyDuplicated(snp_gene),
    !anyDuplicated(snp_tf),
    all(snp_tf$rsnp %in% snp_gene$rsnp),
    all(snp_tf$tf_gene_id %in% expr$gene_id)
)

# Construct candidate SNP-TF-gene triplets
triplets <- merge(
    snp_gene,
    snp_tf,
    by = "rsnp",
    allow.cartesian = TRUE
)

stopifnot(
    nrow(triplets) > 0L,
    !anyDuplicated(triplets[, .(rsnp, tf_gene_id, gene_id)])
)

# Extract unique directed TF-target gene pairs
queries <- triplets[, .(
    n_regulatory_snps = uniqueN(rsnp)
), by = .(
    tf_gene_id,
    target_gene_id = gene_id
)]

stopifnot(
    !anyDuplicated(queries[, .(tf_gene_id, target_gene_id)]),
    sum(queries$n_regulatory_snps) == nrow(triplets)
)

# Determine whether both genes are represented in the TFLink network
mapped_genes <- unique(nodes[!is.na(ensembl_id), ensembl_id])

queries[, `:=`(
    tf_node_available = tf_gene_id %in% mapped_genes,
    target_node_available = target_gene_id %in% mapped_genes
)]

setorder(queries, tf_gene_id, target_gene_id)

# Save node mappings and candidate regulatory interactions
write_tsv(
    nodes,
    file.path(input_dir, "tflink_node_mapping.tsv")
)

write_tsv(
    queries,
    file.path(input_dir, "tflink_queries.tsv")
)

# Summarize identifier mapping
mapping_summary <- nodes[, .(
    n_nodes = .N
), by = mapping_status]

setorder(mapping_summary, -n_nodes)

write_tsv(
    mapping_summary,
    file.path(qc_dir, "tflink_node_mapping_summary.tsv")
)

# Summarize candidate interaction coverage
coverage <- queries[, .(
    n_pairs = .N,
    n_tfs = uniqueN(tf_gene_id),
    n_target_genes = uniqueN(target_gene_id)
), by = .(
    tf_node_available,
    target_node_available
)]

coverage[, pct := round(100 * n_pairs / nrow(queries), 2)]

write_tsv(
    coverage,
    file.path(qc_dir, "tflink_node_coverage.tsv")
)

# Summarize gene symbol agreement
symbol_summary <- nodes[!is.na(symbol_match), .(
    n_nodes = .N
), by = symbol_match]

write_tsv(
    symbol_summary,
    file.path(qc_dir, "tflink_symbol_agreement.tsv")
)

# Summarize candidate interactions
summary <- data.table(
    metric = c(
        "TFLink nodes",
        "Mapped TFLink nodes",
        "Unique mapped Ensembl genes",
        "Candidate SNP-TF-gene triplets",
        "Unique TF-target pairs",
        "Candidate TF genes",
        "Candidate target genes",
        "Candidate TFs represented in TFLink",
        "Candidate target genes represented in TFLink",
        "TF-target pairs with both nodes available"
    ),
    count = c(
        nrow(nodes),
        sum(!is.na(nodes$ensembl_id)),
        length(mapped_genes),
        nrow(triplets),
        nrow(queries),
        uniqueN(queries$tf_gene_id),
        uniqueN(queries$target_gene_id),
        uniqueN(queries[tf_node_available == TRUE]$tf_gene_id),
        uniqueN(queries[target_node_available == TRUE]$target_gene_id),
        sum(queries$tf_node_available & queries$target_node_available)
    )
)

write_tsv(
    summary,
    file.path(qc_dir, "tflink_mapping_summary.tsv")
)

# Report mapping and coverage statistics
cat("\n=== TFLink node mapping ===\n")
print(mapping_summary)

cat("\n=== Candidate interaction summary ===\n")
print(summary)

cat("\n=== TFLink node coverage ===\n")
print(coverage)

cat("\n=== Symbol agreement ===\n")
print(symbol_summary)

# === Candidate interaction summary ===
#                                           metric count
#                                           <char> <int>
#  1:                                 TFLink nodes 20147
#  2:                          Mapped TFLink nodes 17516
#  3:                  Unique mapped Ensembl genes 17495
#  4:               Candidate SNP-TF-gene triplets 18339
#  5:                       Unique TF-target pairs 17671
#  6:                           Candidate TF genes   515
#  7:                       Candidate target genes  2140
#  8:          Candidate TFs represented in TFLink   496
#  9: Candidate target genes represented in TFLink  1981
# 10:    TF-target pairs with both nodes available 15692

# === TFLink node coverage ===
#    tf_node_available target_node_available n_pairs n_tfs n_target_genes   pct
#               <lgcl>                <lgcl>   <int> <int>          <int> <num>
# 1:              TRUE                  TRUE   15692   495           1972 88.80
# 2:              TRUE                 FALSE    1416   382            157  8.01
# 3:             FALSE                  TRUE     517    19            451  2.93
# 4:             FALSE                 FALSE      46    13             38  0.26