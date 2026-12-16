"""Annotate candidate TF-target gene pairs with regulatory interactions from TFLink"""

from common import *
import io
from zipfile import ZipFile
from collections import defaultdict, Counter

input_dir = Path('intermediate/regulatory')
qc_dir = Path('results/qc/regulatory')
archive = Path(config['tflink'])

# Load TFLink node mappings and candidate regulatory interactions
nodes = read_tsv(
    input_dir / 'tflink_node_mapping.tsv',
    dtype=str, keep_default_na=False
)

queries = read_tsv(
    input_dir / 'tflink_queries.tsv',
    dtype=str, keep_default_na=False
)

require_columns(nodes, [
    'node_id', 'ensembl_id'
], 'TFLink nodes')

require_columns(queries, [
    'tf_gene_id', 'target_gene_id', 'n_regulatory_snps',
    'tf_node_available', 'target_node_available'
], 'TFLink queries')

require_unique(nodes, ['node_id'], 'TFLink nodes')
require_unique(
    queries, ['tf_gene_id', 'target_gene_id'],
    'TFLink queries'
)

# Retain successfully mapped network nodes
node_map = {
    row.node_id: row.ensembl_id
    for row in nodes.itertuples(index=False)
    if row.ensembl_id not in ('', 'NA')
}

mapped_genes = set(node_map.values())

# Validate candidate node availability
for column, gene_column in [
    ('tf_node_available', 'tf_gene_id'),
    ('target_node_available', 'target_gene_id')
]:
    assert queries[column].isin(['TRUE', 'FALSE']).all()

    expected = queries[gene_column].isin(mapped_genes)
    observed = queries[column].eq('TRUE')

    assert expected.equals(observed)

# Construct unique directed TF-target pairs
pairs = set(zip(queries.tf_gene_id, queries.target_gene_id))

assert pairs
assert len(pairs) == len(queries)

# Group candidate target genes by transcription factor
targets = defaultdict(set)

for tf, gene in pairs:
    targets[tf].add(gene)

# Initialize experimental evidence for candidate interactions
evidence = defaultdict(lambda: {
    'n_edges': 0,
    'small_scale': False,
    'methods': set(),
    'pubmed': set(),
    'databases': set()
})

observed_sources = set()
n_edges = 0

def split_field(value):
    """Split semicolon-separated evidence annotations"""
    return {
        item.strip()
        for item in value.split(';')
        if item.strip()
    }

required_fields = {
    'source', 'target', 'small_scale',
    'detection_method', 'pubmed_ids', 'source_databases'
}

# Stream regulatory interactions directly from the ZIP archive
with ZipFile(archive) as z:
    with z.open('edges.csv') as raw:
        with io.TextIOWrapper(raw, encoding='utf-8') as stream:
            reader = csv.DictReader(stream)

            reader.fieldnames = [
                field.lstrip('#').strip()
                for field in reader.fieldnames
            ]

            if not required_fields.issubset(reader.fieldnames):
                stop('Missing required TFLink edge columns')

            for row in reader:
                n_edges += 1

                if n_edges % 1000000 == 0:
                    print(
                        f'Processed {n_edges:,} edges; '
                        f'matched pairs: {len(evidence):,}',
                        flush=True
                    )

                # Identify candidate transcription factors
                tf = node_map.get(row['source'].strip())

                if tf not in targets:
                    continue

                observed_sources.add(tf)

                # Match directed TF-target interactions
                gene = node_map.get(row['target'].strip())

                if gene not in targets[tf]:
                    continue

                pair = (tf, gene)
                interaction = evidence[pair]

                interaction['n_edges'] += 1

                flag = row['small_scale'].strip()
                assert flag in ('0', '1')

                interaction['small_scale'] |= flag == '1'

                interaction['methods'].update(
                    split_field(row['detection_method'])
                )
                interaction['pubmed'].update(
                    split_field(row['pubmed_ids'])
                )
                interaction['databases'].update(
                    split_field(row['source_databases'])
                )

# Annotate all candidate TF-target pairs
results = []

for row in queries.to_dict('records'):
    tf = row['tf_gene_id']
    gene = row['target_gene_id']

    interaction = evidence.get((tf, gene))

    row['tflink_support'] = interaction is not None
    row['tflink_source_available'] = tf in observed_sources

    row['tflink_n_edges'] = (
        interaction['n_edges'] if interaction else 0
    )

    row['tflink_small_scale'] = (
        interaction['small_scale'] if interaction else None
    )

    row['tflink_detection_methods'] = (
        ';'.join(sorted(interaction['methods']))
        if interaction else ''
    )

    row['tflink_pubmed_ids'] = (
        ';'.join(sorted(interaction['pubmed']))
        if interaction else ''
    )

    row['tflink_source_databases'] = (
        ';'.join(sorted(interaction['databases']))
        if interaction else ''
    )

    row['tflink_n_publications'] = (
        len(interaction['pubmed']) if interaction else 0
    )

    # Distinguish missing network coverage from absent interactions
    if interaction:
        row['tflink_status'] = 'interaction_found'

    elif row['tf_node_available'] != 'TRUE':
        row['tflink_status'] = 'tf_node_unavailable'

    elif row['target_node_available'] != 'TRUE':
        row['tflink_status'] = 'target_node_unavailable'

    elif tf not in observed_sources:
        row['tflink_status'] = 'tf_without_outgoing_edges'

    else:
        row['tflink_status'] = 'interaction_not_found'

    results.append(row)

annotation = pd.DataFrame(results)

# Validate completeness and uniqueness of candidate annotations
require_unique(
    annotation, ['tf_gene_id', 'target_gene_id'],
    'TFLink annotation'
)

assert len(annotation) == len(pairs)
assert set(zip(
    annotation.tf_gene_id,
    annotation.target_gene_id
)) == pairs

assert annotation.tflink_support.eq(
    annotation.tflink_status.eq('interaction_found')
).all()

assert annotation.tflink_support.eq(
    annotation.tflink_n_edges.gt(0)
).all()

# Identify supported interactions and small-scale evidence
supported = annotation[annotation.tflink_support].copy()

small_scale = supported[
    supported.tflink_small_scale.eq(True)
]

assert len(supported) == len(evidence)

# Save complete TF-target annotation
write_tsv(
    annotation,
    input_dir / 'tflink_tf_target_annotation.tsv'
)

# Summarize annotation status
status_summary = (
    annotation.tflink_status.value_counts()
    .rename_axis('tflink_status')
    .reset_index(name='n_pairs')
)

status_summary['pct'] = (
    100 * status_summary.n_pairs / len(annotation)
).round(2)

write_tsv(
    status_summary,
    qc_dir / 'tflink_annotation_status.tsv'
)

# Summarize supported regulatory interactions
summary = pd.DataFrame([
    ('TFLink network edges', n_edges),
    ('Candidate TF-target pairs', len(annotation)),
    ('Supported TF-target pairs', len(supported)),
    ('Pairs with small-scale support', len(small_scale)),
    ('Supported TF genes', supported.tf_gene_id.nunique()),
    ('Supported target genes', supported.target_gene_id.nunique())
], columns=['metric', 'count'])

write_tsv(
    summary,
    qc_dir / 'tflink_annotation_summary.tsv'
)

# Summarize evidence sources and experimental methods
for field, label, filename in [
    ('tflink_source_databases', 'database',
     'tflink_source_databases.tsv'),
    ('tflink_detection_methods', 'method',
     'tflink_detection_methods.tsv')
]:
    counts = Counter(
        item
        for value in supported[field]
        for item in split_field(value)
    )

    evidence_summary = pd.DataFrame(
        counts.most_common(),
        columns=[label, 'n_pairs']
    )

    write_tsv(evidence_summary, qc_dir / filename)

    print(f'\n=== TFLink {label} ===')
    print(evidence_summary.to_string(index=False))

# Summarize TFLink support by target gene biotype
genes = read_tsv('intermediate/genes.tsv')

require_columns(genes, ['gene_id', 'biotype'], 'gene annotation')
require_unique(genes, ['gene_id'], 'gene annotation')

biotypes = annotation.merge(
    genes[['gene_id', 'biotype']],
    left_on='target_gene_id',
    right_on='gene_id',
    how='left',
    validate='many_to_one'
)

assert biotypes.biotype.notna().all()

biotype_summary = biotypes.groupby('biotype').agg(
    n_pairs=('tf_gene_id', 'size'),
    supported_pairs=('tflink_support', 'sum'),
    target_genes=('target_gene_id', 'nunique')
).reset_index()

biotype_summary['supported_pct'] = (
    100 * biotype_summary.supported_pairs /
    biotype_summary.n_pairs
).round(2)

write_tsv(
    biotype_summary,
    qc_dir / 'tflink_annotation_biotypes.tsv'
)

# Report annotation statistics
print('\n=== TFLink annotation summary ===')
print(summary.to_string(index=False))

print('\nSupported TF-target pairs (%):',
      round(100 * len(supported) / len(annotation), 2))

print('\n=== Annotation status ===')
print(status_summary.to_string(index=False))

print('\n=== TFLink support by target gene biotype ===')
print(biotype_summary.to_string(index=False))

# === TFLink database ===
#            database  n_pairs
#                GTRD     4220
#               ReMap     1851
#               PAZAR      102
#            ORegAnno      102
#                HTRI       28
#                TRED        4
#              TRRUST        4
# TFactS_via_DoRothea        3

# === TFLink method ===
#                               method  n_pairs
#  chromatin immunoprecipitation assay     4461
#                  inferred by curator      111
#  chromatin immunoprecipitation array        8
# electrophoretic mobility shift assay        1

# === TFLink annotation summary ===
#                         metric   count
#           TFLink network edges 6739357
#      Candidate TF-target pairs   17671
#      Supported TF-target pairs    4462
# Pairs with small-scale support       9
#             Supported TF genes     252
#         Supported target genes    1301

# Supported TF-target pairs (%): 25.25

# === Annotation status ===
#             tflink_status  n_pairs   pct
#     interaction_not_found     6292 35.61
# tf_without_outgoing_edges     4938 27.94
#         interaction_found     4462 25.25
#   target_node_unavailable     1416  8.01
#       tf_node_unavailable      563  3.19

# === TFLink support by target gene biotype ===
#        biotype  n_pairs  supported_pairs  target_genes  supported_pct
#      antisense      292                2            29           0.68
#        lincRNA      241                0            25           0.00
# protein_coding    17138             4460          2086          26.02