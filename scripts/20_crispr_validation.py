"""Validate candidate transcription factors against independent CRISPR screens"""

from common import *

qc_dir = Path('results/qc/regulatory')
archive = config['crispr_screen']

triplets = read_tsv(
    'intermediate/regulatory/candidate_triplets.tsv'
)

results = read_tsv(
    'results/models/regulatory/glmm_results.tsv'
)

# Integrate statistical results with candidate annotations
keys = ['triplet_id', 'rsnp', 'gene_id', 'tf_gene_id']

d = triplets.merge(
    results[keys + ['status', 'pvalue', 'padj']],
    on=keys,
    validate='one_to_one'
)

assert len(d) == len(triplets) == len(results)

d['tested'] = d.status.eq('ok') & d.pvalue.notna()
d['sig05'] = d.tested & d.padj.lt(0.05)
d['sig10'] = d.tested & d.padj.lt(0.10)

# Identify experimentally supported triplets
d['supported'] = False

for column in ['remap_support', 'ada_support', 'tflink_support']:
    values = d[column].astype(str).str.upper()

    assert values.isin(['TRUE', 'FALSE']).all()

    d['supported'] |= values.eq('TRUE')

d['tested_supported'] = d.tested & d.supported
d['sig05_supported'] = d.sig05 & d.supported

# Summarize statistical results at the TF level
tf = d.groupby(['tf_gene_id', 'tf_symbol']).agg(
    n_candidates=('triplet_id', 'size'),
    n_tested=('tested', 'sum'),
    n_fdr05=('sig05', 'sum'),
    n_fdr10=('sig10', 'sum'),
    n_tested_supported=('tested_supported', 'sum'),
    n_fdr05_supported=('sig05_supported', 'sum')
).reset_index()

require_unique(tf, ['tf_gene_id'], 'Candidate TFs')
require_unique(tf, ['tf_symbol'], 'Candidate TF symbols')

tf['family'] = np.where(
    tf.tf_symbol.str.match(r'^(ZNF|ZFP)'),
    'ZNF_ZFP',
    'Other'
)

# Read the original CRISPR screening results
xls = pd.ExcelFile(archive)

def read_screen(sheet, prefix):
    x = pd.read_excel(xls, sheet_name=sheet)

    columns = [
        'id', 'num',
        'neg|fdr', 'pos|fdr',
        'neg|rank', 'pos|rank',
        'neg|lfc', 'pos|lfc'
    ]

    require_columns(x, columns, sheet)

    x = x[columns].copy()
    x = x.dropna(subset=['id'])
    x['id'] = x.id.astype(str).str.strip()

    for column in columns[1:]:
        x[column] = pd.to_numeric(
            x[column], errors='coerce'
        )

    # Retain genes with complete screening statistics
    x = x[
        x.num.gt(0)
        & x['neg|fdr'].between(0, 1)
        & x['pos|fdr'].between(0, 1)
        & x['neg|rank'].gt(0)
        & x['pos|rank'].gt(0)
    ].copy()

    # Normalize ranks to account for different library sizes
    x['neg_rank_fraction'] = (
        x['neg|rank'] / x['neg|rank'].max()
    )

    x['pos_rank_fraction'] = (
        x['pos|rank'] / x['pos|rank'].max()
    )

    # Retain only genes relevant to the candidate TF set
    x = x[x.id.isin(tf.tf_symbol)].copy()

    require_unique(x, ['id'], sheet)

    x = x.rename(columns={'id': 'tf_symbol'})

    x = x.rename(columns={
        c: f'{prefix}_{c.replace("|", "_")}'
        for c in x.columns
        if c != 'tf_symbol'
    })

    return x

gecko = read_screen('GeCKO FDR', 'gecko')
brunello = read_screen('Brnuello FDR', 'brunello')

# Read the published reproducible hit lists
def read_hits(sheet):
    x = pd.read_excel(xls, sheet_name=sheet)

    positive = set(
        x.iloc[:, 0].dropna().astype(str).str.strip()
    )

    negative = set(
        x.iloc[:, 1].dropna().astype(str).str.strip()
    )

    assert not positive.intersection(negative)

    return positive, negative

z_positive, z_negative = read_hits(
    'overlapped hits from Z-score'
)

fdr_positive, fdr_negative = read_hits(
    'overlapped hits from FDR'
)

z_hits = z_positive | z_negative
fdr_hits = fdr_positive | fdr_negative

print('\n=== Published CRISPR hit lists ===')
print('Z-score positive regulators:', len(z_positive))
print('Z-score negative regulators:', len(z_negative))
print('FDR positive regulators:', len(fdr_positive))
print('FDR negative regulators:', len(fdr_negative))
print('Total Z-score hits:', len(z_hits))
print('Total FDR hits:', len(fdr_hits))
print('All FDR hits in Z-score list:', fdr_hits <= z_hits)

# Attach CRISPR screening statistics to all candidate TFs
tf = tf.merge(
    gecko, on='tf_symbol',
    how='left', validate='one_to_one'
)

tf = tf.merge(
    brunello, on='tf_symbol',
    how='left', validate='one_to_one'
)

tf['gecko_available'] = tf.gecko_num.notna()
tf['brunello_available'] = tf.brunello_num.notna()

tf['both_screens'] = (
    tf.gecko_available & tf.brunello_available
)

tf['crispr_z_hit'] = tf.tf_symbol.isin(z_hits)
tf['crispr_fdr_hit'] = tf.tf_symbol.isin(fdr_hits)

tf['crispr_z_direction'] = np.select(
    [
        tf.tf_symbol.isin(z_positive),
        tf.tf_symbol.isin(z_negative)
    ],
    ['positive_regulator', 'negative_regulator'],
    default='not_hit'
)

tf['crispr_fdr_direction'] = np.select(
    [
        tf.tf_symbol.isin(fdr_positive),
        tf.tf_symbol.isin(fdr_negative)
    ],
    ['positive_regulator', 'negative_regulator'],
    default='not_hit'
)

# Require consistent directional evidence across both screens
tf['crispr_rank_score'] = 1 - np.minimum(
    np.maximum(
        tf.gecko_neg_rank_fraction,
        tf.brunello_neg_rank_fraction
    ),
    np.maximum(
        tf.gecko_pos_rank_fraction,
        tf.brunello_pos_rank_fraction
    )
)

# Higher scores indicate stronger replicated screening evidence
tf['selected_fdr05'] = tf.n_fdr05.gt(0)
tf['selected_fdr10'] = tf.n_fdr10.gt(0)
tf['selected_supported'] = tf.n_fdr05_supported.gt(0)

print('\n=== CRISPR screen coverage ===')
print('Candidate TFs:', len(tf))
print('GeCKO:', tf.gecko_available.sum())
print('Brunello:', tf.brunello_available.sum())
print('Both screens:', tf.both_screens.sum())

print('\n=== TFs missing from either screen ===')
print(tf.loc[
    ~tf.both_screens,
    ['tf_symbol', 'gecko_available', 'brunello_available']
].to_string(index=False))

# Restrict the enrichment background to tested TFs in both screens
background = tf[
    tf.both_screens & tf.n_tested.gt(0)
].copy()

# Define candidate and significant TF subsets
subsets = {
    'All tested TFs': background,
    'FDR10': background[background.selected_fdr10],
    'FDR05': background[background.selected_fdr05],
    'FDR05_supported': background[background.selected_supported]
}

# Summarize CRISPR hit representation
summary = []

for name, x in subsets.items():
    summary.append({
        'subset': name,
        'n_tfs': len(x),
        'n_crispr_z_hits': x.crispr_z_hit.sum(),
        'n_crispr_fdr_hits': x.crispr_fdr_hit.sum(),
        'crispr_z_pct': 100 * x.crispr_z_hit.mean(),
        'crispr_fdr_pct': 100 * x.crispr_fdr_hit.mean(),
        'mean_rank_score': x.crispr_rank_score.mean(),
        'median_rank_score': x.crispr_rank_score.median()
    })

summary = pd.DataFrame(summary)

for endpoint in ['z', 'fdr']:
    column = f'crispr_{endpoint}_pct'
    baseline = summary[column].iloc[0]

    summary[f'{endpoint}_fold_enrichment'] = (
        summary[column] / baseline if baseline > 0 else np.nan
    )

print('\n=== CRISPR validation summary ===')
print(summary.round(4).to_string(index=False))

# Report the identities of recovered CRISPR hits
hits = background[
    background.crispr_z_hit | background.crispr_fdr_hit
].copy()

hits = hits.sort_values(
    ['selected_supported', 'n_fdr05', 'crispr_rank_score'],
    ascending=False
)

hit_columns = [
    'tf_symbol',
    'crispr_z_direction',
    'crispr_fdr_direction',
    'n_tested',
    'n_fdr05',
    'n_fdr10',
    'n_fdr05_supported',
    'gecko_neg_fdr',
    'gecko_pos_fdr',
    'brunello_neg_fdr',
    'brunello_pos_fdr'
]

print('\n=== CRISPR hits among candidate TFs ===')
print(hits[hit_columns].to_string(index=False))

# Identify top replicated screen scores among significant TFs
print('\n=== Strongest CRISPR-ranked significant TFs ===')

print(background[
    background.selected_fdr05
].sort_values(
    'crispr_rank_score', ascending=False
)[[
    'tf_symbol',
    'crispr_rank_score',
    'crispr_z_hit',
    'crispr_fdr_hit',
    'n_fdr05',
    'n_fdr05_supported'
]].head(20).to_string(index=False))

# Perform stratified resampling at the TF level
# Preserve the number of selected TFs within each stratum
rng = np.random.default_rng(config['model']['seed'])
n_permutations = 10000

def permutation_test(data, selected_column, supported=False):
    x = data.copy()

    if supported:
        x = x[x.n_tested_supported.gt(0)].copy()

    x = x.reset_index(drop=True)

    # Control for the number of opportunities to obtain a significant result
    bins = [0, 5, 15, 40, 100, np.inf]

    x['candidate_bin'] = pd.cut(
        x.n_tested, bins=bins
    )

    strata_columns = ['candidate_bin', 'family']

    if supported:
        # Also control for the number of experimentally supported candidates
        x['support_bin'] = pd.cut(
            x.n_tested_supported,
            bins=[0, 5, 20, np.inf]
        )

        strata_columns.append('support_bin')

    selected = x[selected_column].to_numpy(dtype=bool)
    n_selected = int(selected.sum())

    if n_selected == 0:
        stop(f'No eligible TFs for {selected_column}')

    values = x[[
        'crispr_fdr_hit',
        'crispr_z_hit',
        'crispr_rank_score'
    ]].to_numpy(dtype=float)

    observed = values[selected].sum(axis=0)

    groups = []

    for _, group in x.groupby(
        strata_columns, observed=True
    ):
        idx = group.index.to_numpy()
        n = int(selected[idx].sum())

        if n > 0:
            groups.append((idx, n))

    assert sum(n for _, n in groups) == n_selected

    # Generate the null distribution without changing TF family composition
    null = np.zeros((n_permutations, values.shape[1]))

    for idx, n in groups:
        if n == len(idx):
            null += values[idx].sum(axis=0)
            continue

        for i in range(n_permutations):
            sampled = rng.choice(idx, size=n, replace=False)
            null[i] += values[sampled].sum(axis=0)

    output = []

    endpoints = [
        'Replicated FDR hits',
        'Replicated Z-score hits',
        'Mean replicated rank score'
    ]

    for j, endpoint in enumerate(endpoints):
        scale = n_selected if j == 2 else 1

        expected = null[:, j].mean()

        pvalue = (
            1 + np.sum(null[:, j] >= observed[j] - 1e-12)
        ) / (n_permutations + 1)

        output.append({
            'subset': selected_column,
            'endpoint': endpoint,
            'background_tfs': len(x),
            'selected_tfs': n_selected,
            'observed': observed[j] / scale,
            'expected': expected / scale,
            'fold_enrichment': (
                observed[j] / expected
                if expected > 0 else np.nan
            ),
            'permutation_pvalue': pvalue
        })

    return pd.DataFrame(output)

permutations = pd.concat([
    permutation_test(background, 'selected_fdr05'),
    permutation_test(background, 'selected_fdr10'),
    permutation_test(
        background,
        'selected_supported',
        supported=True
    )
], ignore_index=True)

print('\n=== Stratified permutation tests ===')
print(permutations.round(5).to_string(index=False))

# Save the full TF-level validation and QC results
write_tsv(
    tf,
    qc_dir / 'crispr_tf_validation.tsv'
)

write_tsv(
    hits,
    qc_dir / 'crispr_recovered_hits.tsv'
)

write_tsv(
    summary,
    qc_dir / 'crispr_validation_summary.tsv'
)

write_tsv(
    permutations,
    qc_dir / 'crispr_permutation_tests.tsv'
)
