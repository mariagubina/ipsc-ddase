"""Annotate candidate SNP-TF pairs with allele-specific binding evidence from ADASTRA"""

from common import *
import io
import math
from zipfile import ZipFile
from collections import defaultdict, Counter

input_dir = Path('intermediate/regulatory')
qc_dir = Path('results/qc/regulatory')
archive = Path(config['adastra'])
fdr_threshold = config['adastra_fdr']

missing_values = {'', 'NA', 'None', 'n/a', '.'}

def numeric(value):
    """Convert an ADASTRA field to a finite numeric value"""
    if value is None or value in missing_values:
        return None

    value = float(value)
    return value if math.isfinite(value) else None

# Load candidate SNP-TF pairs and validated coordinate conversions
hits = read_tsv(input_dir / 'motif_hits_mapped.tsv')
liftover = read_tsv(
    input_dir / 'adastra_snp_liftover.tsv',
    dtype=str, keep_default_na=False
)
tf_mapping = read_tsv(input_dir / 'adastra_tf_mapping.tsv')

require_columns(hits, ['SNP_id', 'tf_gene_id'], 'motif predictions')
require_columns(liftover, [
    'rsnp', 'rsid', 'chr38', 'pos38', 'lift_strand',
    'lift_status', 'ref19_on_hg38', 'alt19_on_hg38'
], 'SNP liftover')
require_columns(tf_mapping, ['tf_gene_id', 'file'], 'ADASTRA TF mapping')

require_unique(liftover, ['rsnp'], 'SNP liftover')
require_unique(tf_mapping, ['tf_gene_id'], 'ADASTRA TF mapping')
require_unique(tf_mapping, ['file'], 'ADASTRA TF files')

assert 0 < fdr_threshold < 1

pairs = sorted(set(zip(hits.SNP_id, hits.tf_gene_id)))

snps = liftover.set_index('rsnp').to_dict('index')
mapping = tf_mapping.set_index('tf_gene_id').file.to_dict()

assert pairs
assert set(snps) == {snp for snp, tf in pairs}
assert set(mapping).issubset({tf for snp, tf in pairs})

# Group candidate SNPs by ADASTRA TF file and genomic position
queries = defaultdict(lambda: defaultdict(list))

for snp, tf in pairs:
    s = snps[snp]

    if s['lift_status'] != 'PASS' or tf not in mapping:
        continue

    position = (s['chr38'], int(s['pos38']))
    queries[mapping[tf]][position].append((snp, tf))

query_pairs = sum(
    len(p) for positions in queries.values()
    for p in positions.values()
)

print(f'Candidate SNP-TF pairs: {len(pairs):,}')
print(f'Queryable SNP-TF pairs: {query_pairs:,}')
print(f'ADASTRA TF files to process: {len(queries):,}')

# Preserve original experimental and motif annotation fields
raw_fields = [
    'ID', 'ref', 'alt', 'repeat_type',
    'mean_BAD', 'mean_SNP_per_segment',
    'n_aggregated', 'total_cover',
    'es_mean_ref', 'es_mean_alt',
    'fdrp_bh_ref', 'fdrp_bh_alt',
    'motif_log_pref', 'motif_log_palt',
    'motif_fc', 'motif_pos', 'motif_orient',
    'motif_conc', 'motif_index'
]

required_fields = set(raw_fields) | {'#chr', 'start', 'end'}

# Stream ADASTRA records directly from the ZIP archive
position_hits = Counter()
matches = defaultdict(list)

with ZipFile(archive) as z:
    missing_files = set(queries) - set(z.namelist())

    if missing_files:
        stop(f'ADASTRA files missing from archive: {missing_files}')

    for i, (filename, targets) in enumerate(queries.items(), start=1):
        with z.open(filename) as raw:
            with io.TextIOWrapper(raw, encoding='utf-8') as stream:
                reader = csv.DictReader(stream, delimiter='\t')

                if not required_fields.issubset(reader.fieldnames or []):
                    stop(f'Missing ADASTRA columns in {filename}')

                for row in reader:
                    position = (row['#chr'], int(row['end']))

                    if position not in targets:
                        continue

                    assert int(row['start']) == int(row['end']) - 1

                    # Match both genomic coordinates and allele identities
                    for pair in targets[position]:
                        snp, tf = pair
                        s = snps[snp]

                        position_hits[pair] += 1

                        expected = (
                            s['ref19_on_hg38'],
                            s['alt19_on_hg38']
                        )
                        observed = (row['ref'], row['alt'])

                        if observed == expected:
                            matches[pair].append((row, 'direct'))

                        elif observed == expected[::-1]:
                            matches[pair].append((row, 'swapped'))

        if i % 25 == 0 or i == len(queries):
            print(
                f'Processed {i}/{len(queries)} TF files; '
                f'matched pairs: {len(matches):,}',
                flush=True
            )

# Construct a complete annotation for every candidate SNP-TF pair
results = []

for pair in pairs:
    snp, tf = pair
    s = snps[snp]

    out = {
        'rsnp': snp,
        'tf_gene_id': tf,
        'rsid': s['rsid'],
        'chr38': s['chr38'],
        'pos38': s['pos38'],
        'lift_strand': s['lift_strand'],
        'adastra_file': mapping.get(tf, ''),
        'adastra_status': '',
        'allele_match': '',
        'rsid_match': '',
        'n_position_hits': position_hits[pair],
        'n_allele_matches': len(matches.get(pair, [])),
        'fdr_ref19': '',
        'fdr_alt19': '',
        'es_ref19': '',
        'es_alt19': '',
        'asb_direction': '',
        'motif_fc_alt19': ''
    }

    out.update({f'adastra_{field}': '' for field in raw_fields})

    # Distinguish unavailable data from tested nonsignificant interactions
    if s['lift_status'] != 'PASS':
        out['adastra_status'] = 'liftover_failed'

    elif tf not in mapping:
        out['adastra_status'] = 'tf_file_unavailable'

    elif position_hits[pair] == 0:
        out['adastra_status'] = 'snp_not_found'

    elif pair not in matches:
        out['adastra_status'] = 'allele_mismatch'

    elif len(matches[pair]) > 1:
        out['adastra_status'] = 'multiple_records'

    else:
        row, orientation = matches[pair][0]

        out['allele_match'] = orientation
        out.update({
            f'adastra_{field}': row[field]
            for field in raw_fields
        })

        # Record rsID concordance independently of coordinate matching
        if s['rsid'] in missing_values or row['ID'] in missing_values:
            out['rsid_match'] = 'missing'
        else:
            out['rsid_match'] = (
                'match' if s['rsid'] == row['ID'] else 'mismatch'
            )

        # Extract experimental statistics and predicted motif effects
        f_ref = numeric(row['fdrp_bh_ref'])
        f_alt = numeric(row['fdrp_bh_alt'])
        e_ref = numeric(row['es_mean_ref'])
        e_alt = numeric(row['es_mean_alt'])
        fc = numeric(row['motif_fc'])

        # Orient all statistics to the original GRCh37 alleles
        if orientation == 'swapped':
            f_ref, f_alt = f_alt, f_ref
            e_ref, e_alt = e_alt, e_ref

            if fc is not None:
                fc = -fc

        out.update({
            'fdr_ref19': f_ref,
            'fdr_alt19': f_alt,
            'es_ref19': e_ref,
            'es_alt19': e_alt,
            'motif_fc_alt19': fc
        })

        # Classify allele-specific binding using ADASTRA-adjusted FDR
        if f_ref is None or f_alt is None:
            out['adastra_status'] = 'missing_fdr'

        else:
            assert 0 <= f_ref <= 1
            assert 0 <= f_alt <= 1

            sig_ref = f_ref < fdr_threshold
            sig_alt = f_alt < fdr_threshold

            if sig_ref and sig_alt:
                out['adastra_status'] = 'significant_both'

            elif sig_ref:
                out['adastra_status'] = 'significant_REF'
                out['asb_direction'] = -1

            elif sig_alt:
                out['adastra_status'] = 'significant_ALT'
                out['asb_direction'] = 1

            else:
                out['adastra_status'] = 'tested_nonsignificant'

    results.append(out)

annotation = pd.DataFrame(results)

# Validate completeness and uniqueness of the final annotation
require_unique(
    annotation, ['rsnp', 'tf_gene_id'], 'ADASTRA annotation'
)

assert len(annotation) == len(pairs)
assert set(zip(annotation.rsnp, annotation.tf_gene_id)) == set(pairs)
assert annotation.adastra_status.ne('').all()

# Identify significant and successfully tested ASB interactions
significant_statuses = {
    'significant_REF',
    'significant_ALT',
    'significant_both'
}

significant = annotation[
    annotation.adastra_status.isin(significant_statuses)
]

tested = annotation[
    annotation.adastra_status.isin(
        significant_statuses | {'tested_nonsignificant'}
    )
]

# Save the complete SNP-TF annotation
write_tsv(
    annotation,
    input_dir / 'adastra_snp_tf_annotation.tsv'
)

# Summarize annotation status
status_summary = (
    annotation.adastra_status.value_counts()
    .rename_axis('adastra_status')
    .reset_index(name='n_pairs')
)

status_summary['pct'] = (
    100 * status_summary.n_pairs / len(annotation)
).round(3)

write_tsv(
    status_summary,
    qc_dir / 'adastra_annotation_status.tsv'
)

# Summarize allele orientation and rsID concordance
for field, filename in [
    ('allele_match', 'adastra_allele_orientation.tsv'),
    ('rsid_match', 'adastra_rsid_concordance.tsv')
]:
    summary = (
        annotation.loc[annotation[field].ne(''), field]
        .value_counts()
        .rename_axis(field)
        .reset_index(name='n_pairs')
    )

    write_tsv(summary, qc_dir / filename)

    print(f'\n=== {field} ===')
    print(summary.to_string(index=False))

# Summarize experimental ASB coverage
summary = pd.DataFrame([
    ('Candidate SNP-TF pairs', len(annotation)),
    ('Queryable SNP-TF pairs', query_pairs),
    ('Pairs with position matches',
     int(annotation.n_position_hits.gt(0).sum())),
    ('Pairs with allele matches',
     int(annotation.n_allele_matches.gt(0).sum())),
    ('Pairs with unique allele matches',
     int(annotation.n_allele_matches.eq(1).sum())),
    ('Tested ASB pairs', len(tested)),
    ('Significant ASB pairs', len(significant)),
    ('SNPs with significant ASB', significant.rsnp.nunique()),
    ('TFs with significant ASB', significant.tf_gene_id.nunique())
], columns=['metric', 'count'])

write_tsv(summary, qc_dir / 'adastra_annotation_summary.tsv')

# Report annotation statistics
print('\n=== ADASTRA annotation status ===')
print(status_summary.to_string(index=False))

print('\n=== ADASTRA annotation summary ===')
print(summary.to_string(index=False))

print(
    '\nSignificant ASB among all candidate pairs (%):',
    round(100 * len(significant) / len(annotation), 2)
)

if len(tested):
    print(
        'Significant ASB among tested pairs (%):',
        round(100 * len(significant) / len(tested), 2)
    )

# === ADASTRA annotation summary ===
#                           metric  count
#           Candidate SNP-TF pairs  17584
#           Queryable SNP-TF pairs  14359
#                 Tested ASB pairs   1301
#            Significant ASB pairs     87
#        SNPs with significant ASB     78
#         TFs with significant ASB     49

# Significant ASB among all candidate pairs (%): 0.49
# Significant ASB among tested pairs (%): 6.69