"""Identify HipSci genotype files matching the selected iPSC lines"""

from common import *
import subprocess

ena_path = Path('results/qc/hipsci_file_manifest.tsv')
selected_path = Path('results/qc/genotype_selected_to_review.tsv')

# Retrieve the ENA file report if no local copy exists
# https://www.ebi.ac.uk/ena/browser/view/PRJEB11749
if not ena_path.exists():
    partial = ena_path.with_suffix('.tsv.part')

    subprocess.run([
        'curl', '--fail', '--silent', '--show-error', '--location',
        '--get', 'https://www.ebi.ac.uk/ena/portal/api/search',
        '--data-urlencode', 'query=study_accession="PRJEB11749"',
        '--data-urlencode', 'result=analysis',
        '--data-urlencode', 'fields=analysis_accession,submitted_ftp,submitted_bytes,submitted_md5',
        '--data-urlencode', 'format=tsv',
        '--data-urlencode', 'limit=0',
        '-o', str(partial)
    ], check=True)

    partial.rename(ena_path)

# Load the archived ENA file report
ena = read_tsv(ena_path, dtype=str)
require_columns(ena, ['submitted_ftp', 'submitted_bytes', 'submitted_md5'], 'ENA report')

# Expand semicolon-separated file records into individual rows
files = []

for row in ena.itertuples(index=False):
    urls = row.submitted_ftp.split(';')
    sizes = row.submitted_bytes.split(';')
    checksums = row.submitted_md5.split(';')

    assert len(urls) == len(sizes) == len(checksums)

    for url, size, checksum in zip(urls, sizes, checksums):
        files.append({
            'filename': Path(url).name,
            'url': 'https://' + url,
            'bytes': int(size),
            'md5': checksum
        })

files = pd.DataFrame(files)

# Identify imputed and phased HumanCoreExome genotype files
pattern = (
    r'^(.+)\.wec\.gtarray\.HumanCoreExome-12_v1_0'
    r'\.imputed_phased\.\d{8}\.genotypes\.vcf\.gz$'
)

files['genotype_sample'] = files.filename.str.extract(pattern)
vcfs = files.dropna(subset=['genotype_sample']).copy()

# Check whether each VCF has a corresponding Tabix index
available_urls = set(files.url)
vcfs['has_index'] = (vcfs.url + '.tbi').isin(available_urls)

# Load the selected differentiation trajectories
selected = read_tsv('results/qc/selected_lines.tsv', dtype=str)
require_unique(selected, ['donor_id'], 'selected trajectories')

# Map short cell line identifiers to full HipSci sample identifiers
meta = read_tsv(config['metadata'], dtype=str)
line_ids = meta[['donor_short_id', 'donor_long_id']].drop_duplicates()
require_unique(line_ids, ['donor_short_id'], 'cell line identifiers')

selected = selected.merge(
    line_ids,
    left_on='line',
    right_on='donor_short_id',
    how='left',
    validate='one_to_one'
)

assert selected.donor_long_id.notna().all()

# Require an exact match between the selected iPSC line and the genotype sample
rows = []

for row in selected.itertuples(index=False):
    matches = vcfs[vcfs.genotype_sample == row.donor_long_id]

    if len(matches) != 1:
        stop(f'{row.donor_id}: expected one exact VCF match, found {len(matches)}')

    match = matches.iloc[0]

    if not match.has_index:
        stop(f'{row.donor_id}: missing Tabix index')

    rows.append({
        'donor_id': row.donor_id,
        'donor_short_id': row.donor_short_id,
        'donor_long_id': row.donor_long_id,
        'genotype_sample': match.genotype_sample,
        'filename': match.filename,
        'url': match.url,
        'bytes': match.bytes,
        'md5': match.md5,
        'has_index': match.has_index,
        'match_type': 'exact_iPSC',
        'priority': 0
    })

# Save the selected genotype files
manifest = pd.DataFrame(rows).sort_values('donor_id')
require_unique(manifest, ['donor_id'], 'selected genotypes')
write_tsv(manifest, selected_path)

# Report selection statistics
print(f'ENA analysis records: {len(ena)}')
print(f'Submitted files: {len(files)}')
print(f'Imputed and phased VCFs: {len(vcfs)}')
print(f'Selected donors: {len(manifest)}')
print(f'Total VCF size: {manifest.bytes.sum() / 1e9:.2f} GB')

# Expected results based on the archived ENA report
# ENA analysis records: 695
# Submitted files: 1625
# Imputed and phased VCFs: 573
# Selected donors: 90
# Exact iPSC matches: 90
# Total VCF size: 43.41 GB
