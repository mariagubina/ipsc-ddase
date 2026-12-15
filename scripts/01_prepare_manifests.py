"""Prepare cell line and ASE manifests from the original Cuomo metadata"""

from common import *

# Load cell-level metadata
meta = read_tsv(config['metadata'], dtype=str)
require_columns(meta, ['donor', 'donor_short_id', 'donor_long_id'], 'metadata')

# Extract unique combinations of donor and cell line identifiers
lines = meta[['donor', 'donor_short_id', 'donor_long_id']].drop_duplicates()
assert not lines.isna().any().any()
require_unique(lines, ['donor_short_id'], 'cell lines')

# Map iPSC lines to biological donors
line_map = lines[['donor_short_id', 'donor']].rename(
    columns={'donor_short_id': 'line', 'donor': 'donor_id'}
).sort_values('line')

write_tsv(line_map, config['line_map'])

# Locate the extracted ASE matrices
ase_dir = Path(config['ase_dir']) / 'ase_aggregated_by_donor_open_access_lines'

if not ase_dir.is_dir():
    stop(f'ASE directory not found: {ase_dir}')

# Identify cell lines with both ALT and TOTAL read count matrices
rows = []
missing = []

for row in lines.itertuples(index=False):
    alt_file = ase_dir / f'{row.donor_long_id}.ase.lowthresh.altcount.tsv'
    total_file = ase_dir / f'{row.donor_long_id}.ase.lowthresh.totalcount.tsv'

    if all(p.is_file() and p.stat().st_size > 0 for p in (alt_file, total_file)):
        rows.append({
            'line': row.donor_short_id,
            'alt_file': str(alt_file),
            'total_file': str(total_file)
        })
    else:
        missing.append(row.donor_short_id)

# Save the manifest of available ASE matrices
ase_manifest = pd.DataFrame(rows, columns=['line', 'alt_file', 'total_file'])
ase_manifest = ase_manifest.sort_values('line')
write_tsv(ase_manifest, config['ase_manifest'])

# Report manifest statistics
print(f'Cell lines: {len(line_map)}')
print(f'Biological donors: {line_map.donor_id.nunique()}')
print(f'Complete ASE pairs: {len(ase_manifest)}')
print(f'Missing ASE pairs: {len(missing)}')
print('Lines without complete ASE data:', ', '.join(sorted(missing)))

# Cell lines: 126
# Biological donors: 125
# Complete ASE pairs: 105
# Missing ASE pairs: 21
