"""Audit QC-passing metadata; select one line and one batch per biological donor.
Selection is based on cell availability only, never on allelic ratios or TF effects.
"""

from common import *

# Load cell-level metadata
meta = read_tsv(config['metadata'], dtype=str)
print('Metadata columns:', list(meta.columns))

# Check that the expected columns exist in the original metadata
column_map = config['metadata_columns']
required = [column_map[k] for k in ('cell', 'line', 'day', 'batch')]
require_columns(meta, required, 'metadata')

# Reverse the mapping: original column names -> pipeline column names
meta = meta.rename(columns={v: k for k, v in column_map.items() if v is not None})
meta = meta[['cell', 'line', 'day', 'batch']].copy()

# Convert differentiation days from strings to integers
meta['day'] = pd.to_numeric(meta.day.str.replace(r'^day\s*', '', regex=True, case=False), errors='raise').astype(int)

# Check valid differentiation days, missing identifiers and duplicate cells
assert meta.day.isin([0, 1, 2, 3]).all()
assert not meta[['cell', 'line', 'batch']].isna().any().any()
require_unique(meta, ['cell'], 'metadata')

# Count cells per line, experiment and day before filtering
cell_counts = meta.groupby(['line', 'batch', 'day']).size().rename('n_cells').reset_index()
write_tsv(cell_counts, 'results/qc/line_batch_day_counts.tsv')

# Multiple iPSC lines may originate from the same biological donor
# If the donor mapping is missing, generate a template for manual review
if not Path(config['line_map']).exists():
    line_map_template = pd.DataFrame({'line': sorted(meta.line.unique()), 'donor_id': ''})
    write_tsv(line_map_template, 'results/qc/line_map_to_review.tsv')
    stop('Review line_map_to_review.tsv; fill biological donor IDs and save as ' + config['line_map'])

# Load and validate the cell line-to-donor mapping
line_map = read_tsv(config['line_map'], dtype=str)
require_columns(line_map, ['line', 'donor_id'], 'line_map')
require_unique(line_map, ['line'], 'line_map')

if line_map.donor_id.isna().any():
    stop('Blank donor IDs in line map')

# Assign a biological donor ID to each cell; retain only mapped lines
meta = meta.merge(line_map[['line', 'donor_id']], on='line', how='inner', validate='many_to_one')

# Retain lines with both ALT and TOTAL read count matrices listed in the manifest
if Path(config['ase_manifest']).exists():
    ase_manifest = read_tsv(config['ase_manifest'], dtype=str)
    available_lines = set(ase_manifest.dropna(subset=['alt_file', 'total_file'])['line'])
    meta = meta[meta.line.isin(available_lines)].copy()

# A trajectory is defined by a donor, cell line and experimental batch
trajectory_keys = ['donor_id', 'line', 'batch']
day_keys = trajectory_keys + ['day']

# Exclude individual time points with insufficient numbers of cells
day_counts = meta.groupby(day_keys).size().rename('n_cells').reset_index()
day_counts = day_counts[day_counts.n_cells >= qc['min_cells']] # min_cells: 10

# Summarize each trajectory after excluding low-cell-count time points
trajectories = day_counts.groupby(trajectory_keys).agg(
    n_days=('day', 'nunique'),                       # Number of retained time points
    baseline=('day', lambda days: 0 in set(days)),   # Presence of day 0
    cells=('n_cells', 'sum')                         # Total number of retained cells
).reset_index()

# Require day 0 and a minimum number of differentiation time points
trajectories = trajectories[trajectories.baseline & (trajectories.n_days >= qc['min_timepoints'])] # min_timepoints: 2

# Rank trajectories by number of days, then by total cell count
# Use line and batch identifiers as deterministic tie-breakers
trajectories = trajectories.sort_values(
    ['donor_id', 'n_days', 'cells', 'line', 'batch'],
    ascending=[True, False, False, True, True]
)

# Retain the highest-ranked trajectory per biological donor
selected = trajectories.drop_duplicates('donor_id')

# Retain cells from selected trajectories and qualifying time points
meta = meta.merge(selected[trajectory_keys], on=trajectory_keys)
meta = meta.merge(day_counts[day_keys], on=day_keys)

# Assign a pseudobulk sample ID to each cell
meta['sample_id'] = meta.donor_id + '__D' + meta.day.astype(str)

if meta.empty:
    stop('No qualifying trajectories')

# Save cell-level metadata and selected differentiation trajectories
write_tsv(meta, 'intermediate/cells.tsv')
write_tsv(selected, 'results/qc/selected_lines.tsv')

# Generate sample-level metadata: one row per donor-day combination
samples = meta.groupby(day_keys + ['sample_id']).size().rename('n_cells').reset_index()
write_tsv(samples, 'intermediate/samples.tsv')

# Reshape cell counts into a donor-by-day matrix for QC
donor_day_matrix = samples.pivot(index='donor_id', columns='day', values='n_cells').reset_index()
write_tsv(donor_day_matrix, 'results/qc/donor_day_matrix.tsv')

print(f'{samples.donor_id.nunique()} donors, {len(samples)} donor-days, {len(meta)} cells')
# 90 donors, 325 donor-days, 26396 cells

# day  donors  cells  mean_cells  median_cells  min_cells  max_cells
# 0        90   7237       80.41          68.5         13        383
# 1        83   6843       82.45          65.0         11        453
# 2        79   6435       81.46          68.0         10        317
# 3        73   5881       80.56          61.0         11        293