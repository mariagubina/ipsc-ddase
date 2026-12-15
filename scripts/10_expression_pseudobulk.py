"""Aggregate gene expression into donor-day pseudobulk samples without loading the full matrix"""

from common import *
import zipfile
import io
import time

start_time = time.monotonic()

# Load selected cells and their donor-day assignments
cells = read_tsv('intermediate/cells.tsv', dtype=str)
require_columns(cells, ['cell', 'sample_id'], 'selected cells')
require_unique(cells, ['cell'], 'selected cells')
assert not cells[['cell', 'sample_id']].isna().any().any()

wanted_cells = set(cells.cell)
cell_to_sample = cells.set_index('cell').sample_id.to_dict()

# Assign an integer index to each pseudobulk sample
samples = sorted(cells.sample_id.unique())
sample_index = {sample: i for i, sample in enumerate(samples)}

# Confirm consistency with sample-level metadata
expected = read_tsv('intermediate/samples.tsv', dtype=str)

if set(samples) != set(expected.sample_id):
    stop('Pseudobulk sample IDs differ from metadata')

path = config['expression']
print(f'Selected cells: {len(wanted_cells):,}', flush=True)

gene_ids = []
seen = set()
rows = []

# Open the ZIP archive without extracting its contents
with zipfile.ZipFile(path, 'r') as archive:
    members = [name for name in archive.namelist() if name.lower().endswith('.csv')]

    if len(members) != 1:
        stop(f'Expected one CSV member, found: {members}')

    member = members[0]

    # Stream decompressed CSV records directly from the archive
    with archive.open(member, 'r') as binary:
        with io.TextIOWrapper(binary, encoding='utf-8-sig', newline='') as stream:
            reader = csv.reader(stream)
            header = next(reader)

            print(f'Expression cells: {len(header) - 1:,}', flush=True)

            # Identify columns corresponding to selected cells
            positions = [i for i, cell in enumerate(header) if i > 0 and cell in wanted_cells]
            found = {header[i] for i in positions}
            missing = wanted_cells - found

            if missing:
                stop(f'{len(missing)} selected cells absent from expression matrix')
            if len(positions) != len(found):
                stop('Duplicate selected cell columns')

            # Map selected expression columns to pseudobulk sample indices
            sample_codes = np.array([
                sample_index[cell_to_sample[header[i]]]
                for i in positions
            ], dtype=np.int64)

            print(f'Matched cells: {len(positions):,}', flush=True)
            print('\n=== Streaming expression matrix ===', flush=True)

            # Process one gene at a time
            for n, row in enumerate(reader, start=1):
                if len(row) != len(header):
                    stop(f'Unexpected number of columns at gene row {n}')

                # Extract the stable Ensembl gene ID
                match = re.match(r'^(ENSG\d+)', row[0])

                if match is None:
                    stop(f'Unrecognized gene ID: {row[0]}')

                gene_id = match.group(1)

                if gene_id in seen:
                    stop(f'Duplicate gene ID: {gene_id}')

                seen.add(gene_id)

                # Convert expression counts only for selected cells
                values = np.fromiter(
                    (float(row[i]) for i in positions),
                    dtype=np.float64,
                    count=len(positions)
                )

                if not np.isfinite(values).all() or (values < 0).any():
                    stop(f'Invalid expression counts: {gene_id}')

                # Sum expression counts by donor-day sample
                summed = np.bincount(sample_codes, weights=values, minlength=len(samples))

                gene_ids.append(gene_id)
                rows.append(summed)

                if n == 1 or n % 1000 == 0:
                    elapsed = (time.monotonic() - start_time) / 60
                    print(f'{n:,} genes processed; {elapsed:.2f} min elapsed', flush=True)

# Construct the gene-by-sample pseudobulk matrix
if not rows:
    stop('No expression genes processed')

expression_pb = pd.DataFrame(np.vstack(rows), columns=samples)
expression_pb.insert(0, 'gene_id', gene_ids)
require_unique(expression_pb, ['gene_id'], 'expression genes')

# Verify that every pseudobulk library contains expression counts
library_sizes = expression_pb[samples].sum(axis=0)

if (library_sizes <= 0).any():
    stop('Empty pseudobulk libraries')

# Save the unnormalized expression pseudobulk matrix
write_tsv(expression_pb, 'intermediate/pseudobulk_counts.tsv')

print('\n=== Final expression pseudobulk ===')
print(f'Genes: {len(expression_pb):,}') # 11,231
print('\nLibrary size distribution (million counts):')
print((library_sizes / 1e6).describe().drop('count').round(2).to_string())

# Library size distribution (million counts):
# mean     42.11
# std      31.06
# min       2.68
# 25%      19.06
# 50%      35.31
# 75%      54.73
# max     208.20