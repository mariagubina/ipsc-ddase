"""Memory-efficient expression pseudobulk aggregation.

Stream the CSV directly from the ZIP archive.
Process one gene at a time without loading the full matrix.
"""

from common import *
import zipfile
import io
import csv
import time

start_time = time.time()

# --------------------------------------------------
# Load selected cells and donor-day assignments
# --------------------------------------------------

cells = read(
    'intermediate/cells.tsv',
    dtype={'cell': str}
)

unique(cells, ['cell'], 'selected cells')

wanted = set(cells.cell)
group = cells.set_index('cell').sample_id.to_dict()

samples = sorted(cells.sample_id.unique())
sample_index = {
    s: i for i, s in enumerate(samples)
}

path = C['expression']

print(f'Expression archive: {path}', flush=True)
print(f'Selected cells: {len(wanted):,}', flush=True)
print(f'Pseudobulk samples: {len(samples):,}', flush=True)

# --------------------------------------------------
# Open ZIP archive without extracting its contents
# --------------------------------------------------

with zipfile.ZipFile(path, 'r') as archive:

    members = [
        x for x in archive.namelist()
        if x.lower().endswith('.csv')
    ]

    if len(members) != 1:
        stop(f'Expected one CSV member, found: {members}')

    member = members[0]
    info = archive.getinfo(member)

    print(f'CSV member: {member}', flush=True)

    print(
        f'Uncompressed CSV size: '
        f'{info.file_size / 1024**3:.2f} GiB',
        flush=True
    )

    # ZipExtFile provides a streaming decompression interface.
    with archive.open(member, 'r') as binary:

        with io.TextIOWrapper(
            binary,
            encoding='utf-8-sig',
            newline=''
        ) as stream:

            reader = csv.reader(stream)

            # Read only the first CSV record.
            header = next(reader)

            print(
                f'Expression cells: {len(header)-1:,}',
                flush=True
            )

            # Find selected cell columns.
            positions = [
                i for i, cell in enumerate(header)
                if i > 0 and cell in wanted
            ]

            found = {header[i] for i in positions}
            missing = wanted - found

            if missing:
                stop(
                    f'{len(missing)} selected cells '
                    'absent from expression matrix'
                )

            if len(positions) != len(found):
                stop('Duplicate selected cell columns')

            # Each selected cell receives an integer
            # corresponding to its donor-day sample.
            sample_codes = np.array([
                sample_index[group[header[i]]]
                for i in positions
            ], dtype=np.int64)

            print(
                f'Matched cells: {len(positions):,}',
                flush=True
            )

            print(
                '\n=== Streaming expression matrix ===',
                flush=True
            )

            gene_ids = []
            seen = set()
            rows = []

            # ------------------------------------------
            # Process one gene at a time
            # ------------------------------------------

            for n, row in enumerate(reader, start=1):

                if len(row) != len(header):
                    stop(
                        f'Unexpected number of columns '
                        f'at gene row {n}'
                    )

                # Extract stable Ensembl gene ID.
                match = re.match(r'^(ENSG\d+)', row[0])

                if match is None:
                    stop(
                        f'Unrecognized gene ID: {row[0]}'
                    )

                gene_id = match.group(1)

                if gene_id in seen:
                    stop(f'Duplicate gene ID: {gene_id}')

                seen.add(gene_id)

                # Convert only the selected cells to floats.
                values = np.fromiter(
                    (float(row[i]) for i in positions),
                    dtype=np.float64,
                    count=len(positions)
                )

                if (
                    not np.isfinite(values).all()
                    or (values < 0).any()
                ):
                    stop(
                        f'Invalid expression counts: {gene_id}'
                    )

                # Sum expression by donor-day sample.
                # Each cell contributes to exactly one sample.
                summed = np.bincount(
                    sample_codes,
                    weights=values,
                    minlength=len(samples)
                )

                gene_ids.append(gene_id)
                rows.append(summed)

                if n == 1 or n % 1000 == 0:

                    elapsed = (
                        time.time() - start_time
                    ) / 60

                    print(
                        f'{n:,} genes processed; '
                        f'{elapsed:.2f} min elapsed',
                        flush=True
                    )

# --------------------------------------------------
# Construct the much smaller pseudobulk matrix
# --------------------------------------------------

if not rows:
    stop('No expression genes processed')

out = pd.DataFrame(
    np.vstack(rows),
    columns=samples
)

out.insert(0, 'gene_id', gene_ids)

unique(out, ['gene_id'], 'expression genes')

# Confirm consistency with metadata.
expected = read('intermediate/samples.tsv')

if set(samples) != set(expected.sample_id):
    stop('Pseudobulk sample IDs differ from metadata')

lib_sizes = out[samples].sum(axis=0)

if (lib_sizes <= 0).any():
    stop('Empty pseudobulk libraries')

# Write final output.
write(out, 'intermediate/pseudobulk_counts.tsv')

print('\n=== Final expression pseudobulk ===', flush=True)
print(f'Genes: {len(out):,}', flush=True)
print(f'Samples: {len(samples):,}', flush=True)

print('\nLibrary size distribution:')
print(lib_sizes.describe())

print(
    f'\nTotal elapsed: '
    f'{(time.time()-start_time)/60:.2f} minutes',
    flush=True
)
