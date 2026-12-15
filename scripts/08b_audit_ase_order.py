import csv
import gzip
from pathlib import Path
from collections import Counter

import pandas as pd

# Load donor manifest and selected samples
manifest = pd.read_csv("data/ase_manifest.tsv", sep="\t", dtype=str)
samples = pd.read_csv("intermediate/samples.tsv", sep="\t", dtype=str)

assert "line" in manifest.columns, manifest.columns.tolist()
assert "line" in samples.columns, samples.columns.tolist()

selected = set(samples["line"].dropna())
manifest = manifest[manifest["line"].isin(selected)]

assert len(selected) == 90
assert len(manifest) == 90
assert set(manifest["line"]) == selected

# Read matrix axes without loading numerical values
def read_axes(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open

    with opener(path, "rt", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        columns = next(reader)[1:]
        rows = [r[0] for r in reader if r]

    return rows, columns


results = []

for i, row in enumerate(manifest.itertuples(index=False), 1):
    alt_rows, alt_cols = read_axes(row.alt_file)
    total_rows, total_cols = read_axes(row.total_file)

    status = {
        "row_order": alt_rows == total_rows,
        "column_order": alt_cols == total_cols,
        "row_set": set(alt_rows) == set(total_rows),
        "column_set": set(alt_cols) == set(total_cols),
        "unique_axes": (
            len(set(alt_rows)) == len(alt_rows)
            and len(set(total_rows)) == len(total_rows)
            and len(set(alt_cols)) == len(alt_cols)
            and len(set(total_cols)) == len(total_cols)
        )
    }

    passed = all(status.values())
    results.append(passed)

    print(
        f"[{i}/90] {row.line}: "
        f"{'PASS' if passed else 'FAIL'}",
        flush=True
    )

    if not passed:
        print(status)

print("\n=== ASE matrix order audit ===")
print(Counter("PASS" if x else "FAIL" for x in results))

assert all(results), "Matrix axis mismatch detected"
