from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
import hashlib
import pandas as pd

# Number of simultaneous downloads.
WORKERS = 4

outdir = Path("data/genotypes")
outdir.mkdir(parents=True, exist_ok=True)

m = pd.read_csv(
    "results/qc/genotype_selected_to_review.tsv",
    sep="\t"
)

assert len(m) == 90
assert m.donor_id.is_unique
assert (m.match_type == "exact_iPSC").all()


def md5sum(path):
    """Calculate MD5 without loading the file into RAM."""
    h = hashlib.md5()

    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(2**20), b""):
            h.update(chunk)

    return h.hexdigest()


def download(url, dest, expected_md5=None):
    """Download, resume interrupted transfers and verify."""

    if dest.exists():
        if expected_md5 is None or md5sum(dest) == expected_md5:
            return

        raise RuntimeError(f"Checksum mismatch: {dest}")

    partial = Path(str(dest) + ".part")

    subprocess.run([
        "curl",
        "--fail",
        "--location",
        "--retry", "10",
        "--retry-all-errors",
        "--retry-delay", "30",
        "--connect-timeout", "30",
        "--silent",
        "--show-error",
        "-C", "-",
        "-o", str(partial),
        url
    ], check=True)

    if expected_md5 is not None:
        if md5sum(partial) != expected_md5:
            raise RuntimeError(
                f"Checksum mismatch: {partial}"
            )

    partial.rename(dest)


def process(row):

    donor = row.donor_id
    dest = outdir / row.filename

    print(f"START {donor}", flush=True)

    # Download the compressed VCF.
    download(row.url, dest, row.md5)

    # Download its Tabix index.
    download(
        row.url + ".tbi",
        Path(str(dest) + ".tbi")
    )

    # Verify the internal VCF sample identifier.
    samples = subprocess.check_output(
        ["bcftools", "query", "-l", str(dest)],
        text=True
    ).strip().splitlines()

    if samples != [row.genotype_sample]:
        raise RuntimeError(
            f"{donor}: unexpected VCF samples {samples}"
        )

    print(f"DONE {donor}", flush=True)


def safe_process(row):
    try:
        process(row)
        return None
    except Exception as e:
        print(f"FAILED {row.donor_id}: {e}", flush=True)
        return row.donor_id


with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    results = list(pool.map(safe_process, m.itertuples(index=False)))

failed = [x for x in results if x is not None]

Path("logs/failed_genotype_donors.txt").write_text(
    "".join(f"{donor}\n" for donor in failed)
)

print(f"Successful donors: {len(m) - len(failed)}")
print(f"Failed donors: {len(failed)}")

if failed:
    print("Failed donors:", ", ".join(failed))
    raise SystemExit(1)

print("All genotype downloads completed.")
