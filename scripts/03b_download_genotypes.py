"""Download and validate imputed and phased HipSci genotypes (GRCh37)"""

from common import *
from concurrent.futures import ThreadPoolExecutor
import subprocess
import hashlib

# Number of simultaneous downloads
WORKERS = 4

outdir = Path('data/genotypes')
outdir.mkdir(parents=True, exist_ok=True)

# Load and validate the selected genotype manifest
manifest = read_tsv('results/qc/genotype_selected_to_review.tsv', dtype=str)
require_unique(manifest, ['donor_id'], 'genotype manifest')
assert (manifest.match_type == 'exact_iPSC').all()
assert manifest.md5.notna().all()

# Retrieve checksums for all submitted files, including Tabix indices
ena = read_tsv('results/qc/hipsci_file_manifest.tsv', dtype=str)
checksums = {}

for row in ena.itertuples(index=False):
    urls = row.submitted_ftp.split(';')
    md5s = row.submitted_md5.split(';')

    assert len(urls) == len(md5s)

    for url, md5 in zip(urls, md5s):
        checksums['https://' + url] = md5

def md5sum(path):
    """Calculate MD5 without loading the entire file into RAM"""
    checksum = hashlib.md5()
    with open(path, 'rb') as file:
        for chunk in iter(lambda: file.read(2**20), b''):
            checksum.update(chunk)
    return checksum.hexdigest()

def download(url, dest, expected_md5):
    """Download a file, resume interrupted transfers and verify MD5"""

    # Verify previously downloaded files
    if dest.exists():
        if md5sum(dest) == expected_md5:
            return
        raise RuntimeError(f'Checksum mismatch: {dest}')

    # Store incomplete downloads separately
    partial = Path(str(dest) + '.part')

    subprocess.run([
        'curl', '--fail', '--location',
        '--retry', '10', '--retry-all-errors', '--retry-delay', '30',
        '--connect-timeout', '30', '--silent', '--show-error',
        '-C', '-', '-o', str(partial), url
    ], check=True)

    # Verify the completed download before renaming
    if md5sum(partial) != expected_md5:
        raise RuntimeError(f'Checksum mismatch: {partial}')

    partial.rename(dest)

def process_donor(row):
    """Download and validate genotype files for one donor"""
    donor = row.donor_id
    dest = outdir / row.filename
    print(f'START {donor}', flush=True)

    # Download the compressed VCF and its Tabix index
    download(row.url, dest, row.md5)

    index_url = row.url + '.tbi'
    index_path = Path(str(dest) + '.tbi')
    download(index_url, index_path, checksums[index_url])

    # Verify the internal VCF sample identifier
    samples = subprocess.check_output(
        ['bcftools', 'query', '-l', str(dest)], text=True
    ).strip().splitlines()

    if samples != [row.genotype_sample]:
        raise RuntimeError(f'{donor}: unexpected VCF samples {samples}')

    print(f'DONE {donor}', flush=True)

def safe_process(row):
    """Handle download failures without interrupting other donors"""
    try:
        process_donor(row)
        return None
    except Exception as error:
        print(f'FAILED {row.donor_id}: {error}', flush=True)
        return row.donor_id

# Download genotype files in parallel
with ThreadPoolExecutor(max_workers=WORKERS) as pool:
    results = list(pool.map(safe_process, manifest.itertuples(index=False)))

# Record failed donors
failed = [donor for donor in results if donor is not None]
Path('logs/failed_genotype_donors.txt').write_text(
    ''.join(f'{donor}\n' for donor in failed)
)

# Report download statistics
print(f'Successful donors: {len(manifest) - len(failed)}')
print(f'Failed donors: {len(failed)}')

if failed:
    print('Failed donors:', ', '.join(failed))
    raise SystemExit(1)

print('All genotype downloads completed')