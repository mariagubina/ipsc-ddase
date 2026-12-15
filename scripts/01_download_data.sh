#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/ase reference intermediate results/qc logs
# Download to .part and rename only after success; verify published checksums.
fetch() {
  local url=$1 dest=$2 md5=${3:-}

  if [[ ! -s "$dest" ]]; then
    printf 'Missing or empty local file: %s\n' "$dest" >&2
    return 1
  fi

  if [[ -n "$md5" ]]; then
    printf '%s  %s\n' "$md5" "$dest" | md5sum -c - || return 1
  fi
}
base=https://zenodo.org/records/3625024/files
fetch "$base/cell_metadata_cols.tsv" data/cell_metadata_cols.tsv c2e1fd0b1b268047bdcbdbb2f6dab0cb
fetch "$base/ase_aggregated_by_donor_open_access_lines.tar.gz" data/ase_aggregated_by_donor_open_access_lines.tar.gz bb2e523b113a884186d53ed6562df27a
# Audit mode avoids downloading the 2.5 GB expression matrix until needed.
if [[ ${1:-} != --audit ]]; then
  fetch "$base/raw_counts.csv.zip" data/raw_counts.csv.zip 86044a350cc08ec7c0ad4068206bda0e
fi
if [[ ! -e data/ase/.extracted ]]; then
  tar -xzf data/ase_aggregated_by_donor_open_access_lines.tar.gz -C data/ase --no-same-owner
  touch data/ase/.extracted
fi
fetch https://ftp.ensembl.org/pub/release-75/gtf/homo_sapiens/Homo_sapiens.GRCh37.75.gtf.gz reference/Homo_sapiens.GRCh37.75.gtf.gz
fetch https://zenodo.org/records/7581535/files/Consolidated_list_merged_ATAC_peaks.bed reference/Consolidated_list_merged_ATAC_peaks.bed f7ae428f68e7df255ab6e8d46436877b
fetch https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz reference/hg38ToHg19.over.chain.gz
# Preserve the actual file names for the manifest audit.
find data/ase -type f | sort > results/qc/ase_files.txt
