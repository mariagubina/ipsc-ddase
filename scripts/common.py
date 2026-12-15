"""Shared configuration and helper functions. Run all numbered scripts from the project root.
"""

import csv
import gzip
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import yaml

# Load project configuration and QC thresholds
with open('config.yml') as config_file:
    config = yaml.safe_load(config_file)

qc = config['qc']

# Create project directories
directories = ('data', 'reference', 'intermediate', 'results/qc',
               'results/models', 'results/figures', 'logs')

for directory in directories:
    Path(directory).mkdir(parents=True, exist_ok=True)

def read_tsv(path, **kwargs):
    """Read a TSV file into a pandas DataFrame."""
    return pd.read_csv(path, sep='\t', **kwargs)

def write_tsv(df, path):
    """Write a DataFrame to a TSV file using atomic replacement."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    # Write to a temporary file before replacing the final output
    temp_path = path.with_name(path.name + '.tmp')
    df.to_csv(temp_path, sep='\t', index=False)
    temp_path.replace(path)

def require_columns(df, names, label):
    """Check that all required columns are present."""
    missing = set(names) - set(df.columns)
    if missing:
        raise ValueError(f'{label}: missing {missing}; observed {list(df.columns)}')

def require_unique(df, cols, label):
    """Check that the specified columns form a unique key."""
    if df.duplicated(cols).any():
        raise ValueError(f'{label}: duplicate keys {cols}')

def normalize_chromosome(chromosome):
    """Remove the chr prefix from a chromosome name."""
    return re.sub(r'^chr', '', str(chromosome), flags=re.I)

def normalize_variant(variant_id):
    """Standardize variant IDs in Cuomo's chr_position_ref_alt format."""
    # Never flip alleles to force a match
    pattern = r'(?:chr)?([0-9]+|X|Y|MT|M)_(\d+)_([ACGT])_([ACGT])'
    match = re.fullmatch(pattern, str(variant_id), re.I)

    if not match:
        return None

    chromosome, position, ref, alt = match.groups()
    return f'{chromosome.upper()}_{int(position)}_{ref.upper()}_{alt.upper()}'

def is_autosome(chromosome):
    """Check whether a chromosome is an autosome (1–22)."""
    return chromosome in {str(i) for i in range(1, 23)}

def open_text(path):
    """Open a plain-text or gzip-compressed text file."""
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)

def stop(message):
    """Terminate script execution with an error message."""
    raise SystemExit(message)

# Temporary aliases for compatibility with scripts not yet refactored
C = config
Q = qc
read = read_tsv
write = write_tsv
unique = require_unique
chrom = normalize_chromosome
variant = normalize_variant
autosome = is_autosome