"""Shared helpers. Run all numbered scripts from the project root."""
import csv, gzip, re, sys
from pathlib import Path
import pandas as pd
import numpy as np
import yaml
C = yaml.safe_load(open('config.yml'))
Q = C['qc']
for d in ('data','reference','intermediate','results/qc','results/models','results/figures','logs'):
    Path(d).mkdir(parents=True, exist_ok=True)

def read(path, **kw):
    return pd.read_csv(path, sep='\t', **kw)

def write(df, path):
    # Atomic write prevents a failed process from leaving a seemingly complete output.
    p = Path(path); p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name(p.name + '.tmp'); df.to_csv(t, sep='\t', index=False); t.replace(p)

def require_columns(df, names, label):
    missing = set(names) - set(df.columns)
    if missing: raise ValueError(f'{label}: missing {missing}; observed {list(df.columns)}')

def unique(df, cols, label):
    if df.duplicated(cols).any(): raise ValueError(f'{label}: duplicate keys {cols}')

def chrom(x): return re.sub(r'^chr', '', str(x), flags=re.I)

def variant(x):
    # Published Cuomo format: chr_position_ref_alt. Never flip alleles to force a match.
    m = re.fullmatch(r'(?:chr)?([0-9]+|X|Y|MT|M)_(\d+)_([ACGT])_([ACGT])', str(x), re.I)
    if not m: return None
    a,p,r,t=m.groups(); return f'{a.upper()}_{int(p)}_{r.upper()}_{t.upper()}'

def autosome(x): return x in {str(i) for i in range(1,23)}

def open_text(p): return gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)

def stop(msg): raise SystemExit(msg)
