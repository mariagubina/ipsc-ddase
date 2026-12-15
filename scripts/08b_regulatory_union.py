"""Construct pooled epigenomic annotations and intersect them with promoters"""

from common import *
import subprocess

promoter_path = 'intermediate/promoters.bed'
atac_path = 'intermediate/atac_numeric.bed'
chip_dir = Path(config['chipseq_processed_dir'])
output_dir = Path('intermediate/v3')
output_dir.mkdir(parents=True, exist_ok=True)

marks = config['chipseq_marks']
hours = config['chipseq_hours']

def read_bed(path):
    """Read and standardize genomic intervals"""
    peaks = pd.read_csv(path, sep='\t', header=None, usecols=[0, 1, 2])
    peaks.columns = ['chrom', 'start', 'end']
    peaks['chrom'] = peaks.chrom.map(normalize_chromosome)
    peaks = peaks[peaks.chrom.map(is_autosome)].copy()

    if (peaks.start < 0).any() or (peaks.end <= peaks.start).any():
        stop(f'Invalid BED coordinates: {path}')

    return peaks

def merge_peaks(peaks, name):
    """Merge overlapping and adjacent genomic intervals"""
    input_path = output_dir / f'{name}_unmerged.bed'
    sorted_path = output_dir / f'{name}_sorted.bed'
    merged_path = output_dir / f'{name}.bed'

    peaks.to_csv(input_path, sep='\t', header=False, index=False)

    with open(sorted_path, 'w') as f:
        subprocess.run(
            ['bedtools', 'sort', '-i', str(input_path)],
            stdout=f, check=True
        )

    with open(merged_path, 'w') as f:
        subprocess.run(
            ['bedtools', 'merge', '-i', str(sorted_path)],
            stdout=f, check=True
        )

    input_path.unlink()
    sorted_path.unlink()

    return merged_path

def intersect_promoters(peak_path, name):
    """Extract epigenomically supported promoter intervals"""
    path = output_dir / f'promoters_{name}.bed'

    with open(path, 'w') as f:
        subprocess.run([
            'bedtools', 'intersect',
            '-a', promoter_path,
            '-b', str(peak_path)
        ], stdout=f, check=True)

    return path

def summarize_bed(path, name):
    """Summarize promoter-associated intervals"""
    regions = pd.read_csv(path, sep='\t', header=None)
    regions.columns = ['chrom', 'start', 'end', 'gene_id']

    return {
        'annotation': name,
        'n_intervals': len(regions),
        'n_genes': regions.gene_id.nunique(),
        'total_bp': (regions.end - regions.start).sum()
    }

# Load consolidated ATAC-seq peaks
peak_sets = {'ATAC': read_bed(atac_path)}

# Pool ChIP-seq peaks across differentiation time points
for mark in marks:
    peak_sets[mark] = pd.concat([
        read_bed(chip_dir / f'{mark}_h{hour}.bed')
        for hour in hours
    ], ignore_index=True)

# Construct combined epigenomic annotations
peak_sets['ChIP_union'] = pd.concat(
    [peak_sets[mark] for mark in marks], ignore_index=True
)

peak_sets['ATAC_ChIP_union'] = pd.concat(
    [peak_sets['ATAC'], peak_sets['ChIP_union']], ignore_index=True
)

# Merge peaks and intersect with promoters
summary = []

for name, peaks in peak_sets.items():
    print(f'Constructing regulatory regions: {name}', flush=True)

    merged_path = merge_peaks(peaks, name)
    promoter_bed = intersect_promoters(merged_path, name)
    summary.append(summarize_bed(promoter_bed, name))

# Retain the full-union annotation for compatibility
final_regions = output_dir / 'promoters_ATAC_ChIP_union.bed'
final_path = output_dir / 'accessible_promoters.bed'
final_path.write_bytes(final_regions.read_bytes())

# Save promoter annotation statistics
qc_table = pd.DataFrame(summary)
qc_table['total_Mb'] = qc_table.total_bp / 1e6

write_tsv(qc_table, 'results/qc/regulatory_regions_v3.tsv')

print('\n=== Regulatory region summary ===')
print(qc_table.to_string(
    index=False,
    formatters={'total_Mb': '{:.2f}'.format}
))

# === Regulatory region summary ===
#      annotation  n_intervals  n_genes  total_bp total_Mb
#            ATAC        23661    20182  15219073    15.22
#         H3K27ac        21182    18385  17709688    17.71
#         H3K4me3        15753    15247  15177187    15.18
#      ChIP_union        21264    19145  20424131    20.42
# ATAC_ChIP_union        25711    21833  23344949    23.34