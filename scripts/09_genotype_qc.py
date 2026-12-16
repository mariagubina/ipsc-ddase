"""Extract high-quality phased heterozygous SNPs from HipSci genotypes"""

from common import *
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor, as_completed
from types import SimpleNamespace
import pysam
import argparse
import shutil
import subprocess
import multiprocessing as mp
import tempfile
import json
import time

# Command-line parameters
parser = argparse.ArgumentParser()
parser.add_argument('--workers', type=int, default=4)
parser.add_argument('--limit', type=int, default=0)
parser.add_argument('--force', action='store_true')
args = parser.parse_args()

if args.workers < 1 or args.limit < 0:
    parser.error('Invalid workers or limit')

regulatory_path = Path('intermediate/regulatory/Promoter_temporal.bed')
ase_path = Path('intermediate/ase_pb.tsv')
output_dir = Path('intermediate/regulatory')
qc_dir = Path('results/qc/regulatory')
cache_dir = output_dir / 'genotype_by_donor'

for directory in (output_dir, qc_dir, cache_dir):
    directory.mkdir(parents=True, exist_ok=True)

# Load validated genotype manifest
manifest = read_tsv(config['genotype_manifest'], dtype=str).fillna('')
require_columns(manifest, [
    'donor_id', 'vcf', 'vcf_sample',
    'phase_mode', 'quality_field', 'genome'
], 'genotype manifest')
require_unique(manifest, ['donor_id'], 'genotype manifest')

# Collect distinct ASE variants for each donor
ase = read_tsv(ase_path, usecols=['donor_id', 'variant_id'], dtype=str)
by_donor = ase.groupby('donor_id').variant_id.apply(set).to_dict()
del ase

if not set(by_donor).issubset(manifest.donor_id):
    stop('Some ASE donors are missing from the genotype manifest')

def merge_intervals(intervals):
    """Merge overlapping and adjacent genomic intervals"""
    merged = []

    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])

    return merged

# Merge regulatory intervals for efficient coordinate queries
bed = pd.read_csv(
    regulatory_path, sep='\t', header=None,
    usecols=[0, 1, 2], dtype={0: str}
)

intervals = {}

for chromosome, subset in bed.groupby(0):
    merged = merge_intervals(zip(subset[1], subset[2]))
    intervals[chromosome] = (
        [start for start, end in merged],
        [end for start, end in merged]
    )

def is_regulatory(chromosome, position):
    """Test whether a SNP falls within a regulatory interval"""
    if chromosome not in intervals:
        return False

    starts, ends = intervals[chromosome]
    index = bisect_right(starts, position - 1) - 1
    return index >= 0 and position - 1 < ends[index]

GENOTYPE_COLUMNS = [
    'donor_id', 'variant_id', 'chrom', 'pos',
    'ref', 'alt', 'rsid', 'gt', 'phase_block',
    'quality', 'is_reg', 'is_report'
]

AUDIT_COLUMNS = [
    'donor_id', 'ase_variants', 'matched_variants',
    'matched_het', 'phased_het_qc', 'concordance',
    'het_fraction', 'qc_fraction', 'regulatory_het', 'pass'
]

def donor_signature(donor):
    """Identify inputs and settings associated with a donor checkpoint"""
    paths = [
        Path(donor.vcf),
        Path(donor.vcf + '.tbi'),
        ase_path,
        regulatory_path,
        Path(__file__),
        Path('scripts/common.py')
    ]

    return {
        'manifest': vars(donor),
        'qc': qc,
        'files': {
            str(path): [path.stat().st_size, path.stat().st_mtime_ns]
            for path in paths
        }
    }

def make_query_regions(donor_id, output):
    """Construct indexed query regions for regulatory and ASE SNPs"""
    regions = {
        chromosome: list(zip(starts, ends))
        for chromosome, (starts, ends) in intervals.items()
    }

    # Include every observed ASE SNP for genotype concordance assessment
    for variant_id in by_donor[donor_id]:
        chromosome, position, ref, alt = variant_id.split('_')
        position = int(position)

        if is_autosome(chromosome):
            regions.setdefault(chromosome, []).append((position - 1, position))

    # Merge intervals to avoid redundant VCF queries
    with open(output, 'w') as f:
        for chromosome in sorted(regions, key=int):
            for start, end in merge_intervals(regions[chromosome]):
                f.write(f'{chromosome}\t{start}\t{end}\n')

def process_donor(donor):
    """Extract and validate phased heterozygous SNPs for one donor"""
    donor_id = donor.donor_id

    # Validate genotype provenance and phase information
    if donor.genome != config['genome']:
        raise ValueError(f'{donor_id}: incompatible genome build')
    if donor.phase_mode not in ('chromosome', 'PS'):
        raise ValueError(f'{donor_id}: unsupported phase mode')
    if donor.quality_field != 'INFO:IMP2':
        raise ValueError(f'{donor_id}: unsupported imputation quality field')

    donor_dir = cache_dir / donor_id
    donor_dir.mkdir(parents=True, exist_ok=True)

    genotype_file = donor_dir / 'genotypes.tsv'
    audit_file = donor_dir / 'qc.tsv'
    marker = donor_dir / 'complete.json'
    signature = donor_signature(donor)

    # Reuse completed results only when inputs and settings are unchanged
    if not args.force and marker.exists():
        try:
            cached_signature = json.loads(marker.read_text())
        except (ValueError, OSError):
            cached_signature = None

        if (
            cached_signature == signature
            and genotype_file.is_file()
            and audit_file.is_file()
        ):
            print(f'{donor_id}: already completed', flush=True)
            return donor_id

    marker.unlink(missing_ok=True)

    rows = []
    reporter_variants = by_donor[donor_id]
    matched = set()
    heterozygous = set()
    passed_qc = set()
    n_regulatory = 0

    # Match thresholds to the precision of VCF floating-point values
    min_gp = float(np.float32(qc['min_het_gp']))
    min_info = float(np.float32(qc['min_imputation_info']))

    # Extract relevant VCF records into a temporary BCF file
    with tempfile.TemporaryDirectory(prefix='extract_', dir=donor_dir) as temporary:
        region_file = Path(temporary) / 'regions.bed'
        subset_file = Path(temporary) / 'subset.bcf'

        make_query_regions(donor_id, region_file)

        subprocess.run([
            'bcftools', 'view',
            '-R', str(region_file),
            '--regions-overlap', '0',
            '-Ob', '-o', str(subset_file),
            donor.vcf
        ], check=True)

        # Keep the temporary BCF available until reading is complete
        with pysam.VariantFile(str(subset_file)) as vcf:
            if donor.vcf_sample not in vcf.header.samples:
                raise ValueError(f'{donor_id}: VCF sample not found')
            if 'GP' not in vcf.header.formats:
                raise ValueError(f'{donor_id}: GP field missing')
            if 'IMP2' not in vcf.header.info:
                raise ValueError(f'{donor_id}: IMP2 field missing')
            if donor.phase_mode == 'PS' and 'PS' not in vcf.header.formats:
                raise ValueError(f'{donor_id}: PS field missing')

            for record in vcf:
                chromosome = normalize_chromosome(record.chrom)

                # Retain autosomal biallelic SNPs
                if (
                    not is_autosome(chromosome)
                    or len(record.ref) != 1
                    or not record.alts
                    or len(record.alts) != 1
                    or len(record.alts[0]) != 1
                    or any(allele not in 'ACGT'
                           for allele in (record.ref, record.alts[0]))
                ):
                    continue

                ref, alt = record.ref, record.alts[0]
                variant_id = f'{chromosome}_{record.pos}_{ref}_{alt}'

                is_report = variant_id in reporter_variants
                is_reg = is_regulatory(chromosome, record.pos)

                if not (is_report or is_reg):
                    continue

                sample = record.samples[donor.vcf_sample]
                gt = sample.get('GT')

                # Assess coordinate and allele concordance before genotype QC
                if is_report:
                    matched.add(variant_id)

                # Retain heterozygous genotypes
                if gt not in ((0, 1), (1, 0)):
                    continue

                if is_report:
                    heterozygous.add(variant_id)

                # Require phased genotypes without failing VCF filters
                if not sample.phased or any(
                    value != 'PASS' for value in record.filter.keys()
                ):
                    continue

                # Require sufficient posterior heterozygous genotype probability
                gp = sample.get('GP')

                if gp is None or len(gp) != 3:
                    continue

                gp_het = gp[1]

                if gp_het is None or not np.isfinite(gp_het) or gp_het < min_gp:
                    continue

                # IMP2 contains allele frequency, INFO score and certainty
                imp = record.info.get('IMP2')

                if imp is None or len(imp) != 3:
                    continue

                quality = imp[1]

                if quality is None or not np.isfinite(quality) or quality < min_info:
                    continue

                # Identify the phase block containing the SNP
                ps = sample.get('PS') if 'PS' in vcf.header.formats else None

                if donor.phase_mode == 'PS' and ps is None:
                    continue

                phase_block = (
                    f'{chromosome}:GLOBAL'
                    if donor.phase_mode == 'chromosome'
                    else f'{chromosome}:{ps}'
                )

                rows.append([
                    donor_id, variant_id, chromosome, record.pos,
                    ref, alt, record.id or '.', f'{gt[0]}|{gt[1]}',
                    phase_block, quality, is_reg, is_report
                ])

                n_regulatory += is_reg

                if is_report:
                    passed_qc.add(variant_id)

    # Calculate donor-level genotype concordance and QC retention
    concordance = len(matched) / len(reporter_variants)
    het_fraction = len(heterozygous) / len(matched) if matched else 0
    qc_fraction = len(passed_qc) / len(heterozygous) if heterozygous else 0

    passed = (
        concordance >= qc['min_genotype_concordance']
        and len(passed_qc) > 0
    )

    genotypes = pd.DataFrame(rows, columns=GENOTYPE_COLUMNS)
    require_unique(genotypes, ['donor_id', 'variant_id'], 'donor genotypes')

    audit = pd.DataFrame([[
        donor_id, len(reporter_variants), len(matched),
        len(heterozygous), len(passed_qc), concordance,
        het_fraction, qc_fraction, n_regulatory, passed
    ]], columns=AUDIT_COLUMNS)

    write_tsv(genotypes, genotype_file)
    write_tsv(audit, audit_file)

    # Mark the checkpoint complete only after both tables have been saved
    temporary_marker = marker.with_suffix('.tmp')
    temporary_marker.write_text(json.dumps(signature))
    temporary_marker.replace(marker)

    print(
        f'{donor_id}: concordance={concordance:.2%}, '
        f'heterozygosity={het_fraction:.2%}, '
        f'QC retention={qc_fraction:.2%}, '
        f'regulatory SNPs={n_regulatory:,}, pass={passed}',
        flush=True
    )

    return donor_id

def main():
    """Process donors in parallel and combine completed genotype tables"""
    started = time.monotonic()

    tasks = [
        SimpleNamespace(**row)
        for row in manifest.to_dict('records')
        if row['donor_id'] in by_donor
    ]

    if args.limit:
        tasks = tasks[:args.limit]

    if not tasks:
        stop('No donors available for genotype QC')

    print(f'Processing {len(tasks)} donors with {args.workers} workers', flush=True)

    completed = 0
    failed = []

    with ProcessPoolExecutor(
        max_workers=args.workers,
        mp_context=mp.get_context('fork')
    ) as pool:
        futures = {
            pool.submit(process_donor, donor): donor.donor_id
            for donor in tasks
        }

        for future in as_completed(futures):
            donor_id = futures[future]

            try:
                future.result()
            except Exception as error:
                failed.append(donor_id)
                print(f'{donor_id}: FAILED — {error}', flush=True)

            completed += 1
            print(f'[{completed}/{len(tasks)}] {donor_id}', flush=True)

    # Do not publish incomplete combined results
    if failed:
        stop(f'Failed donors: {", ".join(sorted(failed))}')

    audit = pd.concat([
        read_tsv(cache_dir / donor.donor_id / 'qc.tsv')
        for donor in tasks
    ], ignore_index=True)

    # Keep pilot results separate from the complete analysis
    if args.limit:
        write_tsv(audit, qc_dir / 'genotype_overlap_pilot.tsv')
        print(audit.to_string(index=False))
        return

    write_tsv(audit, qc_dir / 'genotype_overlap.tsv')

    passing = set(audit.loc[audit['pass'], 'donor_id'])

    if not passing:
        stop('No genotype donors passed QC')

    # Stream donor-level genotype tables without loading the complete dataset
    output = output_dir / 'phased_hets.tsv'
    temporary = output.with_suffix('.tsv.tmp')

    with open(temporary, 'w') as out:
        out.write('\t'.join(GENOTYPE_COLUMNS) + '\n')

        for donor in tasks:
            if donor.donor_id not in passing:
                continue

            path = cache_dir / donor.donor_id / 'genotypes.tsv'

            with open(path) as src:
                header = next(src).rstrip('\n').split('\t')

                if header != GENOTYPE_COLUMNS:
                    raise ValueError(f'Unexpected header: {path}')

                shutil.copyfileobj(src, out)

    temporary.replace(output)

    # Report donor-level QC statistics
    print('\n=== Genotype QC summary ===')
    print(f'Passing donors: {len(passing)}/{len(tasks)}')

    columns = ['concordance', 'het_fraction', 'qc_fraction']
    print('\nDonor-level concordance and retention (%):')
    print((100 * audit[columns]).describe().round(2).to_string())

    print('\nPhased promoter heterozygous SNPs per donor:')
    print(audit.regulatory_het.describe().round(1).to_string())

    print(f'\nTotal runtime: {(time.monotonic() - started) / 60:.2f} minutes')

if __name__ == '__main__':
    main()

# Phased promoter heterozygous SNPs per donor
# count      90.0
# mean     6377.1
# std       130.1
# min      5973.0
# 25%      6301.0
# 50%      6373.0
# 75%      6475.2
# max      6641.0