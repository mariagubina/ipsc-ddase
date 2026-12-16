"""Aggregate phase-consistent allelic read counts and orient ASE to promoter SNPs"""

from common import *
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('--donors', nargs='+', default=None)
args = parser.parse_args()

pilot = args.donors is not None
suffix = '_pilot' if pilot else ''

input_dir = Path('intermediate/regulatory')
qc_dir = Path('results/qc/regulatory')

min_depth = qc['min_depth']
min_cells = qc['min_covering_cells']
min_donors = 1 if pilot else qc['min_het_donors']
min_timepoints = qc['min_timepoints']

# Load phased genotypes, ASE counts and SNP-gene annotations
genotypes = read_tsv(
    input_dir / 'phased_hets.tsv',
    usecols=[
        'donor_id', 'variant_id', 'gt',
        'phase_block', 'is_reg', 'is_report'
    ],
    dtype={'donor_id': str}
)

ase = read_tsv('intermediate/ase_pb.tsv', dtype={'donor_id': str})
regulatory = read_tsv(input_dir / 'regulatory_snps.tsv')
reporters = read_tsv(input_dir / 'reporter_map.tsv')
genes = read_tsv('intermediate/genes.tsv')

# Optionally restrict processing to selected donors
if pilot:
    missing = set(args.donors) - (
        set(genotypes.donor_id) & set(ase.donor_id)
    )

    if missing:
        stop(f'Donors missing from input data: {sorted(missing)}')

    genotypes = genotypes[genotypes.donor_id.isin(args.donors)]
    ase = ase[ase.donor_id.isin(args.donors)]

require_unique(genotypes, ['donor_id', 'variant_id'], 'genotypes')
require_unique(ase, ['donor_id', 'variant_id', 'day'], 'ASE pseudobulk')
require_unique(regulatory, ['variant_id', 'gene_id'], 'regulatory SNP-gene pairs')
require_unique(reporters, ['variant_id'], 'reporter map')
require_unique(genes, ['gene_id'], 'gene annotation')

# Select phased candidate regulatory SNPs and assign target genes
regulatory_hets = genotypes[
    genotypes.is_reg & genotypes.phase_block.notna()
].merge(
    regulatory[['variant_id', 'gene_id']],
    on='variant_id'
)

regulatory_hets = regulatory_hets.rename(
    columns={'variant_id': 'rsnp', 'gt': 'rgt'}
)[['donor_id', 'rsnp', 'gene_id', 'rgt', 'phase_block']]

require_unique(
    regulatory_hets, ['donor_id', 'rsnp', 'gene_id'],
    'regulatory heterozygotes'
)

# Select phased exonic reporter SNPs and attach allelic read counts
reporter_hets = genotypes[
    genotypes.is_report & genotypes.phase_block.notna()
].merge(
    reporters[['variant_id', 'gene_id']],
    on='variant_id', validate='many_to_one'
)

reporter_hets = reporter_hets[[
    'donor_id', 'variant_id', 'gene_id', 'gt', 'phase_block'
]]

reporter_ase = reporter_hets.merge(
    ase, on=['donor_id', 'variant_id'], validate='one_to_many'
)

reporter_ase = reporter_ase[reporter_ase.total_reads > 0].copy()

require_unique(
    reporter_ase, ['donor_id', 'gene_id', 'variant_id', 'day'],
    'reporter ASE observations'
)

if not reporter_ase['gt'].isin(['0|1', '1|0']).all():
    stop('Unexpected reporter genotypes')

assert (reporter_ase.alt_reads >= 0).all()
assert (reporter_ase.ref_reads >= 0).all()
assert (
    reporter_ase.alt_reads + reporter_ase.ref_reads
    == reporter_ase.total_reads
).all()

n_reporter_observations = len(reporter_ase)

del genotypes, ase, reporter_hets

# Orient reporter counts relative to the two phased chromosomes
reporter_ase['chrB_reads'] = np.where(
    reporter_ase['gt'] == '0|1',
    reporter_ase.alt_reads,
    reporter_ase.ref_reads
)

reporter_ase['chrA_reads'] = (
    reporter_ase.total_reads - reporter_ase.chrB_reads
)

# Aggregate allelic counts within each gene and phase block
# The maximum number of covering cells provides a conservative lower bound
haplotype_counts = reporter_ase.groupby([
    'donor_id', 'gene_id', 'phase_block', 'day', 'sample_id'
], sort=False).agg(
    chrA_reads=('chrA_reads', 'sum'),
    chrB_reads=('chrB_reads', 'sum'),
    total_reads=('total_reads', 'sum'),
    n_reporter_snps=('variant_id', 'nunique'),
    n_covering_cells_lower_bound=('n_covering_cells', 'max')
).reset_index()

n_haplotype_observations = len(haplotype_counts)

del reporter_ase

# Match regulatory SNPs and reporter counts within the same phase block
oriented_ase = regulatory_hets.merge(
    haplotype_counts,
    on=['donor_id', 'gene_id', 'phase_block']
)

if oriented_ase.empty:
    stop('No phase-consistent regulatory-reporter pairs')

if not oriented_ase.rgt.isin(['0|1', '1|0']).all():
    stop('Unexpected regulatory genotypes')

del regulatory_hets, haplotype_counts

# Orient aggregated counts relative to regulatory REF and ALT alleles
oriented_ase['alt_hap_reads'] = np.where(
    oriented_ase.rgt == '0|1',
    oriented_ase.chrB_reads,
    oriented_ase.chrA_reads
)

oriented_ase['ref_hap_reads'] = (
    oriented_ase.total_reads - oriented_ase.alt_hap_reads
)

assert (oriented_ase.alt_hap_reads >= 0).all()
assert (oriented_ase.ref_hap_reads >= 0).all()
assert (
    oriented_ase.alt_hap_reads + oriented_ase.ref_hap_reads
    == oriented_ase.total_reads
).all()

trajectory_keys = ['donor_id', 'rsnp', 'gene_id']
pair_keys = ['rsnp', 'gene_id']

require_unique(
    oriented_ase, trajectory_keys + ['day'],
    'oriented ASE observations'
)

n_oriented_observations = len(oriented_ase)

# Require sufficient aggregated allelic coverage and covering cells
oriented_ase = oriented_ase[
    (oriented_ase.total_reads >= min_depth)
    & (oriented_ase.n_covering_cells_lower_bound >= min_cells)
].copy()

n_coverage_observations = len(oriented_ase)

# Require baseline observations and at least one follow-up time point
trajectories = oriented_ase.groupby(trajectory_keys).agg(
    n_days=('day', 'nunique'),
    baseline=('day', lambda days: 0 in set(days))
).reset_index()

trajectories = trajectories[
    trajectories.baseline
    & (trajectories.n_days >= min_timepoints)
]

oriented_ase = oriented_ase.merge(
    trajectories[trajectory_keys],
    on=trajectory_keys, validate='many_to_one'
)

n_paired_observations = len(oriented_ase)

# Count informative donors for every candidate SNP-gene pair
informative_donors = oriented_ase.groupby(pair_keys).donor_id.nunique()
informative_donors = informative_donors.rename('n_donors').reset_index()

candidate_pairs = regulatory[['variant_id', 'gene_id']].rename(
    columns={'variant_id': 'rsnp'}
)

informative_donors = candidate_pairs.merge(
    informative_donors, on=pair_keys, how='left',
    validate='one_to_one'
)

informative_donors['n_donors'] = (
    informative_donors.n_donors.fillna(0).astype(int)
)

write_tsv(
    informative_donors,
    qc_dir / f'informative_donors_all_snps{suffix}.tsv'
)

# Retain SNP-gene pairs with sufficient informative donors
informative_pairs = informative_donors[
    informative_donors.n_donors >= min_donors
].copy()

oriented_ase = oriented_ase.merge(
    informative_pairs, on=pair_keys, validate='many_to_one'
)

if oriented_ase.empty:
    stop('No SNP-gene pairs meet the informative donor threshold')

# Calculate allelic fraction and log2 allelic ratio
oriented_ase['allelic_fraction'] = (
    oriented_ase.alt_hap_reads / oriented_ase.total_reads
)

oriented_ase['log2_ase'] = np.log2(
    (oriented_ase.alt_hap_reads + 0.5)
    / (oriented_ase.ref_hap_reads + 0.5)
)

# Calculate changes in allelic imbalance relative to baseline
baseline = oriented_ase.loc[
    oriented_ase.day == 0,
    trajectory_keys + ['log2_ase']
].rename(columns={'log2_ase': 'baseline_ase'})

oriented_ase = oriented_ase.merge(
    baseline, on=trajectory_keys, validate='many_to_one'
)

oriented_ase['dASE'] = (
    oriented_ase.log2_ase - oriented_ase.baseline_ase
)

# Validate final longitudinal ASE observations
require_unique(
    oriented_ase, trajectory_keys + ['day'],
    'aggregated ASE observations'
)

assert (oriented_ase.loc[oriented_ase.day == 0, 'dASE'] == 0).all()
assert oriented_ase.allelic_fraction.between(0, 1).all()
assert np.isfinite(oriented_ase.dASE).all()

write_tsv(
    oriented_ase,
    input_dir / f'oriented_ase{suffix}.tsv'
)

write_tsv(
    informative_pairs,
    input_dir / f'informative_pairs{suffix}.tsv'
)

# Export informative regulatory SNPs for motif analysis
informative_snps = set(informative_pairs.rsnp)

if not pilot:
    vcf_output = input_dir / 'informative_snps.vcf'
    temporary_vcf = vcf_output.with_suffix('.vcf.tmp')
    exported = set()

    with open(input_dir / 'regulatory_snps.vcf') as source, \
            open(temporary_vcf, 'w') as destination:

        for line in source:
            if line.startswith('#'):
                destination.write(line)
                continue

            variant_id = line.split('\t', 3)[2]

            if variant_id in informative_snps:
                if variant_id in exported:
                    stop(f'Duplicate VCF variant: {variant_id}')

                destination.write(line)
                exported.add(variant_id)

    if exported != informative_snps:
        stop('Mismatch between informative SNPs and exported VCF')

    temporary_vcf.replace(vcf_output)

# Summarize observation filtering
summary = pd.DataFrame([
    ('Reporter SNP observations', n_reporter_observations),
    ('Gene-phase-block observations', n_haplotype_observations),
    ('Phase-consistent oriented observations', n_oriented_observations),
    ('Observations after coverage QC', n_coverage_observations),
    ('Observations with eligible trajectories', n_paired_observations),
    ('Eligible donor-SNP-gene trajectories', len(trajectories)),
    ('Final ASE observations', len(oriented_ase)),
    ('Final donors', oriented_ase.donor_id.nunique()),
    ('Informative regulatory SNPs', oriented_ase.rsnp.nunique()),
    ('Informative target genes', oriented_ase.gene_id.nunique()),
    ('Informative SNP-gene pairs', len(informative_pairs))
], columns=['metric', 'count'])

write_tsv(summary, qc_dir / f'haplotype_aggregation{suffix}.tsv')

# Summarize retention of candidate SNP-gene pairs by gene biotype
annotated_pairs = informative_donors.merge(
    genes[['gene_id', 'biotype']],
    on='gene_id', validate='many_to_one'
)

annotated_pairs['informative'] = annotated_pairs.n_donors >= min_donors

biotype_summary = annotated_pairs.groupby('biotype').agg(
    candidate_pairs=('rsnp', 'size'),
    informative_pairs=('informative', 'sum')
)

final_pairs = annotated_pairs[annotated_pairs.informative]

final_biotypes = final_pairs.groupby('biotype').agg(
    regulatory_snps=('rsnp', 'nunique'),
    target_genes=('gene_id', 'nunique'),
    median_donors=('n_donors', 'median')
)

biotype_summary = biotype_summary.join(final_biotypes)

for column in ['regulatory_snps', 'target_genes']:
    biotype_summary[column] = biotype_summary[column].fillna(0).astype(int)

biotype_summary['retention_pct'] = (
    100 * biotype_summary.informative_pairs
    / biotype_summary.candidate_pairs
).round(2)

biotype_summary = biotype_summary.reset_index()

write_tsv(
    biotype_summary,
    qc_dir / f'haplotype_aggregation_biotypes{suffix}.tsv'
)

# Report final ASE statistics
print('\n=== Haplotype aggregation summary ===')
print(summary.to_string(index=False))

print('\n=== Informative SNP-gene pairs by biotype ===')
print(biotype_summary.to_string(index=False))

print('\n=== Final ASE observation statistics ===')
print(oriented_ase[[
    'n_reporter_snps', 'total_reads', 'n_covering_cells_lower_bound'
]].describe().round(2).to_string())

print('\nInformative donors per SNP-gene pair:')
print(informative_pairs.n_donors.describe().round(2).to_string())

print('\nObservations per day:')
print(oriented_ase.groupby('day').size().to_string())

# === Haplotype aggregation summary ===
#                                  metric   count
#               Reporter SNP observations 1923977
#           Gene-phase-block observations  945209
#  Phase-consistent oriented observations  629722
#          Observations after coverage QC  624017
# Observations with eligible trajectories  549164
#    Eligible donor-SNP-gene trajectories  158541
#                  Final ASE observations  438105
#                            Final donors      90
#             Informative regulatory SNPs    4614
#                Informative target genes    2287
#              Informative SNP-gene pairs    4799

# === Informative SNP-gene pairs by biotype ===
#        biotype  candidate_pairs  informative_pairs  regulatory_snps  target_genes  median_donors  retention_pct
#      antisense             2304                 73               73            32           25.0           3.17
#        lincRNA             1449                 62               62            30           25.0           4.28
# protein_coding            14183               4664             4494          2225           24.0          32.88

# === Final ASE observation statistics ===
#        n_reporter_snps  total_reads  n_covering_cells_lower_bound
# count        438105.00    438105.00                     438105.00
# mean              2.54       982.12                         54.04
# std               1.99      3439.69                         45.44
# min               1.00        30.00                          5.00
# 25%               1.00       124.00                         24.00
# 50%               2.00       296.00                         41.00
# 75%               3.00       766.00                         70.00
# max              36.00    227381.00                        453.00

# Informative donors per SNP-gene pair:
# count    4799.00
# mean       25.95
# std         8.48
# min        15.00
# 25%        19.00
# 50%        24.00
# 75%        32.00
# max        55.00

# Observations per day:
# day
# 0    124522
# 1    112962
# 2    104884
# 3     95737