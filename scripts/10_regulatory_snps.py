"""Assign candidate regulatory SNPs and exonic reporter SNPs to genes"""

from common import *
from io import StringIO
import subprocess
import tempfile

input_dir = Path('intermediate/regulatory')
qc_dir = Path('results/qc/regulatory')

# Load high-quality phased heterozygous SNPs and gene annotation
genotypes = read_tsv(
    input_dir / 'phased_hets.tsv',
    dtype={'chrom': str, 'donor_id': str}
)
genes = read_tsv('intermediate/genes.tsv')

require_columns(genotypes, [
    'donor_id', 'variant_id', 'chrom', 'pos',
    'ref', 'alt', 'rsid', 'is_reg', 'is_report'
], 'genotypes')
require_columns(genes, ['gene_id', 'symbol', 'biotype'], 'genes')

require_unique(genotypes, ['donor_id', 'variant_id'], 'genotypes')
require_unique(genes, ['gene_id'], 'genes')

def map_snps_to_genes(snps, annotation):
    """Identify unique SNP-gene pairs using genomic interval overlaps"""
    variants = snps[['chrom', 'pos', 'variant_id']].drop_duplicates().copy()
    require_unique(variants, ['variant_id'], 'query variants')

    # Convert 1-based SNP coordinates to BED format
    variants.insert(1, 'start', variants.pos - 1)

    with tempfile.TemporaryDirectory() as temporary:
        query = Path(temporary) / 'variants.bed'
        variants.to_csv(query, sep='\t', index=False, header=False)

        result = subprocess.run([
            'bedtools', 'intersect',
            '-a', str(query),
            '-b', str(annotation),
            '-wa', '-wb'
        ], capture_output=True, text=True, check=True)

    if not result.stdout:
        stop(f'No SNP overlaps with {annotation}')

    mapping = pd.read_csv(
        StringIO(result.stdout),
        sep='\t', header=None, usecols=[3, 7]
    )
    mapping.columns = ['variant_id', 'gene_id']

    # Remove repeated overlaps with exons of the same gene
    return mapping.drop_duplicates().reset_index(drop=True)

# Separate promoter and ASE SNPs
promoter_snps = genotypes[genotypes.is_reg]
ase_snps = genotypes[genotypes.is_report]

# Assign promoter SNPs to epigenomically supported target promoters
regulatory_map = map_snps_to_genes(
    promoter_snps, input_dir / 'Promoter_temporal.bed'
)

if not regulatory_map.gene_id.isin(genes.gene_id).all():
    stop('Unknown gene IDs in promoter annotation')

write_tsv(regulatory_map, input_dir / 'reg_map.tsv')

# Assign ASE SNPs to exons across all annotated gene biotypes
exonic_map = map_snps_to_genes(
    ase_snps, 'intermediate/exons_all.bed'
)

# Exclude SNPs overlapping exons of multiple distinct genes
ambiguous = exonic_map.variant_id.duplicated(keep=False)
ambiguous_snps = exonic_map.loc[ambiguous, 'variant_id'].nunique()

unambiguous_map = exonic_map.loc[~ambiguous].copy()

# Retain reporters assigned to eligible target genes
reporter_map = unambiguous_map[
    unambiguous_map.gene_id.isin(genes.gene_id)
].copy()

require_unique(reporter_map, ['variant_id'], 'reporter map')

if reporter_map.empty:
    stop('No unambiguous exonic reporters assigned to target genes')

write_tsv(reporter_map, input_dir / 'reporter_map.tsv')

# Count heterozygous donors for each candidate regulatory SNP
regulatory_snps = promoter_snps.groupby('variant_id').agg(
    n_het=('donor_id', 'nunique'),
    rsid=('rsid', 'first'),
    chrom=('chrom', 'first'),
    pos=('pos', 'first'),
    ref=('ref', 'first'),
    alt=('alt', 'first')
).reset_index()

# Require sufficient heterozygous donors for subsequent association tests
regulatory_snps = regulatory_snps[
    regulatory_snps.n_het >= qc['min_het_donors']
].copy()

regulatory_snps = regulatory_snps.merge(
    regulatory_map, on='variant_id', validate='one_to_many'
).merge(
    genes[['gene_id', 'symbol']],
    on='gene_id', validate='many_to_one'
)

require_unique(
    regulatory_snps, ['variant_id', 'gene_id'],
    'regulatory SNP-gene pairs'
)

if regulatory_snps.empty:
    stop('No promoter SNPs meet the heterozygous donor threshold')

write_tsv(regulatory_snps, input_dir / 'regulatory_snps.tsv')

# Export distinct candidate regulatory SNPs in VCF format
vcf = regulatory_snps.drop_duplicates('variant_id').copy()
vcf['chrom_number'] = vcf.chrom.astype(int)
vcf = vcf.sort_values(['chrom_number', 'pos', 'ref', 'alt'])

with open(input_dir / 'regulatory_snps.vcf', 'w') as f:
    f.write('##fileformat=VCFv4.2\n')
    f.write(f"##reference={config['genome']}\n")

    for chromosome in range(1, 23):
        f.write(f'##contig=<ID=chr{chromosome}>\n')

    f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')

    for row in vcf.itertuples(index=False):
        f.write(
            f'chr{row.chrom}\t{row.pos}\t{row.variant_id}\t'
            f'{row.ref}\t{row.alt}\t.\tPASS\t.\n'
        )

# Summarize SNP selection and reporter ambiguity filtering
summary = pd.DataFrame([
    ('Phased promoter SNPs', promoter_snps.variant_id.nunique()),
    ('Promoter SNP-gene pairs', len(regulatory_map)),
    ('Phased ASE SNPs', ase_snps.variant_id.nunique()),
    ('Exonic ASE SNPs', exonic_map.variant_id.nunique()),
    ('Ambiguous exonic SNPs', ambiguous_snps),
    ('Unambiguous exonic SNPs', len(unambiguous_map)),
    ('Eligible reporter SNPs', len(reporter_map)),
    ('Genes with eligible reporters', reporter_map.gene_id.nunique()),
    ('Candidate regulatory SNPs', regulatory_snps.variant_id.nunique()),
    ('Candidate regulatory SNP-gene pairs', len(regulatory_snps)),
    ('Candidate target genes', regulatory_snps.gene_id.nunique())
], columns=['metric', 'count'])

write_tsv(summary, qc_dir / 'snp_mapping.tsv')

# Summarize candidate regulatory SNPs by target gene biotype
regulatory_biotypes = regulatory_snps.merge(
    genes[['gene_id', 'biotype']], on='gene_id', validate='many_to_one'
)

regulatory_summary = regulatory_biotypes.groupby('biotype').agg(
    regulatory_snps=('variant_id', 'nunique'),
    regulatory_pairs=('variant_id', 'size'),
    regulatory_genes=('gene_id', 'nunique')
)

# Summarize eligible reporters by target gene biotype
reporter_biotypes = reporter_map.merge(
    genes[['gene_id', 'biotype']], on='gene_id', validate='many_to_one'
)

reporter_summary = reporter_biotypes.groupby('biotype').agg(
    reporter_snps=('variant_id', 'nunique'),
    reporter_genes=('gene_id', 'nunique')
)

biotype_summary = regulatory_summary.join(
    reporter_summary, how='outer'
).fillna(0).astype(int).reset_index()

write_tsv(biotype_summary, qc_dir / 'snp_mapping_biotypes.tsv')

# Report SNP annotation statistics
print('\n=== SNP mapping summary ===')
print(summary.to_string(index=False))

print('\n=== SNP mapping by gene biotype ===')
print(biotype_summary.to_string(index=False))

print('\nHeterozygous donors per candidate regulatory SNP:')
print(vcf.n_het.describe().round(2).to_string())

# === SNP mapping summary ===
#                              metric  count
#                Phased promoter SNPs  32526
#             Promoter SNP-gene pairs  36884
#                     Phased ASE SNPs 194262
#                     Exonic ASE SNPs  78436
#               Ambiguous exonic SNPs   4103
#             Unambiguous exonic SNPs  74333
#              Eligible reporter SNPs  71556
#       Genes with eligible reporters  13044
#           Candidate regulatory SNPs  15763
# Candidate regulatory SNP-gene pairs  17936
#              Candidate target genes   8130

# === SNP mapping by gene biotype ===
#        biotype  regulatory_snps  regulatory_pairs  regulatory_genes  reporter_snps  reporter_genes
#      antisense             2291              2304               943           1664             658
#        lincRNA             1411              1449               603           2054             661
# protein_coding            12940             14183              6584          67838           11725

# Heterozygous donors per candidate regulatory SNP:
# count    15763.00
# mean        31.32
# std          9.88
# min         15.00
# 25%         23.00
# 50%         31.00
# 75%         39.00
# max         59.00