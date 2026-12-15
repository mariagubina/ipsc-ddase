"""Audit gene biotypes represented in expression and ASE data"""

from common import *
import subprocess
import tempfile

genes = []
exons = []

# Extract annotation records without restricting gene biotypes
with open_text(config['gtf']) as f:
    for line in f:
        if line.startswith('#'):
            continue

        chromosome, _, feature, start, end, _, strand, _, attributes = line.rstrip('\n').split('\t')
        chromosome = normalize_chromosome(chromosome)

        if not is_autosome(chromosome) or feature not in ('gene', 'exon'):
            continue

        attributes = dict(re.findall(r'(\w+) "([^"]*)";', attributes))
        gene_id = attributes.get('gene_id')
        symbol = attributes.get('gene_name', gene_id)
        biotype = attributes.get('gene_biotype', attributes.get('gene_type', 'unknown'))

        if not gene_id:
            continue

        if feature == 'gene':
            genes.append([gene_id, symbol, biotype])
        else:
            exons.append([chromosome, int(start) - 1, int(end), gene_id])

genes = pd.DataFrame(genes, columns=['gene_id', 'symbol', 'biotype'])
require_unique(genes, ['gene_id'], 'GTF genes')

exons = pd.DataFrame(exons, columns=['chrom', 'start', 'end', 'gene_id'])
exons = exons.drop_duplicates()
exons = exons[exons.gene_id.isin(genes.gene_id)]

# Identify genes represented in the expression matrix
expression = read_tsv('intermediate/pseudobulk_counts.tsv', usecols=['gene_id'])
expression_genes = set(expression.gene_id)

# Extract distinct SNPs from the ASE pseudobulk matrix
ase = read_tsv('intermediate/ase_pb.tsv', usecols=['variant_id'])
variants = ase.variant_id.drop_duplicates().reset_index(drop=True)

# Convert SNP positions to BED coordinates
snps = variants.str.split('_', expand=True)
snps.columns = ['chrom', 'position', 'ref', 'alt']
snps['position'] = snps.position.astype(int)

snp_bed = pd.DataFrame({
    'chrom': snps.chrom,
    'start': snps.position - 1,
    'end': snps.position,
    'variant_id': variants
})

# Identify overlaps between ASE SNPs and annotated exons
with tempfile.TemporaryDirectory() as directory:
    directory = Path(directory)
    snp_path = directory / 'snps.bed'
    exon_path = directory / 'exons.bed'
    overlap_path = directory / 'overlaps.tsv'

    snp_bed.to_csv(snp_path, sep='\t', header=False, index=False)
    exons.to_csv(exon_path, sep='\t', header=False, index=False)

    with open(overlap_path, 'w') as f:
        subprocess.run([
            'bedtools', 'intersect',
            '-a', str(snp_path),
            '-b', str(exon_path),
            '-wa', '-wb'
        ], stdout=f, check=True)

    overlaps = pd.read_csv(overlap_path, sep='\t', header=None, usecols=[3, 7])
    overlaps.columns = ['variant_id', 'gene_id']
    overlaps = overlaps.drop_duplicates()

# Identify genes supported by exonic ASE SNPs
ase_genes = set(overlaps.gene_id)

# Identify SNPs assigned to exactly one annotated gene
genes_per_snp = overlaps.groupby('variant_id').gene_id.nunique()
unique_snps = genes_per_snp[genes_per_snp == 1].index
unique_ase_genes = set(overlaps.loc[overlaps.variant_id.isin(unique_snps), 'gene_id'])

# Apply the existing HLA exclusion policy
if qc['exclude_hla']:
    genes = genes[~genes.symbol.str.startswith('HLA-')].copy()

# Record gene representation across datasets
genes['expression'] = genes.gene_id.isin(expression_genes)
genes['ase'] = genes.gene_id.isin(ase_genes)
genes['ase_expression'] = genes.expression & genes.ase
genes['ase_unique'] = genes.gene_id.isin(unique_ase_genes)

# Summarize gene representation by biotype
summary = genes.groupby('biotype').agg(
    annotated=('gene_id', 'size'),
    expression=('expression', 'sum'),
    ase=('ase', 'sum'),
    ase_expression=('ase_expression', 'sum'),
    ase_unique=('ase_unique', 'sum')
).reset_index()

summary = summary.sort_values('ase', ascending=False)

# Report annotation coverage
print(f'Distinct ASE SNPs: {len(variants):,}')
print(f'Exonic ASE SNPs: {overlaps.variant_id.nunique():,}')
print(f'SNPs overlapping multiple genes: {(genes_per_snp > 1).sum():,}')
print(f'Expression genes absent from retained annotation: {len(expression_genes - set(genes.gene_id)):,}')

print('\n=== Gene biotype distribution ===')
print(summary.to_string(index=False))

write_tsv(summary, 'results/qc/gene_biotype_audit.tsv')
