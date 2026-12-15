"""Build strand-aware promoter and exonic BED files from the Ensembl GTF"""

from common import *
import subprocess

target_biotypes = {'protein_coding', 'lincRNA', 'antisense'}
genes = []
exons = []
all_exons = []

# Extract gene and exon coordinates from the GTF annotation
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
        biotype = attributes.get('gene_biotype', attributes.get('gene_type'))

        if not gene_id:
            continue

        # Retain all annotated exons for reporter SNP ambiguity checks
        if feature == 'exon':
            all_exons.append([chromosome, int(start) - 1, int(end), gene_id])

        # Restrict candidate target genes to selected biotypes
        if biotype not in target_biotypes:
            continue

        if qc['exclude_hla'] and symbol.startswith('HLA-'):
            continue

        start, end = int(start), int(end)

        # Define one strand-aware promoter per gene
        if feature == 'gene':
            tss = start if strand == '+' else end

            if strand == '+':
                promoter_start = tss - qc['promoter_upstream']
                promoter_end = tss + qc['promoter_downstream']
            else:
                promoter_start = tss - qc['promoter_downstream']
                promoter_end = tss + qc['promoter_upstream']

            genes.append([
                chromosome, max(0, promoter_start - 1),
                promoter_end, gene_id, symbol, strand, tss, biotype
            ])
        else:
            exons.append([chromosome, start - 1, end, gene_id])

if not genes or not exons:
    stop('No eligible gene annotation records')

# Construct gene and exon annotation tables
genes = pd.DataFrame(genes, columns=[
    'chrom', 'start', 'end', 'gene_id', 'symbol', 'strand', 'tss', 'biotype'
])
require_unique(genes, ['gene_id'], 'GTF genes')

exons = pd.DataFrame(exons, columns=['chrom', 'start', 'end', 'gene_id'])
exons = exons.drop_duplicates()

# Save promoter and exon coordinates in BED format
write_tsv(genes, 'intermediate/genes.tsv')
genes[['chrom', 'start', 'end', 'gene_id']].to_csv(
    'intermediate/promoters.bed', sep='\t', header=False, index=False
)
exons.to_csv('intermediate/exons.bed', sep='\t', header=False, index=False)

# Save all annotated exons for subsequent ambiguity checks
all_exons = pd.DataFrame(all_exons, columns=[
    'chrom', 'start', 'end', 'gene_id'
]).drop_duplicates()

all_exons.to_csv('intermediate/exons_all.bed', sep='\t', header=False, index=False)

# Harmonize chromosome names in the ATAC-seq annotation
atac = pd.read_csv('intermediate/atac_hg19.bed', sep='\t', header=None, usecols=[0, 1, 2])
atac[0] = atac[0].map(normalize_chromosome)
atac.to_csv('intermediate/atac_numeric.bed', sep='\t', header=False, index=False)

# Extract promoter intervals overlapping accessible chromatin
with open('intermediate/accessible_promoters.bed', 'w') as f:
    subprocess.run([
        'bedtools', 'intersect',
        '-a', 'intermediate/promoters.bed',
        '-b', 'intermediate/atac_numeric.bed'
    ], stdout=f, check=True)

if Path('intermediate/accessible_promoters.bed').stat().st_size == 0:
    stop('No accessible promoters: check genome build and chromosome names')

# Report annotation statistics
print('Target gene biotypes:')
print(genes.biotype.value_counts().to_string())

print(f'\nTarget exon records: {len(exons):,}')
print(f'All annotated exon records: {len(all_exons):,}')

# Target gene biotypes:
# biotype
# protein_coding    19411
# lincRNA            6932
# antisense          5158

# Target exon records: 498,172
# All annotated exon records: 548,441