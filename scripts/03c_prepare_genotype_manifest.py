"""Prepare the local genotype manifest and verify VCF headers"""

from common import *
import pysam

# Load the selected genotype files
selected = read_tsv('results/qc/genotype_selected_to_review.tsv', dtype=str)
require_unique(selected, ['donor_id'], 'selected genotypes')

rows = []

for row in selected.itertuples(index=False):
    vcf_path = Path('data/genotypes') / row.filename
    index_path = Path(str(vcf_path) + '.tbi')

    # Require both the VCF and its Tabix index
    if not vcf_path.is_file():
        stop(f'Missing VCF: {vcf_path}')

    if not index_path.is_file():
        stop(f'Missing Tabix index: {index_path}')

    # Inspect the VCF header
    with pysam.VariantFile(str(vcf_path)) as vcf:
        header = vcf.header
        samples = list(header.samples)

        # Verify the sample identifier
        if samples != [row.genotype_sample]:
            stop(f'{row.donor_id}: unexpected VCF samples {samples}')

        # Verify genotype and phase set fields
        if not {'GT', 'GP', 'PS'}.issubset(header.formats.keys()):
            stop(f'{row.donor_id}: missing GT, GP or PS')

        # Verify the imputation quality field
        if 'IMP2' not in header.info:
            stop(f'{row.donor_id}: missing INFO/IMP2')

    # Record the local file path and genotype processing settings
    rows.append({
        'donor_id': row.donor_id,
        'vcf': str(vcf_path),
        'vcf_sample': row.genotype_sample,
        'phase_mode': 'PS',
        'quality_field': 'INFO:IMP2',
        'genome': 'GRCh37'
    })

# Save the local genotype manifest
genotype_manifest = pd.DataFrame(rows).sort_values('donor_id')
write_tsv(genotype_manifest, config['genotype_manifest'])

print(f'Donors with validated VCF headers: {len(genotype_manifest)}')

# Expected results based on the original analysis
# Donors: 90
# Reference genome: GRCh37
# Phase mode: PS
# Imputation quality field: INFO:IMP2
