# ipsc-ddase

Analysis of transcription factor-associated changes in allele-specific expression (ASE) during human induced pluripotent stem cell (iPSC) differentiation toward definitive endoderm.

The aim is to identify candidate regulatory SNP–transcription factor (TF)–target gene triplets for which within-donor changes in TF expression are associated with changes in allelic balance during differentiation.

## Data

- [Cuomo et al. (2020)](https://doi.org/10.1038/s41467-020-14457-z): longitudinal single-cell RNA-seq and allele-specific read counts (days 0–3); phased HipSci genotypes.
- [Madrigal et al. (2023)](https://doi.org/10.1038/s41467-023-36116-9): external ATAC-seq and histone modification ChIP-seq data used to define regulatory regions. These experiments were performed in a different stem cell system.
- HOCOMOCO v13 and motifbreakR: prediction of allele-dependent TF motif changes.
- ReMap 2022, ADASTRA Mabel v6.1 and TFLink v1.0 (via Netzschleuder): additional experimental annotation of candidate interactions.

## Analysis

1. Select donor-day samples and aggregate allele-specific read counts.
2. Define promoter regions (−2000 to +200 bp relative to the annotated TSS) supported by H3K4me3 and either H3K27ac at the corresponding time point or pooled ATAC-seq peaks. Combine supported regions across time points (adapted Xie strategy).
3. Identify phased heterozygous promoter and exonic reporter SNPs; aggregate phase-consistent reporter counts and orient ASE to the regulatory SNP alleles. Retain SNP–gene pairs with at least 15 informative donors.
4. Predict TF motif alterations with motifbreakR and harmonize TF identifiers to Ensembl genes represented in the expression matrix.
5. Annotate SNP–TF interactions with ReMap and ADASTRA, and TF–gene interactions with TFLink. Keep the complete candidate set for the primary analysis.
6. Calculate donor-day TF expression changes from baseline using TMM-normalized log2 CPM. Fit beta-binomial mixed models to haplotype-oriented allelic counts, accounting for differentiation stage, baseline TF expression, the between-donor component of TF changes, and a donor random intercept. Test the stage-centered within-donor TF expression component by likelihood-ratio comparison.

## Current dataset

| Quantity | Count |
|---|---:|
| Donors | 90 |
| Donor-day samples | 325 |
| Regulatory SNPs with mapped motif predictions | 4,015 |
| Candidate TFs | 515 |
| Target genes | 2,117 |
| Candidate SNP–TF–gene triplets | 18,012 |
| Model input observations | 1,656,736 |

## Experimental annotation

| Candidate set | Triplets |
|---|---:|
| All motifbreakR candidates | 18,012 |
| ReMap or significant ADASTRA ASB | 3,791 |
| ReMap or significant ADASTRA ASB, plus TFLink | 2,401 |
| Significant ADASTRA ASB concordant with motifbreakR | 75 |
| ReMap, concordant significant ADASTRA ASB and TFLink | 60 |
