# ipsc-ddase

Analysis of transcription factor-associated changes in allele-specific expression (ASE) during human induced pluripotent stem cell (iPSC) differentiation toward definitive endoderm.

The aim is to identify candidate regulatory SNP–transcription factor (TF)–target gene triplets for which within-donor changes in TF expression are associated with changes in allelic balance during differentiation. The analysis tests statistical associations, not causal TF-mediated regulation.

## Data

- [Cuomo et al. (2020)](https://doi.org/10.1038/s41467-020-14457-z): longitudinal single-cell RNA-seq and allele-specific read counts (days 0–3); [processed data](https://zenodo.org/records/3625024) and phased HipSci genotypes (GRCh37).
- [Madrigal et al. (2023)](https://doi.org/10.1038/s41467-023-36116-9): external [ATAC-seq](https://zenodo.org/records/7581535) and [ChIP-seq](https://zenodo.org/records/7513233) data used to annotate regulatory regions. These experiments were performed in a different stem cell system.
- HOCOMOCO v13 and motifbreakR: predictions of allele-dependent TF motif changes.
- ReMap 2022, ADASTRA Mabel v6.1 and TFLink v1.0 (via Netzschleuder): experimental annotations of candidate SNP–TF and TF–gene interactions.
- Li et al. (2019), [GSE109524](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109524): independent CRISPR screens of definitive endoderm differentiation.

## Analysis

1. Select donor-day samples and aggregate allele-specific read counts and gene expression into donor-day pseudobulks.
2. Harmonize genomic coordinates to GRCh37. Define promoters (−2000 to +200 bp relative to the annotated TSS) supported by H3K4me3 and either contemporaneous H3K27ac or pooled ATAC-seq peaks. Take the union of supported regions across the six chromatin time points (0, 12, 24, 36, 48 and 72 h). These annotations define candidate regulatory SNPs; they do not restrict individual donor-day observations in the primary model.
3. Identify phased heterozygous promoter SNPs and exonic reporter SNPs. Aggregate phase-consistent reporter counts within genes and orient ASE to the regulatory SNP REF and ALT haplotypes. Require at least 30 allele-specific reads, 5 covering cells, baseline and at least one follow-up time point per donor, and 15 informative donors per SNP–gene pair. Retain protein-coding, lincRNA and antisense target genes.
4. Predict TF motif alterations with motifbreakR (HOCOMOCO v13, p < 10⁻⁴), harmonizing TF identifiers to Ensembl genes represented in the expression matrix.
5. Annotate SNP–TF pairs using ReMap binding peaks and ADASTRA allele-specific binding (ASB; FDR < 0.05), and TF–gene pairs using TFLink. Retain the complete motif-based candidate set for primary testing; experimental evidence is used for prioritization.
6. Calculate donor-day TF expression changes from baseline using TMM-normalized log2 CPM. Fit longitudinal beta-binomial generalized linear mixed models (GLMMs) to the haplotype-oriented allele counts.
7. Evaluate model calibration using parametric null simulations, audit TF-family representation, and assess functional enrichment and independent CRISPR screening evidence.

### Primary statistical model

The response is the pair of ALT- and REF-haplotype read counts, modeled with a beta-binomial distribution and logit link. TF expression change is first centered within differentiation stage and then decomposed into a donor-specific mean and a within-donor deviation.

```r
# Null model
cbind(alt_hap_reads, ref_hap_reads) ~
    day_f + baseline_tf + delta_mean + (1 | donor_id)

# Full model
cbind(alt_hap_reads, ref_hap_reads) ~
    day_f + baseline_tf + delta_mean + delta_within + (1 | donor_id)
```

A likelihood-ratio test evaluates the additional within-donor component (`delta_within`), accounting for differentiation stage, baseline TF expression, between-donor differences in TF changes and donor-specific allelic imbalance. Constant adjustment terms are omitted when applicable. P-values are adjusted by the Benjamini–Hochberg procedure across successfully tested triplets. TF mRNA abundance is a proxy for TF activity, not a direct measurement of binding or protein activity.

## Current dataset and main results

Results as of December 16–17, 2026.

| Quantity | Count |
|---|---:|
| Donors | 90 |
| Donor-day samples (days 0/1/2/3: 90/83/79/73) | 325 |
| Informative SNP–gene pairs after haplotype aggregation | 4,799 |
| Haplotype-oriented ASE observations | 438,105 |
| Regulatory SNPs represented in candidate triplets | 4,060 |
| Candidate TFs | 515 |
| Target genes | 2,140 |
| Candidate SNP–TF–gene triplets | 18,339 |
| Model input observations | 1,679,995 |
| Successfully tested triplets | 18,328 |
| Failed tests | 11 |
| Nominal p < 0.05 | 2,434 |
| BH FDR < 0.10 | 499 |
| **BH FDR < 0.05** | **274** |
| FDR < 0.05 with at least one experimental annotation | 88 |

The 274 FDR-significant triplets involve 160 TFs and 191 target genes; 269 involve protein-coding targets, 2 antisense targets and 3 lincRNA targets. The 88 experimentally supported candidates involve 54 TFs and 71 target genes. Correcting for all 18,339 planned tests, rather than only successful fits, yields the same numbers of significant triplets at both FDR thresholds.

See [model input summary](results/qc/regulatory/model_input_summary.tsv), [GLMM summary](results/qc/regulatory/glmm_summary.tsv), [model fitting status](results/qc/regulatory/glmm_status.tsv) and [significant supported triplets](results/models/regulatory/significant_supported_triplets.tsv).

### Experimental annotation

| Candidate set | Triplets | FDR < 0.05 (primary screen) |
|---|---:|---:|
| A: All motifbreakR candidates | 18,339 | 274 |
| B: ReMap or significant ADASTRA ASB | 3,860 | 57 |
| C: B and TFLink | 2,381 | 33 |
| D: Significant ADASTRA ASB concordant with motifbreakR | 79 | 1 |
| E: ReMap, concordant significant ADASTRA ASB and TFLink | 60 | 1 |
| Any of ReMap, significant ADASTRA ASB or TFLink | 6,156 | 88 |

These subsets overlap. The significant counts use the FDR from the full primary screen, not separate FDR correction within each subset. Annotation from these databases supports different parts of a proposed regulatory mechanism and does not establish that the specific triplet is functional during iPSC differentiation.

The only FDR-significant candidate in set E is rs13191012–SP1–LYRM4 (β = −0.159; FDR = 0.0174).

See [candidate subset summary](results/qc/regulatory/candidate_subset_summary.tsv) and [experimental annotation summary](results/qc/regulatory/experimental_annotation_summary.tsv).

### Calibration and biological follow-up

- **GLMM calibration:** 9,911 of 10,000 parametric null simulations (100 sampled triplets × 100 simulations) yielded valid tests. The empirical type I error was 6.14% at nominal α = 0.05 (1.23-fold inflation), compared with a 13.28% nominal rejection rate in the observed data. The mild inflation warrants caution when interpreting nominal and BH-adjusted significance. [Calibration table](results/qc/regulatory/glmm_calibration.tsv) · [Calibration plot](results/figures/glmm_calibration.pdf).
- **ZNF/ZFP audit:** ZNF/ZFP-family candidates accounted for 56.57% of all triplets and 64.60% of FDR-significant triplets. Experimental evidence was more limited for this group than for other TFs. [TF-family composition](results/qc/regulatory/znf_composition.tsv) · [Evidence by family](results/qc/regulatory/znf_experimental_evidence.tsv).
- **CRISPR screening:** The FDR < 0.05 TF set recovered JUN as a replicated FDR hit and ETV1 as a replicated Z-score hit, but stratified permutation tests did not show significant overall enrichment for replicated CRISPR hits or ranks. [Validation summary](results/qc/regulatory/crispr_validation_summary.tsv) · [Permutation tests](results/qc/regulatory/crispr_permutation_tests.tsv).
- **GO enrichment:** No GO terms passed FDR < 0.05 in either standard or stratified enrichment analysis of the significant TF and target gene sets (with or without experimental support). [Enrichment summary](results/qc/regulatory/go_enrichment_summary.tsv).

### Additional exploratory analyses (local results, not yet committed)

These analyses have been run separately from the repository's primary workflow. Their output tables and scripts are not included in the current repository snapshot.

- **Dynamic ASE:** Comparing beta-binomial models with and without a categorical day effect identified 193 of 4,798 successfully tested SNP–gene pairs at FDR < 0.05 using the original aggregated ASE counts; 158 of 4,188 tested pairs using aggregated counts restricted to matched observations; and 135 of 4,185 using a single reporter SNP. Among the 4,185 comparable pairs, 121 were significant in all three analyses.
- **Single-reporter sensitivity:** Of the 88 significant experimentally supported triplets, 87 could be retested after using one reporter SNP. All 87 remained nominally significant and 45 passed FDR < 0.05 within this selected subset. For rs13191012–SP1–LYRM4, the effect direction was retained (β = −0.138), but the subset-adjusted FDR was 0.116. This is a sensitivity check on selected candidates, not an independent replication or a new genome-wide significance estimate.
- **Matched negative control:** Among 4,188 comparable predicted-TF/control-TF comparisons, 570 versus 528 passed nominal p < 0.05 and 51 versus 59 passed FDR < 0.05, respectively. The current comparison did not demonstrate specificity of the motif-predicted TFs over their matched controls.

Taken together, the results provide candidates for further investigation, but the negative-control result and lack of enrichment in independent validation analyses limit mechanistic interpretation. Time-point-specific chromatin filtering or interaction models and analyses of TF coding (missense) variants are possible extensions; results from those models are not yet available.

## Repository structure

- [`config.yml`](config.yml): data sources, coordinate builds, QC thresholds and model settings.
- [`environment.yml`](environment.yml): Conda environment with Python, R, Bioconductor and command-line genomics tools.
- [`scripts/`](scripts/): preprocessing (`01`–`11`), motif prediction and experimental annotation (`12`–`16`), model input and primary GLMM (`17`–`18`), and follow-up analyses (`19`–`22`).
- [`data/`](data/): input manifests and cell-line-to-donor mapping.
- [`results/qc/`](results/qc/): QC, model diagnostics and follow-up summary tables.
- [`results/models/regulatory/`](results/models/regulatory/): significant triplets with experimental annotations.

The repository documents the current analysis and shares selected results. Large input datasets, reference files and many intermediate outputs must be obtained or generated separately using the paths in `config.yml`.
