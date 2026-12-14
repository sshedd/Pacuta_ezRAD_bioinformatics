# T02 — MAF split

## Objective
Compare MAF ≥0.01 and ≥0.05 branches through SNP thinning, using the T01 shared MAC-filtered dataset (258 individuals).

## Results

| Step | MAF001 | MAF005 |
|---|---:|---:|
| [07 — Global MAF](../../07_global_maf_assessment.md) | 879,199 | 536,457 |
| [08 — Maximum mean depth ≤500](../../08_max_mean_depth_filter.md) | 879,186 | 536,448 |
| [09 — Single-base alleles](../../09_single_base_allele_filter.md) | 839,809 | 501,299 |
| [10 — AB030](../../10_allele_balance_filter.md) | 564,119 | 383,123 |
| [11 — Mapping quality](../../11_mapping_quality_filter.md) | 541,524 | 368,523 |
| [12 — FHET075 / FHET070](../../12_heterozygosity_assessment.md) | 535,004 | 356,144 |
| [13 — Thinning ≥1,000 bp](../../13_SNP_thinning.md) | 72,291 | 68,038 |

## Alternative pathways
AB025 on MAF001 retained 628,402 SNPs; subsequent mapping quality filtering retained 595,806. The revised AB030 pathway was used instead. Unthinned datasets were retained. HWE significance filtering was not applied.

## Figures
![PA 10 allele balance distribution](figures/PA_10_allele_balance_distribution.png)

![PA 11 mapping quality ratio](figures/PA_11_mapping_quality_ratio.png)

![PA 12 maf vs heterozygosity cutoff comparison](figures/PA_12_maf_vs_heterozygosity_cutoff_comparison.png)

![PA 12 MAF001 maf vs heterozygosity](figures/PA_12_MAF001_maf_vs_heterozygosity.png)

![PA 12 MAF005 maf vs heterozygosity](figures/PA_12_MAF005_maf_vs_heterozygosity.png)

The allele-balance and mapping-quality plots are historical assessments; exact branch provenance remains to be verified. The cutoff-comparison plot is an earlier assessment before AB030.

## Decision
Carry both branches into T03. The branches differ in FHET thresholds as well as MAF, so their outcomes cannot be attributed solely to MAF.


[Filtering workflow](../../../Filtering_diagram.md)
