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

**Observation:** A clear break in the allele-balance distribution was identified.

**Decision:** Initially use 0.25 < AB < 0.75 or AB < 0.01; subsequently increase the lower bound to 0.30 while retaining the upper bound and near-zero exception.

**Rationale:** Exclude additional imbalanced sites following discussion with Maddie. The biological justification of the near-zero exception remains uncertain.

![PA 11 mapping quality ratio](figures/PA_11_mapping_quality_ratio.png)

**Observation:** Mapping-quality ratios near one indicate similar mapping qualities for reference- and alternate-supporting reads.

**Decision:** Require MQM and MQMR >30 and a ratio of 0.75–1.25.

**Rationale:** Reduce low-quality and disproportionately mapped allele support.

![PA 12 maf vs heterozygosity cutoff comparison](figures/PA_12_maf_vs_heterozygosity_cutoff_comparison.png)

**Observation:** The earlier MAF001/AB025 dataset was assessed against candidate observed heterozygote-frequency thresholds of 0.40, 0.50, 0.60 and 0.70.

**Decision:** No final cutoff was selected at this stage; repeat assessment after revised allele-balance filtering.

**Rationale:** Evaluate excess heterozygosity before committing to a threshold.

![PA 12 MAF001 maf vs heterozygosity](figures/PA_12_MAF001_maf_vs_heterozygosity.png)

**Observation:** Observed heterozygote frequencies were compared with global MAF and candidate FHET cutoffs.

**Decision:** Retain FHET ≤0.75 for MAF001 (evaluated separately after the initial plots), leaving 535,004 SNPs.

**Rationale:** Preserve a broader range of observed variation while excluding extremely heterozygous sites.

![PA 12 MAF005 maf vs heterozygosity](figures/PA_12_MAF005_maf_vs_heterozygosity.png)

**Observation:** Observed heterozygote frequencies were compared with global MAF and candidate FHET cutoffs.

**Decision:** Retain FHET ≤0.70 for MAF005, leaving 356,144 SNPs.

**Rationale:** Apply a more stringent heterozygosity filter. Neither branch's cutoff is an experimentally validated artifact boundary.

The allele-balance and mapping-quality plots are historical assessments; exact branch provenance remains to be verified. The cutoff-comparison plot is an earlier assessment before AB030.

## Decision
Carry both branches into T03. The branches differ in FHET thresholds as well as MAF, so their outcomes cannot be attributed solely to MAF.


[Filtering workflow](../../../Filtering_diagram.md)
