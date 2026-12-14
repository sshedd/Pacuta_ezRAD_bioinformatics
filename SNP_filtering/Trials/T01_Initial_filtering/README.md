# T01 — Initial filtering

## Objective
Establish the initial SNP dataset using 70% site completeness and global MAF ≥0.01.

## Results

| Step | SNPs / sites | Individuals |
|---|---:|---:|
| 00 — FreeBayes | 24,037,651 | 263 |
| [01 — BCFtools](../../01_initial_bcftools.md) | 17,907,986 | 263 |
| [02 — VCFtools](../../02_initial_vcftools.md) | 8,933,146 | 263 |
| [03 — Individual missingness](../../03_ind_missingness.md) | 8,933,146 | 258 |
| [04 — Site completeness ≥70%](../../04_site_missingness.md) | 1,334,122 | 258 |
| [05 — MAC ≥2](../../05_minor_allele_count.md) | 1,332,396 | 258 |
| [06 — Mean depth assessment](../../06_site_mean_depth.md) | 1,332,396 | 258 |
| [07 — MAF ≥0.01](../../07_global_maf_assessment.md) | 879,199 | 258 |

## Figures
![03 top20 individual missingness](figures/PA_03_top20_individual_missingness.png)

![04 site missingness 258ind](figures/PA_04_site_missingness_258ind.png)

![06 site mean depth 258ind site70 mac2](figures/PA_06_site_mean_depth_258ind_site70_mac2.png)

![07 maf distribution](figures/PA_07_maf_distribution.png)

## Decision
Stopped after step 07. T02 compares two MAF thresholds using the shared MAC-filtered input.


[Filtering workflow](../../../Filtering_diagram.md)
