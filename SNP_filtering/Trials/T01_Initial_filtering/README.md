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

**Observation:** Five individuals exceeded the 90% missing-genotype threshold.

**Decision:** Remove those five individuals before site-level filtering, retaining 258.

**Rationale:** Extremely incomplete samples contribute little usable genotype information and can influence site missingness.

![04 site missingness 258ind](figures/PA_04_site_missingness_258ind.png)

**Observation:** The SNP retention curve began to change slope around 70% completeness.

**Decision:** Require at least 70% site completeness (maximum 30% missingness), retaining 1,334,122 SNPs.

**Rationale:** Balance SNP retention against missing genotype data.

![06 site mean depth 258ind site70 mac2](figures/PA_06_site_mean_depth_258ind_site70_mac2.png)

**Observation:** Mean depth was concentrated at relatively low values with a long high-depth tail; only 21 SNPs exceeded 500×.

**Decision:** Select a maximum mean site depth of 500× for step 08; do not impose an additional minimum mean-depth filter.

**Rationale:** Retain low-depth variation after the existing 3× genotype-depth filter while excluding exceptionally high-depth sites.

![07 maf distribution](figures/PA_07_maf_distribution.png)

**Observation:** MAF001 retained 879,199 SNPs compared with 536,457 at MAF005.

**Decision:** Initially select global MAF ≥0.01; subsequently compare both thresholds in T02.

**Rationale:** Retain potentially informative low-frequency variation while excluding very rare variants.

## Decision
Stopped after step 07. T02 compares two MAF thresholds using the shared MAC-filtered input.


[Filtering workflow](../../../Filtering_diagram.md)
