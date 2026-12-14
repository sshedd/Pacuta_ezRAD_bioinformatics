# T05 — SC0875, MAF001

**Status: In progress.**

## Objective
Test whether increasing site completeness from 70% to 87.5% improves technical replicate clustering.

## Parameters
Use the 258-individual input before site completeness filtering. Change site completeness to 0.875; retain the MAF001 pathway settings for downstream steps (planned MAF001, AB030, FHET075 and THIN1000).

## Results

| Step | SNP records | Individuals |
|---|---:|---:|
| Input | 8,933,146 | 258 |
| [04 — Site completeness ≥87.5%](../../04_site_missingness.md) | 240,001 | 258 |
| [05 — MAC ≥2](../../05_minor_allele_count.md) | 239,616 | 258 |
| 06–14 | Pending | — |

## Observations
Compared with T01 (1,334,122 SNPs at step 04), the stricter site completeness threshold retained substantially fewer SNPs.

## Figures and technical replicate assessment
Pending.

## Decision
Continue filtering and assess technical replicates before selecting a dataset. Sample ID corrections are in progress separately.


[Filtering workflow](../../../Filtering_diagram.md)
