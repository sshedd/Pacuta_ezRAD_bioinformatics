# T03 — Final individual missingness and IBS

## Objective
Compare final individual missingness cutoffs and assess technical replicate clustering using IBS neighbor-joining trees.

## Results
Input: T02 thinned datasets, 258 individuals each. See [step 14 methods](../../14_final_ind_missingness.md).

| MAF | Maximum individual missingness | SNP records | Individuals |
|---|---:|---:|---:|
| 0.01 | 50% | 72,291 | 236 |
| 0.01 | 65% | 72,291 | 246 |
| 0.05 | 50% | 68,038 | 237 |
| 0.05 | 65% | 68,038 | 246 |

## Technical replicate assessment
IBS clustering was unsatisfactory: some replicates clustered together while other counterparts did not cluster immediately with them.

## Figures
IBS plots to be added from the server.

## Decision
Assess KING kinship using the existing datasets in T04. No final dataset selected.


[Filtering workflow](../../../Filtering_diagram.md)
