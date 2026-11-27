# Stage 17 — Post-Thinning Individual Missingness Filtering

## Objective

Reassess individual missingness following physical SNP thinning and remove individuals with high proportions of missing genotypes.

Two alternative maximum individual missingness thresholds were selected:

- 65%.
- 50%.

Both thresholds were applied independently to each MAF dataset.

## Individual missingness assessment

```bash
vcftools \
  --gzvcf Neutral_MAF005/Neutral_16_thin1000.vcf.gz \
  --missing-indv \
  --out Neutral_MAF005/Neutral_17_individual_missingness

vcftools \
  --gzvcf Adaptive_MAF001/Adaptive_16_thin1000.vcf.gz \
  --missing-indv \
  --out Adaptive_MAF001/Adaptive_17_individual_missingness
```

## Generate individual removal lists

```bash
for dataset in Neutral Adaptive
do
  if [ "$dataset" = "Neutral" ]; then
    dir="Neutral_MAF005"
  else
    dir="Adaptive_MAF001"
  fi

  awk 'NR>1 && $5>0.65 {print $1}' \
    "$dir/${dataset}_17_individual_missingness.imiss" \
    > "$dir/${dataset}_17_remove_imiss065.txt"

  awk 'NR>1 && $5>0.50 {print $1}' \
    "$dir/${dataset}_17_individual_missingness.imiss" \
    > "$dir/${dataset}_17_remove_imiss050.txt"
done
```

Individuals exceeding the specified missingness threshold were removed. Individuals exactly equal to the threshold were retained.

## Filtering commands

```bash
set -o pipefail

for dataset in Neutral Adaptive
do
  if [ "$dataset" = "Neutral" ]; then
    dir="Neutral_MAF005"
  else
    dir="Adaptive_MAF001"
  fi

  for cutoff in 065 050
  do
    vcftools \
      --gzvcf "$dir/${dataset}_16_thin1000.vcf.gz" \
      --remove "$dir/${dataset}_17_remove_imiss${cutoff}.txt" \
      --recode --recode-INFO-all --stdout \
      2> "$dir/${dataset}_17_imiss${cutoff}.log" \
      | bgzip -c > "$dir/${dataset}_17_imiss${cutoff}.vcf.gz"

    bcftools index -t \
      "$dir/${dataset}_17_imiss${cutoff}.vcf.gz"
  done
done
```

## Results

| Dataset | Maximum missingness | Individuals removed | Individuals retained | SNPs retained |
|---|---:|---:|---:|---:|
| Neutral | 65% | 12 | 246 | 68,038 |
| Adaptive | 65% | 12 | 246 | 72,291 |
| Neutral | 50% | 21 | 237 | 68,038 |
| Adaptive | 50% | 22 | 236 | 72,291 |

## Interpretation

The 65% missingness threshold retained 95.35% of the 258 input individuals in both datasets.

The 50% missingness threshold retained 91.86% of Neutral individuals and 91.47% of Adaptive individuals.

The stricter threshold removed an additional nine Neutral individuals and ten Adaptive individuals relative to the 65% datasets.

No SNP records were removed during this stage.

Both thresholds were retained for comparison in downstream analyses. Identical sample counts between the Neutral and Adaptive datasets do not necessarily establish identical sample membership.

## Output VCFs

- `Neutral_MAF005/Neutral_17_imiss065.vcf.gz`
- `Neutral_MAF005/Neutral_17_imiss050.vcf.gz`
- `Adaptive_MAF001/Adaptive_17_imiss065.vcf.gz`
- `Adaptive_MAF001/Adaptive_17_imiss050.vcf.gz`
