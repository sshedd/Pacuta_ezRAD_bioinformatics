# Stage 16 — Physical SNP Thinning

## Objective

Reduce the number of closely spaced SNPs before downstream population genomic analyses.

Following discussion with the lab manager, a minimum physical spacing of 1,000 bp was selected.

## Revised filtering plan

1. Thin SNPs using a minimum physical spacing of 1,000 bp.
2. Reassess individual missingness.
3. Remove additional high-missingness individuals.
4. Consider reapplication of sample-dependent site filters.
5. Assess final mean SNP depth.
6. Calculate final SNPs per contig.

## Commands

```bash
set -o pipefail

vcftools \
  --gzvcf Neutral_MAF005/Neutral_12_FHET070_filtered.vcf.gz \
  --thin 1000 \
  --recode --recode-INFO-all --stdout \
  2> Neutral_MAF005/Neutral_16_thin1000.log \
  | bgzip -c > Neutral_MAF005/Neutral_16_thin1000.vcf.gz

vcftools \
  --gzvcf Adaptive_MAF001/Adaptive_12_FHET075_filtered.vcf.gz \
  --thin 1000 \
  --recode --recode-INFO-all --stdout \
  2> Adaptive_MAF001/Adaptive_16_thin1000.log \
  | bgzip -c > Adaptive_MAF001/Adaptive_16_thin1000.vcf.gz
```

## Index output files

```bash
bcftools index -t Neutral_MAF005/Neutral_16_thin1000.vcf.gz
bcftools index -t Adaptive_MAF001/Adaptive_16_thin1000.vcf.gz
```

## Results

| Dataset | Individuals | Input SNPs | Retained SNPs | Removed SNPs | Percent removed |
|---|---:|---:|---:|---:|---:|
| Neutral | 258 | 356,144 | 68,038 | 288,106 | 80.90% |
| Adaptive | 258 | 535,004 | 72,291 | 462,713 | 86.49% |

VCFtools runtime:

- Neutral: 69 seconds.
- Adaptive: 92 seconds.

## Spacing verification

```bash
for vcf in \
  Neutral_MAF005/Neutral_16_thin1000.vcf.gz \
  Adaptive_MAF001/Adaptive_16_thin1000.vcf.gz
do
  echo "$vcf"

  bcftools query -f '%CHROM\t%POS\n' "$vcf" |
  awk '
    NR>1 && $1==prev_chr {
      distance=$2-prev_pos
      if(n==0 || distance<min) min=distance
      n++
      if(distance<1000) violations++
    }
    {
      prev_chr=$1
      prev_pos=$2
    }
    END {
      if(n>0) print "Minimum SNP spacing:",min,"bp"
      print "Pairs less than 1000 bp apart:",violations+0
    }'
done
```

A minimum spacing of 1,000 bp and zero spacing violations were observed in the recorded verification output. Separate verification output for both datasets should be retained.

## Interpretation

Physical thinning substantially reduced SNP numbers while retaining all 258 individuals.

This procedure reduces the number of closely spaced markers but does not directly test linkage disequilibrium or guarantee statistical independence among SNPs.

The unthinned Stage 12 datasets were retained for potential alternative analyses.
