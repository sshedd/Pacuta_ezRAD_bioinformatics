library(ggplot2)
data_root <- "~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering"
trial <- "T05_SC0875_MAF001"
out <- file.path(data_root, trial, "PA_12_SC0875_MAF001")
n_ind <- 258
cutoff <- 0.75
freq <- read.table(paste0(out, "_heterozygosity_maf.frq"), header = FALSE,
                   skip = 1, col.names = c("CHR","POS","N_ALLELES","N_CHR","ALLELE1","ALLELE2"))
stopifnot(all(freq$N_ALLELES == 2))
freq$MAF <- pmin(as.numeric(sub(".*:", "", freq$ALLELE1)),
                 as.numeric(sub(".*:", "", freq$ALLELE2)))
het <- read.table(paste0(out, "_heterozygosity_hwe.hwe"), header = TRUE, check.names = FALSE)
obs <- strsplit(as.character(het[["OBS(HOM1/HET/HOM2)"]]), "/")
stopifnot(length(obs) == nrow(het), all(lengths(obs) == 3))
obs <- do.call(rbind, obs)
storage.mode(obs) <- "numeric"
het$N_CALLED <- rowSums(obs)
het$FHET <- obs[,2] / het$N_CALLED
stopifnot(!anyDuplicated(freq[c("CHR","POS")]), !anyDuplicated(het[c("CHR","POS")]))
d <- merge(freq[c("CHR","POS","MAF")], het[c("CHR","POS","N_CALLED","FHET")], by = c("CHR","POS"))
stopifnot(nrow(d) == nrow(freq), nrow(d) == nrow(het),
          all(is.finite(d$MAF)), all(is.finite(d$FHET)), all(d$N_CALLED > 0))
print(summary(d$FHET))
thresholds <- c(0.4,0.5,0.6,0.7,0.75)
comparison <- do.call(rbind, lapply(thresholds, function(t) {
  k <- sum(d$FHET <= t)
  data.frame(Max_FHET = t, Retained = k, Removed = nrow(d)-k, Percent_retained = 100*k/nrow(d))
}))
print(comparison)
write.csv(d, paste0(out,"_heterozygosity_per_snp.csv"), row.names = FALSE)
write.csv(comparison, paste0(out,"_FHET_threshold_comparison.csv"), row.names = FALSE)
write.table(d[d$FHET <= cutoff,c("CHR","POS")], paste0(out,"_keep_FHET075.txt"),
            quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
p <- ggplot(d, aes(MAF,FHET)) +
  geom_point(alpha = 0.08, size = 0.25, color = "steelblue") +
  stat_function(fun = function(x) 2*x*(1-x), color = "red", linewidth = 0.8) +
  stat_function(fun = function(x) 2*x, color = "darkorange", linetype = "dashed", linewidth = 0.8) +
  geom_hline(yintercept = thresholds, color = c("purple","darkgreen","brown","black","steelblue4"), linetype = "dashed") +
  annotate("text", x = 0.015, y = thresholds + 0.015, label = sprintf("FHET = %.2f",thresholds), hjust = 0, size = 3) +
  coord_cartesian(xlim = c(0,0.5), ylim = c(0,1)) +
  labs(title = "Observed Heterozygosity vs. Minor Allele Frequency — Trial 05",
       subtitle = paste0("SC0875 | MAF001 | AB001 | ",n_ind," individuals | ",format(nrow(d),big.mark=",")," SNPs"),
       x = "Minor allele frequency (MAF)", y = "Observed heterozygote frequency") +
  theme_classic()
print(p)
ggsave(paste0(out,"_maf_vs_heterozygosity.png"), plot = p, width = 11, height = 7, dpi = 300)
