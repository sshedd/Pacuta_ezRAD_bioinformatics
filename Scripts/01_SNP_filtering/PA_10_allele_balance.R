# PA Step 10: Assess site-level INFO/AB before filtering
library(ggplot2)
data_root <- "~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering"
trial <- "T05_SC0875_MAF001"
prefix <- "PA_10_SC0875_MAF001"
n_ind <- 258
out <- file.path(data_root, trial, prefix)
ab <- read.table(paste0(out, "_allele_balance_values.txt"),
                 header = FALSE, col.names = "AB", na.strings = ".")
stopifnot(nrow(ab) > 0, is.numeric(ab$AB))
print(summary(ab$AB))
cat("Total records:", nrow(ab), "\nMissing AB:", sum(is.na(ab$AB)), "\n")
thresholds <- c(0.25, 0.30)
comparison <- do.call(rbind, lapply(thresholds, function(lower) {
  keep <- !is.na(ab$AB) & ((ab$AB > lower & ab$AB < 0.75) | ab$AB < 0.01)
  data.frame(Lower_AB = lower, Upper_AB = 0.75, Near_zero_exception = 0.01,
             Retained = sum(keep), Removed = sum(!keep),
             Percent_retained = 100 * mean(keep))
}))
print(comparison)
write.csv(comparison, paste0(out, "_AB_threshold_comparison.csv"), row.names = FALSE)
p <- ggplot(ab, aes(x = AB)) +
  geom_histogram(binwidth = 0.02, fill = "steelblue", color = "white", na.rm = TRUE) +
  geom_vline(xintercept = c(0.30, 0.75), linetype = "dashed", color = "red") +
  labs(title = "Allele-Balance Distribution",
       subtitle = paste0(n_ind, " individuals | ", format(nrow(ab), big.mark = ","), " SNPs"),
       x = "Allele balance (INFO/AB)", y = "Number of SNPs") +
  theme_classic()
print(p)
ggsave(paste0(out, "_allele_balance_distribution.png"), plot = p,
       width = 10, height = 6, dpi = 300)
