# PA Step 06: Mean site depth assessment (no SNP filtering)
library(ggplot2)

# Configure the data directory independently of the Git repository.
data_root <- "~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering"
trial <- "T05_SC0875_MAF001"
prefix <- "PA_06_SC0875_MAC2_site_mean_depth"
n_ind <- 258
output_prefix <- file.path(data_root, trial, prefix)

depth <- read.table(paste0(output_prefix, ".ldepth.mean"), header = TRUE)
stopifnot("MEAN_DEPTH" %in% names(depth), nrow(depth) > 0)
n_snps <- nrow(depth)
cat("Total SNPs:", n_snps, "\n")
cat("Missing depth values:", sum(is.na(depth$MEAN_DEPTH)), "\n")
print(summary(depth$MEAN_DEPTH))

depth_quantiles <- quantile(depth$MEAN_DEPTH,
  probs = c(0.01, 0.05, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 0.999),
  na.rm = TRUE)
print(depth_quantiles)

thresholds <- c(50, 100, 200, 500)
depth_comparison <- data.frame(
  Max_Mean_Depth = thresholds,
  SNPs_Above = sapply(thresholds, function(x) sum(depth$MEAN_DEPTH > x, na.rm = TRUE)),
  Percent_Above = round(sapply(thresholds, function(x)
    mean(depth$MEAN_DEPTH > x, na.rm = TRUE) * 100), 4)
)
print(depth_comparison)
write.csv(depth_comparison, paste0(output_prefix, "_threshold_comparison.csv"),
          row.names = FALSE)

p_depth <- ggplot(depth, aes(x = MEAN_DEPTH)) +
  geom_freqpoly(binwidth = 5, color = "steelblue", linewidth = 0.8) +
  scale_y_log10() +
  labs(title = "Mean Site Depth After SNP Filtering",
       subtitle = paste0(n_ind, " individuals | ",
                         format(n_snps, big.mark = ","), " SNPs"),
       x = "Mean depth per SNP (×)", y = "Number of SNPs (log10 scale)") +
  theme_classic(base_size = 12)
print(p_depth)
ggsave(paste0(output_prefix, ".png"), plot = p_depth,
       width = 10, height = 6, dpi = 300)
