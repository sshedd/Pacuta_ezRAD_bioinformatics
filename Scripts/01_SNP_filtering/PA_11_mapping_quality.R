library(ggplot2)
data_root <- "~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering"
trial <- "T05_SC0875_MAF001"
prefix <- "PA_11_SC0875_MAF001"
n_ind <- 258
out <- file.path(data_root, trial, prefix)
mq <- read.table(paste0(out, "_mapping_quality_values.tsv"), header = FALSE,
                 col.names = c("CHROM", "POS", "MQM", "MQMR"), na.strings = ".")
print(nrow(mq))
print(summary(mq$MQM))
print(summary(mq$MQMR))
mq$MQ_ratio <- ifelse(mq$MQMR > 0, mq$MQM / mq$MQMR, NA_real_)
print(summary(mq$MQ_ratio))
qc <- data.frame(Metric = c("MQM", "MQMR"),
                 Missing = c(sum(is.na(mq$MQM)), sum(is.na(mq$MQMR))),
                 Zero = c(sum(mq$MQM == 0, na.rm = TRUE), sum(mq$MQMR == 0, na.rm = TRUE)))
print(qc)
keep <- with(mq, !is.na(MQM) & !is.na(MQMR) & is.finite(MQ_ratio) &
                  MQM > 30 & MQMR > 30 & MQ_ratio > 0.75 & MQ_ratio < 1.25)
results <- data.frame(Input = nrow(mq), Retained = sum(keep),
                      Removed = sum(!keep), Percent_retained = 100 * mean(keep))
print(results)
write.csv(results, paste0(out, "_threshold_summary.csv"), row.names = FALSE)
p <- ggplot(mq[is.finite(mq$MQ_ratio), ], aes(x = MQ_ratio)) +
  geom_freqpoly(binwidth = 0.02, color = "steelblue", linewidth = 0.7) +
  geom_vline(xintercept = c(0.75, 1.25), linetype = "dashed", color = "red") +
  labs(title = "Reference vs. Alternate Mapping Quality — Trial 05",
       subtitle = paste0("SC0875 | MAF001 | AB001 | ", n_ind, " individuals | ",
                         format(nrow(mq), big.mark = ","), " SNPs"),
       x = "MQM / MQMR", y = "Number of SNPs") +
  theme_classic()
print(p)
ggsave(paste0(out, "_mapping_quality_ratio.png"), plot = p, width = 10, height = 6, dpi = 300)
