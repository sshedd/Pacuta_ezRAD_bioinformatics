library(ggplot2)
data_root <- "~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering"
trial <- "T05_SC0875_MAF001"
out <- file.path(data_root, trial, "PA_14_SC0875_MAF001")
d <- read.table(paste0(out, "_individual_missingness.imiss"), header = TRUE)
stopifnot(nrow(d)>0, !anyDuplicated(d$INDV), all(is.finite(d$F_MISS)), all(d$F_MISS>=0 & d$F_MISS<=1))
print(summary(d$F_MISS))
thresholds <- c(.1,.2,.3,.4,.5,.65)
comparison <- do.call(rbind,lapply(thresholds,function(t) data.frame(Max_missingness=t, Removed=sum(d$F_MISS>t), Retained=sum(d$F_MISS<=t))))
print(comparison)
write.csv(comparison,paste0(out,"_missingness_threshold_comparison.csv"),row.names=FALSE)
d <- d[order(d$F_MISS,decreasing=TRUE),]
d$Rank <- seq_len(nrow(d))
print(head(d,20))
p <- ggplot(d,aes(Rank,F_MISS)) +
  geom_col(fill="steelblue",width=.9) +
  geom_hline(yintercept=c(.5,.65),color="red",linetype="dashed") +
  scale_y_continuous(labels=scales::label_percent(),limits=c(0,1)) +
  labs(title="Post-Thinning Individual Missingness — Trial 05",
       subtitle=paste0("SC0875 | MAF001 | AB001 | FHET075 | THIN1000 | ",nrow(d)," individuals | ",format(unique(d$N_DATA),big.mark=",")," SNPs"),
       x="Individuals ranked by missingness",y="Proportion of missing genotypes") +
  theme_classic()
print(p)
ggsave(paste0(out,"_individual_missingness.png"),plot=p,width=12,height=6,dpi=300)
