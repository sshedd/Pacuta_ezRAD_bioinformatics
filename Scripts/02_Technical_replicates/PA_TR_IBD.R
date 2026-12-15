# Pacuta ezRAD: Trial 05 technical replicate IBD trees
library(SNPRelate)
library(gdsfmt)
library(ape)

data_root <- path.expand("~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering")
trial_dir <- file.path(data_root, "T05_SC0875_MAF001")

vcfs <- c(Prethin="PA_12_SC0875_MAF001_FHET075_filtered.vcf.gz",
          Postthin="PA_13_SC0875_MAF001_thin1000.vcf.gz",
          IMISS065="PA_14_SC0875_MAF001_imiss065.vcf.gz",
          IMISS050="PA_14_SC0875_MAF001_imiss050.vcf.gz")
expected_n <- c(258,258,256,246)
expected_snp <- c(126096,12976,12976,12976)
stopifnot(all(file.exists(file.path(trial_dir,vcfs))))

# Read the verified master technical replicate assignments.
group_file <- file.path(data_root,"PA_verified_TR_groups.tsv")
stopifnot(file.exists(group_file))
groups <- read.delim(group_file,colClasses="character",check.names=FALSE)
stopifnot(all(c("Sample","Group") %in% names(groups)))
assignments <- data.frame(sample=trimws(groups$Sample),group=trimws(groups$Group))
stopifnot(nrow(assignments)>0,!anyNA(assignments),
          all(nzchar(assignments$sample)),all(nzchar(assignments$group)),
          !anyDuplicated(assignments$sample),all(table(assignments$group)>=2))
assignments <- assignments[order(assignments$group,assignments$sample),]
print(assignments)
group_map <- setNames(assignments$group,assignments$sample)
group_names <- sort(unique(assignments$group))
palette <- setNames(grDevices::hcl.colors(length(group_names),"Dark 3"),group_names)

make_ibd_tree <- function(i) {
  label <- names(vcfs)[i]
  prefix <- file.path(trial_dir,paste0("PA_TR_T05_",label))
  gds <- paste0(prefix,".gds")
  vcf <- file.path(trial_dir,vcfs[[i]])
  if(!file.exists(gds)) {
    snpgdsVCF2GDS(vcf,gds,method="biallelic.only")
  }
  f <- snpgdsOpen(gds)
  on.exit(snpgdsClose(f),add=TRUE)
  ids <- read.gdsn(index.gdsn(f,"sample.id"))
  ns <- length(read.gdsn(index.gdsn(f,"snp.id")))
  stopifnot(length(ids)==expected_n[i],ns==expected_snp[i])
  cat("\n",label,": ",length(ids)," individuals; ",ns," SNP records\n",sep="")
  absent <- setdiff(names(group_map),ids)
  if(length(absent)) message("Group-file IDs absent from ",label,": ",paste(absent,collapse=", "))
  if(!any(ids %in% names(group_map))) stop("No replicate IDs match the GDS.")
  king <- snpgdsIBDKING(f,autosome.only=FALSE,remove.monosnp=FALSE,
                   maf=NaN,missing.rate=1,num.thread=4)
  mat <- king$kinship
  dimnames(mat) <- list(king$sample.id,king$sample.id)
  stopifnot(all(is.finite(mat[upper.tri(mat)])))
  # KING kinship dissimilarity is exploratory, not evolutionary distance.
  tree <- nj(as.dist(1-mat))
  write.tree(tree,paste0(prefix,"_IBD.nwk"))
  write.csv(mat,paste0(prefix,"_IBD_matrix.csv"))
  tip_group <- unname(group_map[tree$tip.label])
  counts <- table(tip_group)
  is_tr <- !is.na(tip_group) & tip_group %in% names(counts[counts >= 2])
  tip_col <- rep("grey50",Ntip(tree))
  tip_col[is_tr] <- palette[tip_group[is_tr]]
  edge_col <- rep("grey70",nrow(tree$edge))
  edge_width <- rep(1,nrow(tree$edge))
  terminal <- which(tree$edge[,2]<=Ntip(tree))
  tip_indices <- tree$edge[terminal,2]
  edge_col[terminal] <- tip_col[tip_indices]
  edge_width[terminal] <- ifelse(is_tr[tip_indices],3,1)
  idx <- which(upper.tri(mat),arr.ind=TRUE)
  pairs <- data.frame(Sample1=rownames(mat)[idx[,1]],Sample2=colnames(mat)[idx[,2]],Kinship=mat[idx])
  pairs$Distance <- 1-pairs$Kinship
  g1 <- unname(group_map[pairs$Sample1])
  g2 <- unname(group_map[pairs$Sample2])
  pairs$Technical_replicates <- !is.na(g1) & !is.na(g2) & g1==g2
  write.csv(pairs[order(pairs$Distance),],paste0(prefix,"_IBD_pairs.csv"),row.names=FALSE)
  print(subset(pairs,Technical_replicates))
  print(summary(pairs$Kinship))
  branches <- tree$edge.length
  stats <- data.frame(Dataset=label,Individuals=length(ids),SNPs_used=length(king$snp.id),
    Total_pairs=nrow(pairs),Mean_kinship=mean(pairs$Kinship),Median_kinship=median(pairs$Kinship),
    TR_pairs=sum(pairs$Technical_replicates),Missing_kinship=sum(is.na(pairs$Kinship)),
    Total_branches=length(branches),Negative_branches=sum(branches<0),
    Zero_branches=sum(branches==0),Near_zero_branches=sum(abs(branches)<1e-8),
    Mean_branch_length=mean(branches),Median_branch_length=median(branches),
    Maximum_branch_length=max(branches))
  png(paste0(prefix,"_IBD_histogram.png"),width=10,height=6,units="in",res=300)
  hist(pairs$Kinship,breaks=200,main=paste("Trial 05 - Pairwise KING kinship -",label),
       xlab="KING kinship coefficient",ylab="Number of sample pairs",col="steelblue",border="white")
  dev.off()
  list(tree=tree,tip_col=tip_col,edge_col=edge_col,edge_width=edge_width,
       tip_fonts=ifelse(is_tr,2,1),stats=stats,
       title=paste0("Trial 05 - KING kinship - ",label,"\n",format(length(king$snp.id),big.mark=",")," SNPs | ",length(ids)," individuals"),
       prefix=prefix)
}
draw_ibd_tree <- function(x,cex=.65) {
  plot(x$tree,type="phylogram",tip.color=x$tip_col,edge.color=x$edge_col,
       edge.width=x$edge_width,font=x$tip_fonts,cex=cex,
       main=x$title,no.margin=FALSE)
  axisPhylo()
}
ibd_results <- lapply(seq_along(vcfs),make_ibd_tree)
names(ibd_results) <- names(vcfs)
write.csv(do.call(rbind,lapply(ibd_results,function(x) x$stats)),file.path(trial_dir,"PA_TR_T05_IBD_summary.csv"),row.names=FALSE)
for(x in ibd_results) {
  png(paste0(x$prefix,"_IBD.png"),width=12,height=20,units="in",res=300)
  par(mar=c(4,1,4,1))
  draw_ibd_tree(x)
  dev.off()
}
png(file.path(trial_dir,"PA_TR_T05_IBD_comparison.png"),width=24,height=32,units="in",res=200)
par(mfrow=c(2,2),mar=c(4,1,4,1))
for(x in ibd_results) draw_ibd_tree(x,cex=.38)
dev.off()
write.table(data.frame(group=group_names,color=unname(palette)),file.path(trial_dir,"PA_TR_T05_IBD_group_colors.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if(interactive()) {
  par(mfrow=c(1,1),mar=c(4,1,4,1))
  draw_ibd_tree(ibd_results$IMISS065)
}
message("IBD trees saved in ",trial_dir)
