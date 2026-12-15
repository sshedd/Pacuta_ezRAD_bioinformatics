# Pacuta ezRAD: Trial 05 technical replicate IBS trees
library(SNPRelate)
library(gdsfmt)
library(ape)

data_root <- path.expand("~/working/pacuta/dDocent_min_tlen_fixmate_Pacuta/PA_SNP_filtering")
trial_dir <- file.path(data_root, "T05_SC0875_MAF001")
group_file <- file.path(data_root, "T00_Baseline/Tech_replicates/05_technical_replicate_groups.tsv")

vcfs <- c(Prethin="PA_12_SC0875_MAF001_FHET075_filtered.vcf.gz",
          Postthin="PA_13_SC0875_MAF001_thin1000.vcf.gz",
          IMISS065="PA_14_SC0875_MAF001_imiss065.vcf.gz",
          IMISS050="PA_14_SC0875_MAF001_imiss050.vcf.gz")
expected_n <- c(258,258,256,246)
expected_snp <- c(126096,12976,12976,12976)
stopifnot(file.exists(group_file), all(file.exists(file.path(trial_dir,vcfs))))

# Read existing assignments; never infer replicate identity from suffixes.
groups <- read.delim(group_file, check.names=FALSE, colClasses="character")
print(head(groups,20))
print(names(groups))
# Identify columns by explicit header names; prompt if ambiguous.
pick_column <- function(pattern, label) {
  hits <- grep(pattern, names(groups), ignore.case=TRUE)
  if(length(hits)==1L) return(hits)
  if(!interactive()) stop("Specify the ",label," column.")
  ans <- readline(paste0("Enter column name for ",label,": "))
  stopifnot(ans %in% names(groups))
  match(ans,names(groups))
}
sample_col <- pick_column("^(sample([._ ]?id)?|individual([._ ]?id)?|iid|id)$","sample ID")
group_col <- pick_column("^(tr[._ ]?group|replicate[._ ]?group|group([._ ]?id)?|original|base([._ ]?id)?)$","replicate group")
stopifnot(sample_col != group_col)
assignments <- unique(data.frame(sample=trimws(groups[[sample_col]]),
                                 group=trimws(groups[[group_col]])))
assignments <- subset(assignments,!is.na(sample) & nzchar(sample) & !is.na(group) & nzchar(group))
stopifnot(nrow(assignments)>0,!anyDuplicated(assignments$sample))
group_map <- setNames(assignments$group,assignments$sample)
group_names <- sort(unique(assignments$group))
palette <- setNames(grDevices::hcl.colors(length(group_names),"Dark 3"),group_names)

make_tree <- function(i) {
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
  ibs <- snpgdsIBS(f,autosome.only=FALSE,remove.monosnp=FALSE,
                   maf=NaN,missing.rate=1,num.thread=4)
  mat <- ibs$ibs
  dimnames(mat) <- list(ibs$sample.id,ibs$sample.id)
  stopifnot(all(is.finite(mat)))
  tree <- nj(as.dist(1-mat))
  tree <- ladderize(tree)
  write.tree(tree,paste0(prefix,"_IBS.nwk"))
  write.csv(mat,paste0(prefix,"_IBS_matrix.csv"))
  tip_group <- unname(group_map[tree$tip.label])
  tip_col <- unname(palette[tip_group])
  tip_col[is.na(tip_col)] <- "grey65"
  edge_col <- rep("grey65",nrow(tree$edge))
  terminal <- which(tree$edge[,2]<=Ntip(tree))
  edge_col[terminal] <- tip_col[tree$edge[terminal,2]]
  list(tree=tree,tip_col=tip_col,edge_col=edge_col,
       title=paste0("Trial 05 - ",label,"\n",format(ns,big.mark=",")," SNP records | ",length(ids)," individuals"),
       prefix=prefix)
}
draw_tree <- function(x,cex=.45) {
  plot(x$tree,type="phylogram",tip.color=x$tip_col,edge.color=x$edge_col,
       edge.width=ifelse(x$edge_col=="grey65",.7,2),cex=cex,
       main=x$title,no.margin=FALSE)
  add.scale.bar(cex=.7)
}
results <- lapply(seq_along(vcfs),make_tree)
names(results) <- names(vcfs)
for(x in results) {
  png(paste0(x$prefix,"_IBS.png"),width=12,height=20,units="in",res=300)
  par(mar=c(2,1,4,1))
  draw_tree(x)
  dev.off()
}
png(file.path(trial_dir,"PA_TR_T05_IBS_comparison.png"),width=24,height=32,units="in",res=200)
par(mfrow=c(2,2),mar=c(2,1,4,1))
for(x in results) draw_tree(x,cex=.38)
dev.off()
write.table(data.frame(group=group_names,color=unname(palette)),file.path(trial_dir,"PA_TR_T05_group_colors.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if(interactive()) {
  par(mfrow=c(1,1),mar=c(2,1,4,1))
  draw_tree(results$IMISS065)
}
message("IBS trees saved in ",trial_dir)
