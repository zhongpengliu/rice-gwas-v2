# 单独运行一个 rMVP 模型。输入为同序的 PLINK、编号、响应与外部 PC。
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L, args[2] %in% c("MLM","FarmCPU"))
suppressPackageStartupMessages(library(rMVP))
set.seed(as.integer(args[3]))
MVP.Data(fileBed=args[1], fileKin=FALSE, filePC=FALSE, SNP.impute="Major",out="mvp",ncpus=2)
g <- attach.big.matrix("mvp.geno.desc")
map <- read.table("mvp.geno.map",header=TRUE,stringsAsFactors=FALSE)
ids <- trimws(readLines("mvp.geno.ind"))
phe <- read.delim("phenotype.tsv",colClasses=c("character","numeric"))
pc <- read.delim("pc.tsv")
bim <- data.table::fread(paste0(args[1],".bim"),header=FALSE,select=2,colClasses="character")
stopifnot(identical(ids,phe$Taxa),identical(ids,pc$Taxa),identical(map[[1]],bim[[1]]),
          all(dim(g)==c(nrow(map),length(ids))))
cv <- as.matrix(pc[,-1,drop=FALSE])
set.seed(as.integer(args[3]))
if (args[2]=="MLM") {
  K <- MVP.K.VanRaden(g,cpu=2)
  stopifnot(all(dim(K)==c(length(ids),length(ids))),all(is.finite(K)))
  MVP(phe=phe,geno=g,map=map,K=K,CV.MLM=cv,nPC.MLM=0,priority="speed",ncpus=2,
      vc.method="BRENT",threshold=0.05,method="MLM",file.output="pmap",outpath=getwd())
} else {
  MVP(phe=phe,geno=g,map=map,CV.FarmCPU=cv,nPC.FarmCPU=0,priority="speed",ncpus=2,
      maxLoop=10,method.bin="static",threshold=0.05,method="FarmCPU",file.output="pmap",outpath=getwd())
}
out <- read.csv(paste0("Signal.",args[2],".csv"),check.names=FALSE)
stopifnot(nrow(out)==nrow(map),!anyDuplicated(out[[1]]),setequal(out[[1]],map[[1]]))
write.table(data.frame(SNP=out[[1]],P=out[[ncol(out)]]),"rmvp.tsv",sep="\t",quote=FALSE,row.names=FALSE)
