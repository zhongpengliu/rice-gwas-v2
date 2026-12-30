# 读模拟 VCF，刻意遮掉一个基因型和一个表型，检验默认填补、MLM、FarmCPU 以及 CMplot。
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
base <- normalizePath(args[1], mustWork=TRUE)
data <- file.path(base,"data")
fmt <- file.path(base,"format")
src <- normalizePath("checks/sim/kernels", mustWork=TRUE)
spec <- scan(file.path(data,"truth.tsv"),what=character(),quiet=TRUE)
n <- as.integer(spec[1])
m <- as.integer(spec[3])
lead <- spec[4]
if (!dir.create(args[2])) stop("请指定未使用的输出目录")
out <- normalizePath(args[2], mustWork=TRUE)
setwd(out)
source(file.path(src,"rmvp_traits.R"))
suppressPackageStartupMessages(library(rMVP))
stopifnot(as.character(getRversion())=="4.2.3", as.character(packageVersion("rMVP"))=="1.0.6",
          as.character(packageVersion("bigmemory"))=="4.6.1", as.character(packageVersion("CMplot"))=="4.5.1",
          identical(formals(MVP.Data)$SNP.impute, "Major"))
for (p in c("data.table", "ggplot2", "pophelper", "lme4", "RColorBrewer")) {
    if (!requireNamespace(p, quietly=TRUE)) stop("缺少 R 包 ", p)
}
raw <- readLines(file.path(data,"demo.vcf"))
line <- which(!startsWith(raw,"#"))[1]
fields <- strsplit(raw[line],"\t")[[1]]
fields[10] <- "./."
raw[line] <- paste(fields, collapse="\t")
writeLines(raw, "input.vcf")
set.seed(2026)
MVP.Data(fileVCF="input.vcf", fileKin=FALSE, filePC=FALSE, out="mvp", ncpus=2)
g <- attach.big.matrix("mvp.geno.desc")
map <- read.table("mvp.geno.map", header=TRUE, stringsAsFactors=FALSE)
ids <- trimws(readLines("mvp.geno.ind"))
ph <- read.table(file.path(data,"demo.pheno"), col.names=c("FID","Taxa","Signal"))
ph$Signal[n] <- NA_real_
write.table(ph[n:1,2:3], "pheno.tsv", sep="\t", quote=FALSE, row.names=FALSE)
phe <- read_rmvp_traits("pheno.tsv", "Signal", ids)
stopifnot(identical(ids, phe$Taxa), is.na(phe$Signal[n]), sum(!is.na(phe$Signal))==n-1,
          identical(map[[1]], read.table(file.path(fmt,"demo.bim"))$V2),
          all(dim(g)==c(m,n)), !anyNA(g[,]))
major <- as.numeric(names(which.max(table(g[1,2:n]))))
stopifnot(g[1,1]==major)
write.table(g[,], "imputed.tsv", row.names=FALSE, col.names=FALSE, sep="\t")
pcs <- read.table(file.path(fmt,"pcs.eigenvec"))
stopifnot(identical(pcs$V2, ids))
cv <- as.matrix(pcs[,3:5])
K <- MVP.K.VanRaden(g, cpu=2)
stopifnot(all(dim(K)==c(n,n)), all(is.finite(K)))
set.seed(2026)
MVP(phe=phe, geno=g, map=map, K=K, CV.MLM=cv, nPC.MLM=0, priority="speed",
    ncpus=2, vc.method="BRENT", threshold=0.05, method="MLM", file.output="pmap", outpath=getwd())
set.seed(2026)
MVP(phe=phe, geno=g, map=map, CV.FarmCPU=cv, nPC.FarmCPU=0, priority="speed",
    ncpus=2, maxLoop=10, method.bin="static", threshold=0.05, method="FarmCPU", file.output="pmap", outpath=getwd())
for (model in c("MLM","FarmCPU")) {
    tab <- read.csv(paste0("Signal.",model,".csv"), check.names=FALSE)
    p <- tab[[ncol(tab)]]
    top <- tab[[1]][which.min(p)]
    cat(model,nrow(tab),top,min(p),"\n")
    stopifnot(nrow(tab)==m, !anyDuplicated(tab[[1]]), setequal(tab[[1]], map[[1]]),
              is.numeric(p), all(is.finite(p)), all(p>=0 & p<=1), top==lead)
}
CMplot::CMplot(data.frame(SNP=tab[[1]], Chromosome=tab[[2]], Position=tab[[3]], Signal=p),
              plot.type="m", file="pdf", file.output=TRUE, verbose=FALSE)
pdfs <- list.files(pattern="[.]pdf$")
stopifnot(length(pdfs)>0L, all(file.size(pdfs)>1000))
cat("PASS rmvp | major imputation",major,"|",n-1,"observed | MLM, FarmCPU, CMplot |",getwd(),"\n")
