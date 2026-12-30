# 固定输入和种子，分别调用原始 BLINK Kansas 与 MLMM 接口。检查缺失及错序样本。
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
stopifnot(as.character(getRversion())=="4.4.3", as.character(packageVersion("GAPIT"))=="4.1.0",
          as.character(packageVersion("EMMREML"))=="3.1", "Multi_iter" %in% names(formals(GAPIT::GAPIT)))
library_dir <- dirname(find.package("GAPIT"))
panel <- file.path(fmt, "demo")
phe <- read.table(file.path(data,"demo.pheno"), col.names=c("FID","Taxa","Signal"))
pcs <- read.table(file.path(fmt,"pcs.eigenvec"), col.names=c("FID","Taxa","PC1","PC2","PC3"))
stopifnot(identical(phe$Taxa, pcs$Taxa))
phe$Signal[n] <- NA_real_
write.table(phe[,2:3], "pheno.tsv", sep="\t", quote=FALSE, row.names=FALSE)
write.table(pcs[n:1,2:5], "pc.tsv", sep="\t", quote=FALSE, row.names=FALSE)
write.table(pcs[,1:2], "ids.tsv", sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
chr <- seq_len(as.integer(spec[2]))
writeLines(paste(chr,chr,sep="\t"),"chrom.map")
reader <- file.path(src,"gapit_input.R")
source(reader)
bad <- pcs
bad$Taxa[3] <- bad$Taxa[2]
stopifnot(inherits(try(align_rows(bad,phe$Taxa),silent=TRUE),"try-error"))
g <- gapit_input(panel,"pheno.tsv","pc.tsv","Signal",library_dir,out)
stopifnot(identical(g$CV$Taxa,phe$Taxa),sum(!is.na(g$Y$Signal))==n-1,all(dim(g$X)==c(n,m)))
# 与历史模拟用例相同的正定 K 构造；两个模型都接收同一组三列外部 PC。
z <- scale(g$X)
K <- tcrossprod(z)/ncol(z) + diag(0.05,nrow(z))
write.table(K,"K.tsv",sep="\t",row.names=FALSE,col.names=FALSE,quote=FALSE)
dir.create("blink")
dir.create("mlmm")
rscript <- file.path(R.home("bin"), "Rscript")
b <- system2(rscript,c("--vanilla",file.path(src,"run_blink.R"),panel,"pheno.tsv",file.path(out,"chrom.map"),
                       "pc.tsv","Signal",file.path(out,"blink"),2026,library_dir,reader))
if (b!=0L) stop("BLINK 执行失败")
status <- system2(rscript,c("--vanilla",file.path(src,"run_mlmm.R"), panel,"pheno.tsv","pc.tsv",
                       "K.tsv","ids.tsv","Signal",file.path(out,"mlmm"),2026,library_dir,reader))
if (status!=0L) stop("MLMM 执行失败")
blink <- read.csv("blink/BLINK.Kansas.Signal.csv")
mlmm <- read.delim("mlmm/mlmm.tsv")
selected <- read.delim("mlmm/selected.tsv")
check_model <- function(label,snps,p) {
    top <- snps[which.min(p)]
    cat(label, length(snps), top, min(p),"\n")
    stopifnot(length(p)==m, setequal(snps,g$bim$V2), !anyDuplicated(snps),
              all(is.finite(p)), all(p>=0 & p<=1), top==lead)
}
check_model("BLINK", blink$SNP, blink$P.value)
check_model("MLMM", mlmm$SNP, mlmm$pval)
stopifnot(lead %in% selected$SNP)
cat("PASS gapit | selected:", paste(selected$SNP, collapse=","), "|", out,"\n")
