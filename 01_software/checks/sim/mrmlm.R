# 独立验收 BLUPmrMLM。调用 v4.9.1 原始筛选、方差拟合和两轮经验贝叶斯检验。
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
stopifnot(as.character(getRversion())=="4.3.3")
expected <- c(mrMLM="5.1.1", Rcpp="1.1.2", BH="1.90.0.1", bigmemory="4.6.6",
              abess="0.4.10", ncvreg="3.16.0", coin="1.4.6", gaston="1.6", BEDMatrix="2.0.4")
for (p in names(expected)) {
  stopifnot(requireNamespace(p, quietly=TRUE), as.character(packageVersion(p))==expected[[p]])
}
stopifnot(all(c("Kbm","LMM_bm","ebayes_EM") %in% getNamespaceExports("mrMLM")))
phe <- read.table(file.path(data,"demo.pheno"), col.names=c("FID","Taxa","Signal"))
traits <- file.path(out,"traits.tsv")
write.table(phe[,2:3], traits, sep="\t", quote=FALSE, row.names=FALSE)

# 原版参数。全部模拟标记、LOD 3、搜索半径 20 kb、固定种子，串行选择。
result <- system2(file.path(R.home("bin"),"Rscript"),
                  c("--vanilla", file.path(src,"run_blupmrmlm.R"), file.path(src,"blup_model.R"),
                    file.path(fmt,"demo"), traits, "Signal", out, m, 3, 20, 2026, 1))
if (result!=0L) stop("BLUPmrMLM 运行失败")
tab <- read.csv(file.path(out, "intermediate.csv"))
hits <- read.csv(file.path(out, "final_results.csv"))
markers <- read.table(file.path(fmt,"demo.bim"))$V2
print(hits)
stopifnot(identical(tab$SNP, markers), nrow(tab)==m, all(tab$Status=="OK"),
          all(is.finite(tab$P)), all(tab$P>=0 & tab$P<=1), all(tab$Variance_Fit=="CONVERGED"),
          lead %in% hits$SNP, !anyDuplicated(hits$SNP),
          all(is.finite(hits$Effect)), all(hits$LOD>=3))
cat("PASS mrmlm |", nrow(tab), "tests |", nrow(hits), "selected |", out,"\n")
