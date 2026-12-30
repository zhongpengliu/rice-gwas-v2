# 输入为 03E 转出的临时 GT 面板。按完整面板填补，输出底表和无表头 VanRaden K。
suppressPackageStartupMessages(library(rMVP))
args <- as.integer(commandArgs(trailingOnly = TRUE))
n <- args[1]
m <- args[2]
jobs <- args[3]
stopifnot(as.character(packageVersion("rMVP")) == "1.0.6")
options(rMVP.OutputLog2File = FALSE, digits = 17)
cat("rMVP 1.0.6, Major, n =", n, "m =", m, "threads =", jobs, "\n")

MVP.Data(fileVCF = "panel.vcf", out = "mvp", type.geno = "char",
         SNP.impute = "Major", ncpus = jobs)
geno <- bigmemory::attach.big.matrix("mvp.geno.desc")
stopifnot(nrow(geno) == m, ncol(geno) == n)
K <- MVP.K.VanRaden(geno, priority = "memory", cpu = jobs)
stopifnot(nrow(K) == n, ncol(K) == n, all(is.finite(K)))
write.table(K, "vanraden_k.tsv", row.names = FALSE, col.names = FALSE, sep = "\t", quote = FALSE)
