# 06N 的单性状计算。参数依次为原算法文件、05G PLINK 前缀、已对齐的表型表。
# 全部结果先写当前临时目录。退出后由 Python 核对、压缩并登记。
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L, as.character(packageVersion("mrMLM")) == "5.1.1")
source(args[1])
set.seed(2026L)
prefix <- args[2]
map <- data.table::fread(paste0(prefix, ".bim"), header=FALSE, colClasses=list(character=2))
bed <- BEDMatrix::BEDMatrix(prefix, simple_names=TRUE)
phe <- read.delim(args[3], colClasses="character", check.names=FALSE, quote="", na.strings=NULL)
# BEDMatrix 推断行名时可能把文字 NA 或前导零当作数值/缺失。FAM 保持原始文本，按行号取 BED。
fam <- read.table(paste0(prefix, ".fam"), header=FALSE, colClasses="character",
                  na.strings=NULL, quote="", comment.char="")
stopifnot(ncol(fam)==6L, nrow(bed)==nrow(fam), identical(fam$V2, phe$Sample_ID),
          identical(colnames(bed), map$V2))
use <- phe$Value != "NA"
y <- as.matrix(as.numeric(phe$Value[use]))
g <- as.matrix(bed[use, , drop=FALSE]) - 1
variable <- variable_markers(g)
g[is.na(g)] <- 0
stopifnot(nrow(g)>=15L, any(variable), all(is.finite(y)), var(y)[1]>0)
cat("N",nrow(g),"SNPs",ncol(g),"mrMLM",as.character(packageVersion("mrMLM")),"\n")

# 沿用 v4.9.1 的原生 Kbm、AI-REML、LMM_bm。各染色体的选择用同一完整表型。
big <- bigmemory::as.big.matrix(g, type="double")
kin <- mrMLM::Kbm(big@address)
kin <- kin / mean(diag(kin))
stopifnot(all(is.finite(kin)))
vc <- gaston::lmm.aireml(Y=y, X=matrix(1, nrow(g), 1), K=list(kin),
                         EMsteps=3L, verbose=FALSE, get.P=TRUE)
eps <- formals(gaston::lmm.aireml)$eps
fit <- variance_fit(vc$norm_grad, eps)
if (!all(is.finite(c(vc$tau,vc$sigma2)))) fit <- "UNVERIFIED"
cat("variance",fit,"gradient",vc$norm_grad,"tolerance",eps,"\n")
write_tsv <- function(data, name) write.table(data, name, sep="\t", quote=FALSE, row.names=FALSE)
scalar <- function(x) if (is.numeric(x) && length(x)==1 && is.finite(x)) x else NA_real_
screened <- selected <- NA_integer_
if (fit == "CONVERGED") {
    scan <- mrMLM::LMM_bm(big@address, vc$P, as.matrix(vc$Py), vc$tau)
    tests <- marker_tests(scan$snp_eff, scan$var_snp, variable)
    ok <- tests$Status=="OK"
    tests$Beta <- ifelse(ok, as.numeric(scan$snp_eff), NA_real_)
    tests$SE <- sqrt(ifelse(ok, as.numeric(scan$var_snp), NA_real_))
    idx <- screen_markers(tests$P, map$V1, map$V4, radius_kb=20)
    chosen <- idx[select_by_chr(g[,idx,drop=FALSE], map$V1[idx], y)]
    screened <- length(idx)
    selected <- length(chosen)
    hits <- blup_hits(y, g[,chosen,drop=FALSE], min_lod=3)
    stage <- rep("NOT_SCREENED", ncol(g))
    stage[idx] <- "SCREENED"
    stage[chosen] <- "SELECTED"
    final <- chosen[hits$index]
    stage[final] <- "HIT"
    write_tsv(data.frame(SNP=map$V2, tests, Stage=stage), "scan.tsv")
    write_tsv(data.frame(SNP=map$V2[final], Effect=hits$effect, LOD=hits$lod), "final.tsv")
}
write_tsv(data.frame(Fit=fit, Iterations=scalar(vc$niter), Gradient=scalar(vc$norm_grad),
                     Tolerance=scalar(eps), Screened=screened, Selected=selected), "fit.tsv")
