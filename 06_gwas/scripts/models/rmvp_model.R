# 06K 和 06M 的原生模型入口。输入为完整底表、06A 表型和 PC、按实测分型筛选的行号。
# 每次只处理一个性状。输出含原始标记 ID、ALT 效应、标准误和 P 值。
suppressPackageStartupMessages(library(rMVP))
stopifnot(as.character(packageVersion("rMVP")) == "1.0.6")
args <- commandArgs(trailingOnly=TRUE)
method <- args[1]
options(rMVP.OutputLog2File=FALSE, digits=17)
set.seed(2026)
if (method == "import") {
    MVP.Data(fileVCF="panel.vcf", out="mvp", type.geno="char", SNP.impute="Major",
             fileKin=FALSE, filePC=FALSE, ncpus=1)
    quit(save="no")
}
stopifnot(method %in% c("MLM","FarmCPU"))
src <- args[2]
trait <- args[3]
# 读为字符，避免 001、1 和 NA 等样本号被转换。
tab <- function(path) read.delim(path, colClasses="character", na.strings=character(),
                              quote="", comment.char="", check.names=FALSE, fill=FALSE)
ids <- readLines(file.path(src, "mvp.geno.ind"))
y <- tab(args[4])
x <- tab(args[5])
stopifnot(identical(y[[1]], ids), identical(x[[1]], ids),
          identical(x[[2]], rep("1", length(ids))), trait %in% colnames(y))
value <- y[[trait]]
ok <- value != "NA"
phe <- data.frame(Taxa=ids, Trait=rep(NA_real_, length(ids)))
phe$Trait[ok] <- as.numeric(value[ok])
stopifnot(all(is.finite(phe$Trait[ok])), identical(ids[ok], readLines("observed.txt")))
cv <- NULL
if (ncol(x) > 2L) {
    cv <- as.matrix(x[, -(1:2), drop=FALSE])
    storage.mode(cv) <- "double"
    stopifnot(all(is.finite(cv)))
    # MVP 1.0.6 删除表型缺失行时用 cv[rows, ]，单个 PC 会降为向量。
    # 只保留矩阵维度，让求解器与多个 PC 时收到相同类型的输入。
    if (ncol(cv)==1L && any(!ok)) {
        "[.rmvp_pc" <- function(x,i,j,...,drop=FALSE) unclass(x)[i,j,...,drop=FALSE]
        class(cv) <- c("rmvp_pc",class(cv))
    }
}

# big.matrix 对应 m × n 个 ALT 剂量；只选位点，不预先删除表型缺失的列。
g <- bigmemory::attach.big.matrix("mvp.geno.desc", backingpath=src)
map <- data.table::fread(file.path(src,"mvp.geno.map"), data.table=FALSE, nThread=1,
                         colClasses=c("character","numeric","numeric","character","character"))
selected <- scan("keep.txt", what=integer(), quiet=TRUE)
stopifnot(nrow(map)==nrow(g), ncol(g)==length(ids), length(selected)>0L,
          !is.unsorted(selected, strictly=TRUE), min(selected)>0L, max(selected)<=nrow(g))
if (length(selected) != nrow(map)) {
    g <- bigmemory::deepcopy(g, rows=selected)
    map <- map[selected, , drop=FALSE]
}
cat("rMVP",as.character(packageVersion("rMVP")), method, "trait",trait,"N",sum(ok),
    "markers",nrow(map),"PCs",ncol(x)-2L,"\n")
# MVP() 以非缺失表型选择个体，K 及外部 PC 同步取相同的行列。
if (method == "MLM") {
    K <- as.matrix(data.table::fread(file.path(src,"vanraden_k.tsv"), header=FALSE, nThread=1))
    stopifnot(nrow(K)==length(ids), ncol(K)==length(ids), all(is.finite(K[ok, ok])))
    fit <- MVP(phe=phe, geno=g, map=map, method="MLM", CV.MLM=cv, nPC.MLM=0,
               vc.method="BRENT", K=K, priority="speed", ncpus=1,
               threshold=0.05, file.output=FALSE)
    result <- fit$mlm.results
} else {
    fit <- MVP(phe=phe, geno=g, map=map, method="FarmCPU", CV.FarmCPU=cv, nPC.FarmCPU=0,
               method.bin="static", maxLoop=10, priority="speed", ncpus=1,
               threshold=0.05, file.output=FALSE)
    result <- fit$farmcpu.results
}
stopifnot(identical(fit$map[[1]], map[[1]]), nrow(result)==length(selected),
          identical(colnames(result), c("Effect","SE",paste0("Trait.",method))))
data.table::fwrite(data.frame(SNP=map[[1]], Beta=result[,1], SE=result[,2], P=result[,3]),
                   file="native.tsv", sep="\t", quote=FALSE, na="NA", nThread=1)
