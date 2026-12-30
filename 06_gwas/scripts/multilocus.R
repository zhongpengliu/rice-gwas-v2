# 06H/I 的共同接口。当前临时目录仅含本性状有效材料、ALT 剂量和通过分型筛选的标记。
# 调用 01 已安装的 GAPIT 4.1.0，正常结束后由 Python 按真实标记编号核对和汇总。
args <- commandArgs(TRUE)
method <- args[1]
out <- args[2]
seed <- as.integer(args[3])
maxsteps <- as.integer(args[4])
suppressPackageStartupMessages({library(data.table);library(GAPIT)})
stopifnot(packageVersion("GAPIT")=="4.1.0",method %in% c("BLINK","MLMM"))
setDTthreads(1)
set.seed(seed)
options(warn=1)
ns <- asNamespace("GAPIT")
design <- fread("observed.tsv",header=TRUE,colClasses=list(character="Sample_ID"),na.strings=NULL)
markers <- fread("map.tsv",header=TRUE,colClasses=list(character="Marker"))
n <- nrow(design)
m <- nrow(markers)
stopifnot(as.double(n)*m < 2^31)
y <- design$Value
pc <- as.matrix(design[,setdiff(names(design),c("Sample_ID","Value")),with=FALSE])
if (ncol(pc)==0L) pc <- matrix(numeric(),nrow=n,ncol=0L)
stopifnot(length(y)==n,nrow(pc)==n,all(is.finite(y)),all(is.finite(pc)),!anyDuplicated(design$Sample_ID),
          !anyDuplicated(markers$Marker),qr(cbind(1,pc,y))$rank==ncol(pc)+2L)
# 原始编号只用于交接，内部变量名避免 R 把冒号、纯数字、NA 等误当语法或缺失。
codes <- sprintf("v%09d",seq_len(m))
X <- matrix(NA_real_,n,m,dimnames=list(NULL,codes))
stream <- file("dose.bin","rb")
for (start in seq.int(1L,m,by=2048L)) {
    j <- start:min(m,start+2047L)
    vals <- readBin(stream,integer(),n=n*length(j),size=1L,signed=TRUE)
    stopifnot(length(vals)==n*length(j),all(vals>= -1L & vals<=2L))
    g <- matrix(as.numeric(vals),n,length(j))
    g[g<0] <- NA_real_
    stopifnot(all(colSums(is.na(g))==markers$Missing[j]),all(colSums(g,na.rm=TRUE)==markers$ALT_Count[j]))
    gaps <- which(is.na(g),arr.ind=TRUE)
    if(nrow(gaps)) g[gaps] <- colMeans(g,na.rm=TRUE)[gaps[,2]]
    stopifnot(all(is.finite(g)))
    X[,j] <- g
}
stopifnot(length(readBin(stream,integer(),n=1L,size=1L))==0L)
close(stream)
rm(g,vals)
cat("GAPIT",as.character(packageVersion("GAPIT")),method,"N",n,"M",m,"PC",ncol(pc),"seed",seed,"\n")
precision <- rep("DIRECT",m)
logp <- rep(NA_real_,m)
if (method=="BLINK") {
    # 与 GAPIT.Bus 的 Kansas 主检验同一个 Blink 内核。保留内部 P 和最终输出两列。
    Y <- data.frame(Taxa=sprintf("P%09d",seq_len(n)),Trait=y)
    GM <- data.frame(SNP=codes,Chromosome=markers$Chrom_ID,Position=markers$Position)
    CV <- if (ncol(pc)) as.data.frame(pc) else NULL
    fit <- get("Blink",ns)(Y=Y,GD=t(X),GM=GM,CV=CV,maxLoop=10L,file.output=FALSE,FDRcut=FALSE)
    result <- fit$GWAS
    stopifnot(nrow(result)==m,identical(as.character(result$SNP),codes),
              all(result$Chromosome==markers$Chrom_ID),all(result$Position==markers$Position))
    reported <- as.numeric(result$P.value)
    raw <- fit$myGLM$P[,ncol(fit$myGLM$P)]
    beta <- as.numeric(fit$Beta)
    precision[is.finite(raw) & is.finite(reported) & raw!=reported] <- "ENGINE_ADJUSTED"
    precision[is.finite(raw) & raw==0] <- "INTERNAL_FLOOR"
    # 记录最后一轮的协变量，复核单个 SNP 的效应和 reward 选择，不把协变量当作显著命中。
    cof <- as.integer(fit$seqQTN)
    stopifnot(!anyDuplicated(cof),all(cof>=1L & cof<=m),ncol(fit$myGLM$P)==ncol(pc)+length(cof)+1L)
    fwrite(data.frame(Marker=markers$Marker[cof]),file.path(out,"cofactors.tsv"),sep="\t",quote=FALSE)
    selected <- rep(NA_integer_,m)
    in_model <- cof
} else {
    # MLMM 使用 05C 的亲缘矩阵子集，不加人工对角项。按软件第一个最小 extBIC 选择模型。
    K <- as.matrix(fread("kinship.tsv",header=FALSE))
    stopifnot(all(dim(K)==c(n,n)),isSymmetric(K,check.attributes=FALSE),all(is.finite(K)))
    model <- get("mlmm_cof",ns)
    stopifnot(identical(names(formals(model)),c("Y","X","cofs","K","nbchunks","maxsteps","thresh")))
    fit <- model(Y=y,X=X,cofs=pc,K=K,nbchunks=2L,maxsteps=maxsteps,thresh=NULL)
    steps <- fit$step_table
    stopifnot(nrow(steps)>0,all(is.finite(steps$extBIC)),all(is.finite(steps$h2)),
              all(steps$h2>=0 & steps$h2<=1),all(steps$ncof>=0))
    best <- which.min(steps$extBIC)
    opt <- fit$opt_extBIC
    kept <- if (steps$ncof[best]>0L) as.character(opt$cof) else character()
    stopifnot(length(kept)==steps$ncof[best],all(kept %in% codes),!anyDuplicated(kept))
    index <- match(codes,as.character(opt$out$SNP))
    stopifnot(nrow(opt$out)==m,!anyNA(index),!anyDuplicated(index))
    reported <- raw <- as.numeric(opt$out$pval[index])
    beta <- as.numeric(opt$out$effect[index])
    selected <- as.integer(codes %in% kept)
    in_model <- match(kept,codes)
    selected_table <- data.frame(Marker=character(),Beta=numeric(),SE=numeric(),T=numeric(),DF=integer(),Log10_P=numeric())
    # 仅对能从原模型系数表核对 t 和自由度的入模标记复算下溢值。原始 0 单独保留。
    if (length(kept)) {
        idx <- match(kept,codes)
        z <- cbind(1,pc,X[,idx,drop=FALSE])
        cf <- opt$coef
        df <- n-ncol(z)
        stopifnot(df>0,qr(z)$rank==ncol(z),nrow(cf)==ncol(z))
        coeff <- tail(cf,length(idx))
        stopifnot(all(is.finite(coeff)),all(coeff[,2]>0),
                  isTRUE(all.equal(unname(coeff[,1]),beta[idx],tolerance=1e-10)),
                  isTRUE(all.equal(unname(coeff[,4]),raw[idx],tolerance=1e-10)))
        logp[idx] <- (log(2)+pt(-abs(coeff[,3]),df=df,log.p=TRUE))/log(10)
        stopifnot(all(is.finite(logp[idx])),all(abs(10^logp[idx]-raw[idx])<1e-9))
        precision[idx[raw[idx]==0 & logp[idx]<log10(.Machine$double.xmin)]] <- "LOG_T"
        selected_table <- data.frame(Marker=markers$Marker[idx],Beta=coeff[,1],SE=coeff[,2],
                                     T=coeff[,3],DF=df,Log10_P=logp[idx])
    }
    # 保留每步进出标记及实际选中行，内部临时编号不进入结果表。
    key <- sub("^[+-]","",as.character(steps$cof))
    map <- match(key,codes)
    stopifnot(all(!is.na(map) | key=="NA"))
    steps$cof <- ifelse(is.na(map),"NA",paste0(substr(steps$cof,1,1),markers$Marker[map]))
    steps$extBIC <- sprintf("%.17g",steps$extBIC)
    steps$Chosen <- as.integer(seq_len(nrow(steps))==best)
    fwrite(steps,file.path(out,"steps.tsv"),sep="\t",na="NA")
    fwrite(selected_table,file.path(out,"selected.tsv"),sep="\t",quote=FALSE)
    cat("extBIC",as.character(steps$step_[best]),"selected",length(kept),"\n")
}
stopifnot(length(beta)==m,length(raw)==m,length(reported)==m)
# 入模标记本身有回归系数。其余标记若可由最终设计矩阵精确重建，就没有独立的条件效应。
# 分块检验投影残差，保留软件的原始数值。可逆的 GLS 白化变换不影响线性相关关系。
if (length(in_model)) {
    design_qr <- qr(cbind(1,pc,X[,in_model,drop=FALSE]))
    stopifnot(design_qr$rank==1L+ncol(pc)+length(in_model))
    for (start in seq.int(1L,m,by=2048L)) {
        ix <- setdiff(start:min(m,start+2047L),in_model)
        if (!length(ix)) next
        block <- X[,ix,drop=FALSE]
        residual <- qr.resid(design_qr,block)
        singular <- colSums(residual^2)<=.Machine$double.eps*pmax(1,colSums(block^2))
        precision[ix[singular]] <- "MODEL_COLLINEAR"
    }
    cat("Non-estimable conditional effects",sum(precision=="MODEL_COLLINEAR"),"\n")
}
num <- function(v) sprintf("%.17g",v)
fwrite(data.frame(Marker=markers$Marker,Beta=num(beta),Raw_P=num(raw),Engine_P=num(reported),
                  Log10_P=num(logp),Precision=precision,Selected=selected),
       "result.tsv",sep="\t",na="NA",quote=FALSE)
