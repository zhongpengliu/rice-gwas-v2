# 04C 所有材料按 04A 的原始 ID 顺序输出。读取设计和 04B 诊断，不访问标记。
args <- commandArgs(trailingOnly=TRUE)
out <- args[5]
jobs <- as.integer(args[6])
kv <- strsplit(args[-(1:6)], "=", fixed=TRUE)
opt <- setNames(as.numeric(vapply(kv, "[", "", 2)), vapply(kv, "[", "", 1))
read_tab <- function(path) {
    read.delim(path, check.names=FALSE, colClasses="character", na.strings=NULL,
               comment.char="", quote="\"", fileEncoding="UTF-8", fill=FALSE)
}
write_tab <- function(x, filename) {
    name <- file.path(out, filename)
    if (file.exists(name)) stop("已有输出 ", name)
    write.table(x, name, sep="\t", row.names=FALSE, na="NA", qmethod="double", fileEncoding="UTF-8")
}
# 不让 R 自动把 001、1、NA 三个样本 ID 转换为数字或缺失。
raw <- read_tab(args[1])
plan <- read_tab(args[2])
cols <- read_tab(args[3])
notes <- read_tab(args[4])
ids <- raw$Sample_ID
stopifnot(nrow(raw)>0, !anyDuplicated(ids), !anyDuplicated(cols$Source_Column),
          identical(names(raw)[-(1:2)],cols$Source_Column),
          setequal(plan$Source_Column,cols$Source_Column))
Y <- as.matrix(raw[,-(1:2),drop=FALSE])
miss <- Y=="NA"
Y[miss] <- NA_character_
storage.mode(Y) <- "double"
stopifnot(all(is.finite(Y[!miss])))
if (any(plan$Method=="BLUP") && !requireNamespace("lme4",quietly=TRUE)) stop("缺少 lme4")
fmt <- function(x) ifelse(is.finite(x),sprintf("%.17g",x),"NA")

# 与 lm(y ~ Environment + Sample_ID) 等价。先消去材料均值，只解环境子矩阵。
# 目标为每个材料在全部已选环境等权时的调整均值。SE 采用同方差加性模型。
blue <- function(y) {
    p <- ncol(y)
    mask <- 1 * is.finite(y)
    n <- rowSums(mask)
    m <- rowMeans(y,na.rm=TRUE)
    w <- mask / n
    g <- diag(colSums(mask)) - crossprod(mask,w)
    h <- colSums(y-m,na.rm=TRUE)
    g <- g[-1,-1,drop=FALSE]
    if (qr(g)$rank!=p-1) stop("DISCONNECTED_DESIGN")
    inverse <- solve(g)
    beta <- c(0, inverse %*% h[-1])
    adjusted <- m - drop(w %*% beta) + mean(beta)
    df <- sum(n)-length(n)-p+1
    if (df<1) stop("NO_RESIDUAL_DF")
    res <- sweep(y-adjusted,2,beta-mean(beta),"-")
    s2 <- sum(res^2,na.rm=TRUE)/df
    d <- (1/p-w)[,-1,drop=FALSE]
    se <- sqrt(pmax(0,s2*(1/n+rowSums((d %*% inverse)*d))))
    list(value=adjusted, se=se, h2=NA_real_, variance=NA_real_, error=s2)
}

# 环境固定，材料随机。无观测的材料不会进入拟合或得到群体均值。
blup <- function(y) {
    ij <- which(is.finite(y),arr.ind=TRUE)
    d <- data.frame(Value=y[ij],Env=factor(ij[,2]),Line=factor(ij[,1]))
    warn <- character()
    fit <- withCallingHandlers(
        lme4::lmer(Value ~ Env + (1|Line),data=d,REML=TRUE),
        warning=function(w) {
            warn <<- c(warn,conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    if (lme4::isSingular(fit)) stop("SINGULAR")
    conv <- fit@optinfo$conv
    if (!isTRUE(conv$opt==0) || length(conv$lme4$messages) ||
        (!is.null(conv$lme4$code) && !isTRUE(conv$lme4$code==0)) || length(warn)) {
        stop(paste("FIT_WARNING",paste(c(conv$lme4$messages,warn),collapse=" | ")))
    }
    shifts <- lme4::ranef(fit)$Line
    env <- model.matrix(~Env,data.frame(Env=factor(seq_len(ncol(y)))))
    mu <- mean(env %*% lme4::fixef(fit))
    pred <- mu+shifts[match(as.character(seq_len(nrow(y))),rownames(shifts)),1]
    v <- as.numeric(lme4::VarCorr(fit)$Line[1,1])
    e <- sigma(fit)^2
    # H² 是基于每份材料观测环境数调和均值的近似量，残差包含未分离的互作。
    h2 <- v/(v+e*mean(1/rowSums(is.finite(y))))
    list(value=pred,se=NA_real_,h2=h2,variance=v,error=e)
}

one_trait <- function(id) {
    spec <- plan[plan$Trait_ID==id,,drop=FALSE]
    method <- spec$Method[1]
    src <- spec$Source_Column
    x <- Y[,src,drop=FALSE]
    quality <- cols[match(src,cols$Source_Column),]
    n <- rowSums(is.finite(x))
    ok <- n>0
    n_obs <- sum(ok)
    coverage <- n_obs/length(ids)
    repeat_fraction <- if(n_obs) sum(n>=2)/n_obs else 0
    overlap <- corr <- h2 <- vg <- ve <- NA_real_
    val <- se <- rep(NA_real_,length(ids))
    hold <- caution <- character()
    status <- "NOT_FITTED"
    multi <- method %in% c("BLUE","BLUP")
    if (method=="pending") hold <- "PLAN_PENDING"
    if (spec$Type[1]!="continuous") hold <- c(hold,"TYPE_REVIEW")
    if (any(nzchar(quality$Hold))) hold <- c(hold,quality$Hold)
    if (n_obs<opt["min_samples"]) hold <- c(hold,"LOW_N")
    if (!multi) {
        hold <- c(hold,quality$Single_Fail)
        if (method %in% c("raw","precomputed")) {
            val <- x[,1]
            status <- "OBSERVED"
        }
    } else {
        if (ncol(x)<opt["min_environments"]) hold <- c(hold,"FEW_ENV")
        if (any(spec$Unit=="UNKNOWN") || length(unique(spec$Unit))!=1) hold <- c(hold,"UNIT_UNCONFIRMED")
        if (any(spec$Environment=="UNKNOWN") || anyDuplicated(spec[c("Year","Environment")])>0)
            hold <- c(hold,"ENV_UNCONFIRMED")
        if (coverage<opt["min_coverage"]) hold <- c(hold,"LOW_COVERAGE")
        if (repeat_fraction<opt["min_repeat_fraction"]) hold <- c(hold,"LOW_REPLICATION")
        ii <- notes$Trait_ID==id & notes$Reason %in% c("DUPLICATE_ENV","FIXED_OFFSET")
        hold <- c(hold,notes$Reason[ii])
        if (ncol(x)>1) {
            pairs <- lower.tri(matrix(0,ncol(x),ncol(x)))
            overlap <- min(crossprod(1*is.finite(x))[pairs])
            if (overlap<opt["min_overlap"]) hold <- c(hold,"LOW_OVERLAP")
            rs <- if (nrow(x)<2) NA_real_ else suppressWarnings(cor(x,use="pairwise.complete.obs"))[pairs]
            if (!all(is.finite(rs))) {
                hold <- c(hold,"UNDEFINED_CORRELATION")
            } else {
                corr <- mean(rs)
                if (corr<opt["review_correlation"]) caution <- c(caution,"LOW_CORRELATION")
            }
        }
    }
    hold <- unique(unlist(strsplit(hold[nzchar(hold)],";",fixed=TRUE)))
    if (multi && !length(hold)) {
        z <- x[ok,,drop=FALSE]
        if (spec$Scale[1]=="zscore") z <- scale(z)
        fit <- tryCatch(if(method=="BLUE") blue(z) else blup(z),error=identity)
        if (inherits(fit,"error")) {
            status <- "FIT_FAILED"
            hold <- c(hold,gsub("[\n\t\r]+"," ",conditionMessage(fit)))
        } else if (length(fit$value)!=n_obs || !all(is.finite(fit$value)) ||
                   (method=="BLUE" && !all(is.finite(fit$se)))) {
            status <- "FIT_FAILED"
            hold <- c(hold,"INVALID_ESTIMATE")
        } else {
            status <- "OK"
            val[ok] <- fit$value
            se[ok] <- fit$se
            h2 <- fit$h2
            vg <- fit$variance
            ve <- fit$error
            if (is.finite(h2) && h2<opt["review_h2"]) caution <- c(caution,"LOW_H2")
        }
    }
    if (any(is.finite(val)) && length(unique(val[is.finite(val)]))<2) hold <- c(hold,"NO_VARIATION")
    role <- spec$Planned_Role[1]
    if (length(hold)) role <- "REVIEW_ONLY"
    if (length(caution) && role=="PRIMARY") role <- "SENSITIVITY"
    reason <- paste(unique(c(hold,caution)),collapse=";")
    flags <- unlist(strsplit(quality$Flags,";",fixed=TRUE))
    if (any(spec$Unit=="UNKNOWN")) flags <- c(flags,"UNIT_UNKNOWN")
    flags <- paste(unique(flags[nzchar(flags)]),collapse=";")
    if (role=="REVIEW_ONLY" && reason=="") reason <- "PLANNED_REVIEW"
    model <- data.frame(Trait_ID=id,Method=method,Scale=spec$Scale[1],Type=spec$Type[1],
         Direction=spec$Direction[1],Unit=if(spec$Scale[1]=="zscore") "SD" else paste(unique(spec$Unit),collapse="|"),
         Planned_Role=spec$Planned_Role[1],Role=role,Reason=reason,Fit=status,Flags=flags,Environments=ncol(x),
         Observed=n_obs,Valid=sum(is.finite(val)),Coverage=fmt(coverage),Repeated=fmt(repeat_fraction),
         Min_Overlap=fmt(overlap),Mean_Correlation=fmt(corr),H2=fmt(h2),Var_Line=fmt(vg),Var_Residual=fmt(ve))
    # 原值和预计算值无须再做十进制转换，沿用 04A 的原始数值文本和缺失码。
    exported <- if (method %in% c("raw","precomputed")) raw[[src[1]]] else fmt(val)
    estimates <- data.frame(Trait_ID=id,Sample_ID=ids,Value=exported,N_Env=n,SE=fmt(se))
    sources <- spec[c("Trait_ID","Source_Column","Year","Environment","Unit","Method")]
    sources$N <- colSums(is.finite(x))
    sources$Used <- status %in% c("OBSERVED","OK")
    list(model=model,estimates=estimates,sources=sources)
}

targets <- unique(plan$Trait_ID)
result <- parallel::mclapply(targets,one_trait,mc.cores=min(jobs,length(targets)),mc.set.seed=FALSE)
if (!all(vapply(result,function(x)is.list(x) && length(x)==3,logical(1)))) stop("性状计算发生非模型错误")
combine <- function(key) do.call(rbind,lapply(result,"[[",key))
write_tab(combine("model"),"models.tsv")
write_tab(combine("sources"),"sources.tsv")
write_tab(combine("estimates"),"estimates.tsv")
