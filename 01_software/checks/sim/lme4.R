# 验证 lme4 的 REML 和按 ID 返回随机效应。新输出目录为唯一参数。
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
if (!dir.create(args[1])) stop("请指定未使用的输出目录")
setwd(args[1])
suppressPackageStartupMessages(library(lme4))
for (n in c(39L, 71L)) {
  set.seed(739+n)
  ids <- c("007","7",paste0("G",seq_len(n-2)))
  truth <- setNames(rnorm(n,sd=2), ids)
  dat <- expand.grid(ID=ids, site=c("Site1","Site2","Site3"),stringsAsFactors=FALSE)
  dat$y <- 8 + truth[dat$ID] + ifelse(dat$site=="Site2",1,0) + rnorm(nrow(dat),sd=0.5)
  dat$y[seq(3,nrow(dat),by=17)] <- NA_real_
  fit <- lmer(y ~ site + (1|ID),data=dat,REML=TRUE)
  revfit <- lmer(y ~ site + (1|ID),data=dat[nrow(dat):1,],REML=TRUE)
  pred <- ranef(fit)$ID
  second <- ranef(revfit)$ID
  stopifnot(nobs(fit)==sum(is.finite(dat$y)),isREML(fit),!isSingular(fit),
            is.null(fit@optinfo$conv$lme4$messages),is.null(revfit@optinfo$conv$lme4$messages),
            fit@optinfo$conv$opt==0,revfit@optinfo$conv$opt==0,setequal(rownames(pred),ids),
            setequal(rownames(second),ids),all(is.finite(pred[ids,1])),
            cor(pred[ids,1],truth)>0.9,max(abs(pred[ids,1]-second[ids,1])) < 1e-5)
  write.table(data.frame(ID=ids,pred=pred[ids,1],truth=truth),
              paste0("estimate_",n,".tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  cat("PASS lme4",as.character(packageVersion("lme4")),"N",n,"observations",nobs(fit),
      "corr",cor(pred[ids,1],truth),"max reorder difference",max(abs(pred[ids,1]-second[ids,1])),"\n")
}

# 零随机截距的平衡模拟。分组内波动相同，组间均值完全一致，必须报告边界拟合。
s <- expand.grid(ID=paste0("g",1:14), rep=1:4)
s$y <- c(-1,1,-1,1)[s$rep]
boundary <- lmer(y ~ 1 + (1|ID), data=s, REML=TRUE)
stopifnot(isSingular(boundary))
cat("PASS singular boundary flagged | no successful variance claim\n")
s$ID <- "only_group"
bad <- try(lmer(y ~ 1 + (1|ID), data=s, REML=TRUE),silent=TRUE)
stopifnot(inherits(bad,"try-error"))
cat("PASS invalid one-group design refused\n")
