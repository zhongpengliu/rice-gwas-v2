# 输入当前性状的观测长表。输出 REML 方差、收敛状态和带截距的材料预测值。
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(lme4))
stopifnot(length(args)==1L, args[1] %in% c("random","fixed"))
d <- read.delim("long.tsv", colClasses=c("factor","factor","numeric"))
stopifnot(!anyNA(d), all(is.finite(d$Value)), nlevels(d$Site)>1L)
formula <- if(args[1]=="random") Value ~ (1|Line) + (1|Site) else Value ~ Site + (1|Line)
opts <- options(digits=17)
fit <- tryCatch(lmer(formula, data=d, REML=TRUE), error=function(e) {
  message(conditionMessage(e))
  NULL
})
state <- "FIT_ERROR"
vg <- ve <- vs <- NA_real_
if(!is.null(fit)) {
  stopifnot(nobs(fit)==nrow(d), isREML(fit))
  vg <- as.numeric(VarCorr(fit)$Line)
  if(args[1]=="random") vs <- as.numeric(VarCorr(fit)$Site)
  ve <- sigma(fit)^2
  diag <- fit@optinfo$conv
  state <- if(isSingular(fit)) "SINGULAR" else if(!isTRUE(diag$opt==0) ||
    length(diag$lme4$messages)>0 || length(fit@optinfo$warnings)>0) "NONCONVERGED" else "OK"
  if(!all(is.finite(c(vg,ve))) || vg<=0 || ve<=0) state <- "SINGULAR"
  if(state=="OK") {
    # 固定环境下以每个环境等权的均值为基线。随机环境下使用总体截距。
    base <- unname(fixef(fit)[1])
    if(args[1]=="fixed") base <- base + sum(fixef(fit)[-1])/nlevels(d$Site)
    u <- ranef(fit)$Line
    pred <- data.frame(Line=rownames(u), Estimate=base + u[[1]])
    stopifnot(all(is.finite(pred$Estimate)))
    write.table(pred,"prediction.tsv",sep="\t",row.names=FALSE,quote=FALSE)
  }
}
write.table(data.frame(State=state,VG=vg,VE=ve,VSite=vs),"diagnosis.tsv",sep="\t",row.names=FALSE,quote=FALSE)
