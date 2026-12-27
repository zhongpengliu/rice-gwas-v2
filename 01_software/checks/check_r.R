# 在 Pixi 的对应 R 环境检查库路径、版本和动态库。无数据输入，不拟合模型。
env <- commandArgs(trailingOnly=TRUE)[1]
here <- normalizePath(file.path(".pixi", "envs", env))
stopifnot(normalizePath(R.home())==file.path(here,"lib/R"),
  all(Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","NUMEXPR_NUM_THREADS"))=="1"))
expected <- switch(env,
  rmvp   = c(rMVP="1.0.6", bigmemory="4.6.1", CMplot="4.5.1", lme4="1.1.35.1"),
  mrmlm  = c(mrMLM="5.1.1", Rcpp="1.1.2", bigmemory="4.6.6", abess="0.4.10",
             ncvreg="3.16.0", coin="1.4.6", gaston="1.6", BEDMatrix="2.0.4"),
  gapit  = c(GAPIT="4.1.0", EMMREML="3.1", lme4="2.0.6"),
  stop("未知的 R 环境"))
lib <- normalizePath(file.path(here, "lib/R/library"))
stopifnot(identical(normalizePath(.libPaths()), lib))
for (pkg in names(expected)) {
  stopifnot(requireNamespace(pkg, quietly=TRUE),
            as.character(packageVersion(pkg)) == expected[[pkg]],
            normalizePath(dirname(find.package(pkg))) == lib)
}
if (env == "mrmlm") stopifnot(all(c("Kbm","LMM_bm","ebayes_EM") %in% getNamespaceExports("mrMLM")))
if (env == "gapit") stopifnot("Multi_iter" %in% names(formals(GAPIT::GAPIT)))
cat("PASS", env, "R", as.character(getRversion()), paste(names(expected), expected, collapse=" "), "\n")
