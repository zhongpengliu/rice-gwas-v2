# 由 Pixi 激活 R 环境时加载，只使用本环境的库，避免用户已有的 R 包抢先加载。
export R_LIBS_USER="$CONDA_PREFIX/lib/R/library"
export R_LIBS_SITE="$CONDA_PREFIX/lib/R/library"
export R_LIBS="$CONDA_PREFIX/lib/R/library"
