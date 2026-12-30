# 在项目根目录执行 source activate.sh。只激活已有的 01 工作流环境。
if [[ ! -f 01_software/pixi.toml || ! -d 01_software/.pixi/envs/workflow ]]; then
    echo '请进入项目根目录，确认 01_software 已安装 workflow 环境。' >&2
    return 1
fi
# 测试工作区和历史版本也复用实际安装目录。
rice_software=$(cd 01_software/.pixi && pwd -P) || return 1
rice_software=${rice_software%/.pixi}
rice_hook=$("$rice_software/bin/pixi" shell-hook -m "$rice_software/pixi.toml" \
    -e workflow -s bash --as-is --offline --no-config) || return 1
eval "$rice_hook" || return 1
unset rice_hook rice_software
# 同时保护交互式 Snakemake 和继承当前环境的 Slurm 作业。
export PYTHONDONTWRITEBYTECODE=1
