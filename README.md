# Rice GWAS 2.2.0

本版提供已复用的 01 软件环境定义和重新设计的 02 输入管理。先回答三个问题。参考坐标能否对应，原始测量能否追溯，材料编号能否精确匹配。每条命令只做一步。03 到 07 只有预留目录。

| 平级模块 | 用途 | 本版范围 |
|---|---|---|
| [01_software](01_software/README.md) | Pixi 环境、工具版本和检查 | 沿用 2.0.2 |
| [02_inputs](02_inputs/README.md) | 参考、基因型、表型及样本交接 | 02A 至 02D |
| 03_genotype_qc | 基因型质控 | 预留 |
| 04_phenotype_qc | 表型质控 | 预留 |
| 05_population | 群体结构 | 预留 |
| 06_gwas | 关联分析 | 预留 |
| 07_delivery | 结果交付 | 预留 |

`common/` 只放共享读表、路径、配置和序列检查逻辑。`tests/` 只产生临时模拟数据。输入和结果都放在程序外的数据目录。

## 使用

需要 Linux、可执行的 `/usr/bin/python3` 以及与本版 01 一致、已经安装的 Pixi 工作区。仓库只含软件定义和配方。没有随附本地专用软件包、环境、数据库或研究数据。已经部署的环境可直接复用，无需再安装。新机器请先看 [01 的部署前提](01_software/README.md)。

1. 依照 [02 输入说明](02_inputs/README.md) 准备参考、面板或研究目录。
2. 在部署副本的 `project.yaml` 填写数据根目录、Pixi 程序和已安装的 `01_software/pixi.toml` 三个绝对路径。每行一个值，不加引号。不要把私有部署路径提交到公共仓库。也可保留模板并用 `./gwas --project /path/to/project.local.yaml 02A Ref r1` 指定配置。
3. 在本目录选择一条命令。示例中的 Ref、Panel、Study 是各自的数据目录名。每次只执行所选步骤，查看该步的 `report.md` 和表格后再决定是否继续。

| 任务 | 独立命令 |
|---|---|
| 检查参考 | `./gwas 02A Ref r1` |
| 登记面板并指定参考版本 | `./gwas 02B Panel r1 --ref Ref@r1` |
| 整理一项研究的表型 | `./gwas 02C Study r1` |
| 选择面板和本研究的表型版本，核对 ID | `./gwas 02D Study r1 --panel Panel@r1 --phenotype r1` |

`gwas` 只读取三条部署路径并启动指定程序。分析程序位于 [02_inputs](02_inputs/)，统一使用 01 的 Pixi `analysis` 环境。系统 Python 仅负责启动。保留离线、隔离和原始退出码，不运行后续步骤，不向集群提交作业。已有结果目录会阻止同名运行，失败现场保留。核实原因后选择新编号。

## 独立测试

先填好本机路径。下例中的软件位置必须与实际安装一致。每组命令均可独立执行。

```bash
repo="$PWD"
pixi=/path/to/.pixi/bin/pixi
soft=/path/to/installed/01_software
```

模拟输入和边界检查

```bash
"$pixi" run --manifest-path "$soft/pixi.toml" --as-is --offline --no-config --clean-env -e analysis \
  "$soft/.pixi/envs/analysis/bin/python" -I -B "$repo/tests/test_inputs.py"
```

实际启动四个命令的模拟测试。测试自行建立临时数据根，只取部署配置中的软件位置。检查无效版本、已有输出和错误路径时，要求命令返回失败。

```bash
"$pixi" run --manifest-path "$soft/pixi.toml" --as-is --offline --no-config --clean-env -e analysis \
  "$soft/.pixi/envs/analysis/bin/python" -I -B "$repo/tests/test_commands.py" "$repo/project.yaml"
```

故意损坏的微型索引会触发 HTSlib 诊断，测试会确认读取被拒绝。以测试结尾和进程退出码判断验收结果。

## 版本边界

2.2.0 的数据层次和交接表已改变。2.1 的 03、04 脚本依赖旧路径、旧表名或 13 字段性状表，不能直接指向 2.2.0 运行。请让历史分析保留在原版本。这里没有执行材料筛选、表型处理、注释或统计模型。
