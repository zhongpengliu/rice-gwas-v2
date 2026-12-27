# 01 软件环境与恢复

[返回项目](../README.md) · [软件清单](软件清单.tsv) · [Pixi 配置](pixi.toml) · [专用包构建](recipes/README.md) · [检查脚本](checks/)

本模块对应版本 2.0.2。GitHub 仅提供配置、脚本和说明。使用下列安装命令前，请另备 22 个项目专用包及配套渠道。日常使用选择一个明确的环境即可。普通运行禁止隐式更新、临时装包和进入系统 R、Python 或旧项目。换一批符合接口的样本和表型不要求重装环境。不同参考组装和后续业务步骤仍需单独验收。

## 1　环境选择

| 环境 | 用途与主要版本 | 直接依赖 | 安装记录 | 专用包 |
|---|---|---:|---:|---:|
| workflow | Python 3.11.15，Snakemake 8.18.2，cluster-generic 1.0.9 | 25 | 153 | 0 |
| analysis | Python 3.13.2，pysam 0.23.3，SuSiE-inf 1.4，librsvg 2.62.4，Poppler 26.12.0 | 16 | 121 | 1 |
| genotype | BCFtools、HTSlib 1.19，PLINK 1.90b4.6，ADMIXTURE 1.3.0，LDBlockShow 1.40，PopLDdecay 3.42 | 16 | 56 | 3 |
| gwas | PLINK 1.90b7.2，GEMMA 0.98.5，EMMAX 20120210，MAGMA 1.10 | 11 | 25 | 4 |
| rmvp | R 4.2.3，rMVP 1.0.6，lme4 1.1-35.1，CMplot 4.5.1 | 14 | 161 | 0 |
| mrmlm | R 4.3.3，mrMLM 5.1.1，abess 0.4.10，gaston 1.6 | 28 | 139 | 7 |
| gapit | R 4.4.3，GAPIT 4.1.0，EMMREML 3.1，lme4 2.0-6 | 25 | 215 | 2 |
| remmax | Python 3.9.23，gmat 2020.4.9 及两个本地扩展 | 15 | 171 | 1 |
| annotation | OpenJDK 21.0.2，SnpEff 5.2a，BCFtools 和 HTSlib 1.19 | 12 | 100 | 1 |
| ricepilaf | Python 3.10.22，RicePilaf 77e12db，Dash 3.2.0，pandas 1.5.1 | 16 | 82 | 3 |
| **总计** | **10 个命名环境** | **178** | **1,223** | **22** |

按环境计有 178 条直接声明，按名称去重为 112 种。锁文件按归档去重为 707 个构建，含 conda-forge 667 个、Bioconda 18 个及项目专用包 22 个。Pixi 另生成空的 default。构建用的四个小工作区不参加日常分析。

## 2　在已安装目录做一项检查

从已完整安装的项目根目录开始。下文每条命令单独执行。检查失败时先核对提示，不能靠重新求解、覆盖文件或修改 `.pixi` 修复。

```bash
cd 01_software
pixi="$HOME/.pixi/bin/pixi"
```

**日常检查**可把环境名换为上表任一名字。命令使用已安装环境，避免继承用户库和外部分析环境。

```bash
"$pixi" run --as-is --offline --no-config --clean-env -e genotype check
```

**锁和来源**分开检查。首条核对清单与 Pixi 锁，第二条核实实际环境的名称、版本、构建、来源与登记值。

```bash
"$pixi" lock --offline --no-config --check
```

```bash
"$pixi" run --as-is --offline --no-config --clean-env -e analysis python -I -B checks/verify_lock.py
```

**发布与迁移**时再执行完整性检查。核对本地包、所有登记文件的实际内容、权限范围内的链接、额外文件和指定动态库。一次读取约 8.66 GB 安装内容，另读本地包和目录记录。运行环境下读 22 份专用归档，离线恢复时读 707 份。Pixi 的 `conda-meta`、`CACHEDIR.TAG` 属于管理文件。该检查用于发现损坏和误用，未提供第三方数字签名认证。

```bash
"$pixi" run --as-is --offline --no-config --clean-env -e analysis python -I -B checks/check_integrity.py
```

## 3　首次恢复到空位置

适用已验证的 Linux x86-64 平台。锁的目标为 linux-64、glibc 2.28、Linux 4.18。准备 Pixi **0.82.0**、系统 Python 3.6.8 或兼容版本用于首次定位、tar、系统 Shell 和基础系统库。完整性检查使用系统 ldd，资源验收还用到 /usr/bin/time、Slurm 客户端及 Linux 进程信息。Pixi 自身及这些平台工具不参与统计求解。R 自带逻辑还会查询 /usr/bin/which 获取 uname。未使用其他环境的分析程序。

以下示例仅适用于另行取得完整离线包的使用者。将归档路径换成实际位置，在**新建的空目录**解包。路径建议简短且不用空格、冒号、井号或制表符。保留原归档。解包后进入所示目录。磁盘建议预留至少 25 GiB，包含安装、安装缓存和临时空间。本次节点恢复测试采用了更保守的 45,000,000 KiB 临时空间门槛。

```bash
tar --keep-old-files --no-same-owner -xzf /path/to/rice_gwas_v2_0_2_offline.tar.gz
cd rice_gwas_v2_0_2/01_software
pixi="$HOME/.pixi/bin/pixi"
"$pixi" --version
```

**离线恢复**首先只生成与新位置对应的锁。定位器检查归档存在、非空、位于本项目内且未穿过外链。文件实际内容由 Pixi 和发布检查核验。已有锁或环境时拒绝运行。

```bash
/usr/bin/python3 -B place_lock.py --offline
```

```bash
"$pixi" lock --check --no-config --offline
```

```bash
"$pixi" install --all --locked --no-hard-links --offline --no-config --concurrent-downloads 4
```

**允许联网的恢复**可使用同一份新解包的目录。在首次定位命令中去掉 `--offline`，将保留上游公共包 URL。在安装命令中也去掉 `--offline`。两种模式各做一次定位，不能在同一个安装位置混用。安装完成后分别执行第 2 节的核验。

正式环境保留软件包自身需要的内部软链接。禁止与缓存或旧项目共享运行文件的硬链接。各机器必须重新定位并安装，不能把 `.pixi` 或机器专属的 `pixi.lock` 从旧路径直接搬来。复用单独的模板 [pixi.lock.in](pixi.lock.in)。`--as-is` 用于运行已验收环境，本身不代替版本与内容核对。

## 4　关键软件交接

- **变异格式**用 genotype 中的 BCFtools 1.19 写 BCF，进程成功结束后用独立的 `bcftools index -c` 建 CSI。VCF 用 bgzip 与 tabix。analysis 的 pysam 内含 HTSlib 1.21，仅用于独立读回。核对样本顺序、首中末记录、GT、相位、DP、GQ。
- **PLINK** 的 1.90b4.6 用于 LD 兼容和格式检查，1.90b7.2 用于常规 GWAS 模型输入和条件分析。两版同用 `--keep-allele-order`。交接时按文本 ID、顺序、REF、ALT 和剂量核对。不要按名称从用户 PATH 猜测版本。
- **图形**由 genotype 输出原生 SVG。完整工程使用 analysis 环境中的 `render_ld.py` 单独导出 PNG 和 PDF。该渲染脚本未随 01 模块发布。两环境各自保留所需的 zlib。兼容选项也显式指向同一 Pixi 渲染器。字体取自 Matplotlib 的 DejaVu，缓存私有。统计图禁用系统字体查找。中文及特殊字体需另验字形。
- **EMMAX** 使用 `gwas` 内的正式入口，先执行 `emmax-intel64 --help` 或 `emmax-kin-intel64 --help` 了解适用参数。仅验收本项目 PLINK 12 编码的 TPED、TFAM、表型、可选协变量和同序方阵。本体仍是原发行程序。只预检 TPED 首行，不能替代完整交接，也无法从无行名矩阵中独自辨认行序。非零退出要传回调用者。
- **R 模型**使用 `Rscript --vanilla` 和 [r_libs.sh](r_libs.sh)。三个 R 环境彼此独立。后续表型模块优先验证 rmvp 的 lme4，gapit 环境只保留配套模型及兼容验证。同一批次固定一个计算版本。
- **RicePilaf** 软件归 Pixi 管理。MSU7 数据需另备，完整工程的相对路径为 `../references/MSU7/ricepilaf/static/app_data/`。只启用时在参考交接比对一次约 417 MiB 的注释数据库。随后独立核实区间基因与评分完整性，缓存放在单个任务临时目录。只有关闭时返回 DISABLED。未验证替换其他组装的可用性。
- **资源**按本机调度设置分配。原验收平台每作业最多 12 核，调度分配更小时按实际配额。各环境的 OMP、OpenBLAS、MKL、BLIS 和 NumExpr 默认 1，优先在任务间并行。BCFtools 额外压缩线程还需为主线程留位。PLINK 提醒其部分 BLAS 计算可能忽略命令行线程限制。以实际 CPU 绑定、作业内存和每个任务的工作目录为边界。未用真实规模做吞吐量调优。
