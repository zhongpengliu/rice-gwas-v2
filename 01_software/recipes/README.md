# 专用软件的独立维护

[返回安装说明](../README.md) · [软件清单](../软件清单.tsv)

重新安装现有环境只需要 708 个运行包，不需要编译。下述操作仅用于重建单个或多个专用包，均在**重新解压的工作副本**中进行。保留发行母本和当前工作环境。未经验证的新包不得放回正在使用的 `packages/` 或 `.pixi/`。

## 1　选择工作区

从新解压的 `01_software` 目录进入 `recipes`。以下命令均在这里运行。每项执行结束即停止，不自动提交任务。

```bash
cd recipes
```

| 工作区 | 用途 | 本地包数 |
|---|---|---:|
| compiler | g++ 14.4.0、zlib 1.2.13、patchelf，构建两个 LD 工具 | 25 |
| pybuild | Python 3.9.23、gcc 14.4.0、wheel、CFFI，构建 gmat | 45 |
| rbuild | R 4.3.3、g++、make 和配套 R 库，构建 6 个 R 源包 | 128 |
| packaging | Python 3.11.18、patchelf，用原件或编译结果封装归档 | 24 |

四套构建锁合计 146 个不同公共包，132 个复用 `../packages/public`，另 14 个在 `toolchain`。无需旧工程或联网。构建原件保存在 `inputs`、`sources`、`emmax-runtime`、`render-source`、`urw`、`previous`。最后一组仅作历史留存，不参与 10 个运行环境的安装。

**先准备要用的工作区。** 下例是 packaging，适用于重封装 EMMAX 等已有程序。若需要编译，请将两段中的 packaging 都替换为对应工作区名，并单独执行。不要为已安装的工作区重复生成锁。

```bash
/usr/bin/python3 -B prepare_lock.py packaging
```

```bash
../bin/pixi install --manifest-path packaging/pixi.toml --locked --offline --no-config --no-hard-links
```

第一段读取该工作区的 `pixi.lock.in`，把归档位置解析为当前路径。第二段按锁安装至它自己的 `.pixi/envs/default`。安装失败时保留输出，查明原因，在新的工作副本重试。

## 2　需要从源码制作的包

下面每段只处理一项。已具备原二进制、已安装 R 包、JAR 或 wheel 的项目直接去第 3 节。所有编译产物都写到新的 `compiled-*` 目录。需要较多计算的任务可分别在计算节点执行，不能并发生成同一个输出。

```bash
../bin/pixi run --manifest-path compiler/pixi.toml --as-is --offline --no-config --clean-env bash build_LDBlockShow.sh
```

```bash
../bin/pixi run --manifest-path compiler/pixi.toml --as-is --offline --no-config --clean-env bash build_PopLDdecay.sh
```

```bash
../bin/pixi run --manifest-path pybuild/pixi.toml --as-is --offline --no-config --clean-env bash build_gmat.sh
```

R 源包以 Rcpp 为例。更换最后一个参数即可单独构建其他 R 源包。成功后查看 `* DONE (包名)`。

```bash
../bin/pixi run --manifest-path rbuild/pixi.toml --as-is --offline --no-config --clean-env bash build_r.sh Rcpp
```

| R 包 | 前置构建结果 | 脚本最大并行数 |
|---|---|---:|
| Rcpp | 无 | 4 |
| BH | 无，头文件包 | 1 |
| ncvreg、coin | 无，分别执行 | 每项 2 |
| bigmemory | 当前副本的 Rcpp 和 BH | 4 |
| abess | 当前副本的 Rcpp | 4 |

R 的启动脚本需按名称找到系统标准 `sh`。构建脚本优先使用 `rbuild` 中的 R、编译器和基础工具，保留 Linux 的 `/bin` 作为系统命令后备。没有使用用户的旧 R 库或 Conda 环境。

## 3　封装与验证新构建

以下以 EMMAX 为例。使用表中“配方选择”替换 `programs.py emmax`。同一版本请指定更高且未使用的构建号。构建号 5 是示例。输出位于 `channel/<环境>/linux-64/`。已有同名输出时停止。

```bash
../bin/pixi run --manifest-path packaging/pixi.toml --as-is --offline --no-config --clean-env python -B programs.py emmax --revision 5
```

**在新目录验收重建包。** 下面只接收 `channel/` 内现行软件的同版本、同平台、相同依赖的新构建。同环境同软件一次只保留一个待验收构建。选择尚不存在的目标路径，目标不能在当前 01 之内。可将示例的 `$HOME/rice_candidate_01` 替换成新项目中预留的 `01_software` 路径。

```bash
../bin/pixi run --manifest-path packaging/pixi.toml --as-is --offline --no-config --clean-env python -B stage_rebuild.py "$HOME/rice_candidate_01"
```

程序从本次构建目录读取新归档，输出独立候选目录。它为候选目录准备新的清单、渠道登记和锁模板，保留其他包，不会安装或改变正在运行的环境。候选目录不带本次中间文件。

```bash
cd "$HOME/rice_candidate_01" && /usr/bin/python3 -B place_lock.py --offline
```

```bash
./bin/pixi lock --check --offline --no-config
```

之后单独按安装说明的第 3–5 步安装、保护和验收，再运行相关模拟测试。新构建的压缩内容和编译结果允许因工具路径、时间等因素不同，不能替代原归档留存。跨版本升级、改变依赖或增加新软件需要重新求解和验证，不属于这个同版本维护工具的处理范围。主项目会核对运行清单和模板，使用不同构建的候选版时需在对应的新项目版本中一起管理，不能只切换旧项目的配置路径。

## 4　原件和配方逐项核对

本包当前使用 23 个专用包。其中 9 个从源文件制作（包括 BH 头文件包），其余 14 个使用已有二进制、R 包、脚本、JAR 或 wheel 重新封装。另留 2 个历史工具的材料，不需要将它们放进正式环境。表内“镜像”仅说明原件来源，构建时不用挂载镜像。

| 环境 | 软件及版本 | 配方选择 | 本包中的输入和恢复方式 |
|---|---|---|---|
| analysis | SuSiE-inf 1.4 | python_packages.py susieinf | `inputs/tools/fine-mapping-inf/` 的 Python 模块与 LICENSE。配合 Python 3.13、NumPy 和 SciPy |
| genotype | PLINK 1.90b4.6 | programs.py old-plink | 镜像内 LDBlockShow 配套的 `inputs/LDBlockShow-1.40/bin/plink`，2017-08-15 静态版 |
| genotype | LDBlockShow 1.40 | programs.py ldblockshow | 镜像原 C++ 在 `inputs/LDBlockShow-1.40/src/`，用 g++ 14 和 zlib 1.2.13 编译。保留 LD 计算，ShowLDSVG 的 Perl 与图形导出更新为 Pixi 路径。配套 PLINK 1.90b4.6 |
| genotype | PopLDdecay 3.42 | programs.py poplddecay | `inputs/PopLDdecay-3.42/src/` 原 C++ 独立编译，配套 Perl 脚本一并保存。验收覆盖 LD 统计 |
| gwas | PLINK 1.90b7.2 | programs.py host-plink | 已有主机工具原件保存在 `inputs/tools/plink`，2023-12-11 静态版 |
| gwas | GEMMA 0.98.5 | programs.py gemma | 镜像原静态程序 `inputs/gemma` |
| gwas | EMMAX 20120210 | programs.py emmax | `inputs/emmax-intel-binary-20120210/` 两个原程序加 `emmax-runtime/` 内专用加载器与库。入口由 [emmax.sh](emmax.sh) 先检查，再原样执行 |
| gwas | BPEA 0.1.0 | bpea.py | `inputs/BPEA-0.1.0-linux-x86_64.tar.gz`。原件与许可证一起打包，保留运行时，入口相对当前环境定位。 |
| gwas | MAGMA 1.10 | programs.py magma | `inputs/magma_v1.10/` 的现有 Linux 原件和手册。仅限原用户内部使用，程序原样保留 |
| mrmlm | Rcpp 1.1.2 | r_packages.py Rcpp | `sources/Rcpp_1.1.2.tar.gz`，CRAN 源码，R 4.3.3 |
| mrmlm | BH 1.90.0-1 | r_packages.py BH | `sources/BH_1.90.0-1.tar.gz`，原 CRAN 镜像取得的头文件包 |
| mrmlm | ncvreg 3.16.0 | r_packages.py ncvreg | `sources/ncvreg_3.16.0.tar.gz`，CRAN 源码 |
| mrmlm | coin 1.4-6 | r_packages.py coin | `sources/coin_1.4-6.tar.gz`，CRAN 源码 |
| mrmlm | bigmemory 4.6.6 | r_packages.py bigmemory | `sources/bigmemory_4.6.6.tar.gz`，CRAN 源码，依赖 Rcpp 和 BH |
| mrmlm | abess 0.4.10 | r_packages.py abess | `sources/abess_0.4.10.tar.gz`，CRAN 源码，需 Rcpp 和 rbuild 内的 RcppEigen |
| mrmlm | mrMLM 5.1.1 | r_packages.py mrMLM | 已有 Fast3VmrMLM 环境的 Linux 单包，保存在 `inputs/rlibs/mrMLM`。原包标明 R 4.2.3 构建。暂存副本仅调整动态库相对路径，已用 R 4.3.3 检验实际拟合 |
| gapit | EMMREML 3.1 | r_packages.py EMMREML | `inputs/rlibs/EMMREML` 为已有 gwas_analysis 的纯 R 包。R 4.4.3，Matrix |
| gapit | GAPIT 4.1.0 | r_packages.py GAPIT | `inputs/rlibs/GAPIT` 为已有 R 库中的纯 R 包。R 4.4.3，含配套 EMMREML 与 lme4。原始提交号未另推定 |
| remmax | gmat 2020.4.9 | python_packages.py gmat | PyPI 源码 `sources/gmat-2020.4.9.tar.gz`，Python 3.9.23 编译 PLINK 读取与互作扩展，wheel 转为 Conda 包 |
| annotation | SnpEff 5.2a | programs.py snpeff | `inputs/snpEff/` 的 JAR、许可和配置，固定同环境 OpenJDK 21.0.2。数据库另管 |
| ricepilaf | ricepilaf-summary 0.0.0+77e12db | python_packages.py ricepilaf | `inputs/tools/ricepilaf/` 中的 callbacks、config 和 LICENSE，仅封装实际接口。数据库另管 |
| ricepilaf | Plotly 7.2.0 | python_packages.py plotly | `sources/` 内 PyPI 通用 wheel，配套 Python 3.10 |
| ricepilaf | PyYAML 6.0.4 | python_packages.py pyyaml | `sources/` 的 CPython 3.10、manylinux x86-64 wheel |
| 历史保留 | rice-ld-render 6.9.11.60 | render.py | `render-source/` 与 `urw/` 中的 ImageMagick、Ghostscript、运行库和字体。可以重封装，不在现行渲染路径 |
| 历史保留 | rice-pdf-tools 20.11.0 | programs.py poppler | `inputs/pdf/` 中的既有 pdfinfo、pdftotext 和 libpoppler。当前使用 analysis 的公共 Poppler |

EMMREML 还有一份源文件留在 `sources/`，当前配方使用已验证的 R 包原件。历史工具如需单独复原，另开工作副本。不要把历史工具的产物放进现用包的候选构建目录。

原件与许可说明随包留存。本包只供原用户内部恢复和维护，不作为第三方二进制的公开分发包。归档中的 `rice491`、`rice202`、`rice500` 是构建来源标签，无需对应旧项目。
