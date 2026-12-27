# 专用软件包的来源和恢复方法

[软件说明](../README.md) · [运行版本和实际构建号](../软件清单.tsv) · [命令行工具配方](programs.py) · [R 配方](r_packages.py) · [Python 配方](python_packages.py)

本目录提供独立构建所需的脚本和 Pixi 配置。第三方源码、二进制和本地渠道均需另备。**日常安装用上一级 `packages/` 与锁文件，不在此处重编译。** 目标平台是 Linux x86-64。本项目沿用本人已持有的工具、运行库和已有的软件来源记录。无需挂载历史镜像、共享旧 Conda 环境或读取旧项目。上游来源能确认到已有二进制或已安装 R 包时，按这一层记录。未将其推断为某个特定的源代码提交。

## 24 项分别来自哪里

22 个正在使用，2 个仅保留历史恢复能力。下表的“重建”表示重新生成可安装的私有 Conda 归档。实际取自源代码的有 9 个，其中 BH 为头文件包。其他 15 个基于程序原件、已有包、脚本、JAR 或 wheel 重新封装。运行依赖由配方及发布锁共同确定。下表的“镜像”指本账号已有的 gwas.sif 副本中的材料。这些输入保留在原部署环境内，未随公开源码发布。

| 环境 | 软件及版本 | 配方选择 | 另备输入及恢复方式 |
|---|---|---|---|
| analysis | SuSiE-inf 1.4 | python_packages.py susieinf | `inputs/tools/fine-mapping-inf/` 的 Python 模块与 LICENSE。配合 Python 3.13、NumPy 和 SciPy |
| genotype | PLINK 1.90b4.6 | programs.py old-plink | 镜像内 LDBlockShow 配套的 `inputs/LDBlockShow-1.40/bin/plink`，2017-08-15 静态版 |
| genotype | LDBlockShow 1.40 | programs.py ldblockshow | 镜像原 C++ 在 `inputs/LDBlockShow-1.40/src/`，用 g++ 14 和 zlib 1.2.13 编译。保留 LD 计算，ShowLDSVG 的 Perl 与图形导出更新为 Pixi 路径。配套 PLINK 1.90b4.6 |
| genotype | PopLDdecay 3.42 | programs.py poplddecay | `inputs/PopLDdecay-3.42/src/` 原 C++ 独立编译，配套 Perl 脚本一并保存。验收覆盖 LD 统计 |
| gwas | PLINK 1.90b7.2 | programs.py host-plink | 已有主机工具原件保存在 `inputs/tools/plink`，2023-12-11 静态版 |
| gwas | GEMMA 0.98.5 | programs.py gemma | 镜像原静态程序 `inputs/gemma` |
| gwas | EMMAX 20120210 | programs.py emmax | `inputs/emmax-intel-binary-20120210/` 两个原程序加 `emmax-runtime/` 内专用加载器与库。入口由 [emmax.sh](emmax.sh) 先检查，再原样执行 |
| gwas | MAGMA 1.10 | programs.py magma | `inputs/magma_v1.10/` 的现有 Linux 原件和手册。仅本人内部使用，未更改程序 |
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

对应的原 R DESCRIPTION、上游 LICENSE、镜像内说明及已有手册随输入留在服务器。LDBlockShow 和 PopLDdecay 随附 MIT，EMMREML 的元数据为 GPL-2，mrMLM 与 GAPIT 标为 GPL ≥ 2。其他组件以各自随附条款为准。对完整二进制组合未作公开分发审查。保守处理为个人内部恢复，尤其不公开 MAGMA 二进制、专用运行库及整套离线归档。缺少公开分发依据的项目不对外发布。

## 怎样单独复建

从本版 `recipes/` 复制到一个从未使用的工作目录，在副本内运行。工具源文件、原始脚本、二进制和配套库只供构建读取。输出为同级 `compiled-*` 及 `channel/`。运行环境不会调用这些路径。

四个构建工作区各有独立锁，26 条直接声明均固定版本。只安装需要的一个，切换工作区时按表替换路径。编译工作区用到的额外公共包需可访问对应渠道或另有缓存。

| 工作区 | 单项任务 |
|---|---|
| [compiler](compiler/pixi.toml) | g++ 14.4.0、zlib 1.2.13、patchelf 0.19.3，用于两个 LD 程序 |
| [pybuild](pybuild/pixi.toml) | Python 3.9.23、gcc 14.4.0、wheel、CFFI，用于 gmat |
| [rbuild](rbuild/pixi.toml) | R 4.3.3、g++、make 和配套 R 库，用于 6 个 R 源包 |
| [packaging](packaging/pixi.toml) | Python 3.11.18 与 patchelf，封装单一归档或者生成一个渠道的索引 |

```bash
pixi="$HOME/.pixi/bin/pixi"
"$pixi" install --manifest-path compiler/pixi.toml --no-config --locked --no-hard-links
```

以下是彼此独立的编译示例。先准备对应构建环境。Rcpp、BH、coin 和 ncvreg 可各自独立构建。确认 Rcpp 通过再运行 abess，确认 Rcpp 和 BH 均通过再运行 bigmemory。在同一构建副本内保留所需的 `compiled-*` 作为输入。每个编译任务独立申请资源。Rcpp、bigmemory、abess 最多 4 核，coin 和 ncvreg 使用 2 核，其余各 1 核。

```bash
"$pixi" run --manifest-path compiler/pixi.toml --as-is --offline --no-config bash build_LDBlockShow.sh
```

```bash
"$pixi" run --manifest-path compiler/pixi.toml --as-is --offline --no-config bash build_PopLDdecay.sh
```

```bash
"$pixi" run --manifest-path pybuild/pixi.toml --as-is --offline --no-config bash build_gmat.sh
```

```bash
"$pixi" run --manifest-path rbuild/pixi.toml --as-is --offline --no-config bash build_r.sh Rcpp
```

**为新的重建归档选择未使用的构建号。** 本次隔离试验在正式 EMMAX 构建 2 之外另用 3。再次测试可在空目录选择 4。相同版本的压缩包也会因打包时间等产生不同的归档内容，沿用旧构建号可能命中缓存。打包时明确指定更高的编号，一次只封装上表选定的一项。

```bash
"$pixi" run --manifest-path packaging/pixi.toml --as-is --offline --no-config python -B programs.py emmax --revision 4
```

同一渠道的目标包备齐后才生成索引，已有索引时停止。索引命令不安装软件。

```bash
"$pixi" run --manifest-path packaging/pixi.toml --as-is --offline --no-config python -B package.py gwas
```

发布另建新版本，依据新包的实际构建号和渠道生成新锁，并核对归档、锁与安装登记三者。不要在原项目重建索引，不要手工把文件拷进 `.pixi/envs/`。原构建号内的 rice491 用于标识原封装来源。未修改的归档在本次发布继续复用，和调用旧工程无关。

原始源码与授权二进制位于服务器。为避免混用，构建脚本按编译方式共享，未为 8 个渠道各复制一次。源码重建不保证压缩包或二进制逐字节一致。重现发布环境应优先使用锁定归档。
