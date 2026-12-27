# Rice GWAS v2

水稻全基因组关联分析流程。2.1 工作流复用 2.0.2 的 Pixi 环境，每个步骤单独执行，已有输出不覆盖。每个批次使用独立的数据根目录。

## 模块入口

| 模块 | 验收问题 |
|---|---|
| [01 软件管理](01_software/README.md) | 版本、来源和运行环境是否符合声明？ |
| [02 输入整理](workflow/02_inputs/README.md) | 每份材料、变异和测量列能否与来源对应？ |
| [03 基因型质控](workflow/03_genotype_qc/README.md) | 哪些材料与位点能进入主面板，复核依据能否追溯？ |
| [04 表型质控](workflow/04_phenotype_qc/README.md) | 每个值是什么，能否估计，允许进入哪一类分析？ |
| [05 群体结构](workflow/05_population/README.md) | 亲缘、协变量、祖源和 LD 是否属于同一组材料？ |
| [06 关联与定位](workflow/06_gwas/README.md) | 在统一样本、模型和校正范围下，哪些关联得到支持？ |

第一次试用从 02 的模拟数据开始。下列软件说明列出完整环境所需的配套材料。

[安装与检查](01_software/README.md) · [软件版本清单](01_software/软件清单.tsv) · [Pixi 配置](01_software/pixi.toml) · [专用包构建说明](01_software/recipes/README.md)

## 01 模块做什么

使用 Pixi 0.82.0 在 Linux x86-64 上隔离软件环境，锁定包版本和构建号，检查安装来源、文件完整性和程序启动情况。检查结束即停止，无需研究样本或表型。

| 内容 | 对应文件 |
|---|---|
| 10 个运行环境，178 条直接依赖声明 | [pixi.toml](01_software/pixi.toml)、[软件清单.tsv](01_software/软件清单.tsv) |
| 锁定的 707 个包构建与安装路径定位 | [pixi.lock.in](01_software/pixi.lock.in)、[place_lock.py](01_software/place_lock.py) |
| 环境启动、依赖版本和安装完整性检查 | [checks/](01_software/checks/) |
| 项目专用包的封装方式和 4 个构建环境 | [recipes/](01_software/recipes/) |

## 使用前先看

**本仓库只发布源码和环境配置。** 运行锁包含 685 个公共渠道包和 22 个项目专用包。完整恢复需要另备有权使用的专用包及本地渠道文件。离线恢复还需准备公共包归档。只克隆本仓库无法还原全部环境。

已有配套安装材料时，按 [01 模块说明](01_software/README.md) 在新目录中恢复，或对已安装环境运行单项检查。缺少材料时，可先按 [构建说明](01_software/recipes/README.md) 核对所需来源和版本。

仓库不含已安装的环境、第三方软件发行物、私有归档、参考数据库、样本数据和分析结果。后续模块将分次加入。
