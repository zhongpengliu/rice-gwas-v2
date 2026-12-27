# 07 离线交付

按 [06H](../06_gwas/README.md) 明确列出的结果制作离线图册，独立核对图、表和方法。没有旧批次、没有祖源、没有可选模型或没有命中时均可交付。产物写到 studies/measure/07_delivery/。

在仓库根目录设置以下路径，每个代码块单独运行。若软件与源码分开部署，将 `manifest` 改为已经验收的 01 清单绝对路径。无需在仓库内放入研究数据。

```bash
repo="$PWD"
manifest="$repo/01_software/pixi.toml"
pixi="$HOME/.pixi/bin/pixi"
data="$HOME/rice_demo_21"
```

下面衔接 06 的 basic 示例。只有模拟数据使用 `--simulation`，标记会同时出现在页面和方法中。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/07_delivery/01_report.py" "$data" measure r1 --result-run basic --simulation
```

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis python -I -B "$repo/workflow/07_delivery/02_verify.py" "$data" measure audit --report-run r1
```

## 07A 打开报告

| 位置 | 用途 |
|---|---|
| index.html | 自包含离线图册。可切换性状、查询区间、展开诊断和下载图表。导出区间会包含所选性状的全部区间。 |
| figures/ | 每个性状一张曼哈顿与 Q–Q 组合图，编号按 summary.tsv 排列。 |
| tables/ | 原始尺度汇总、窗口、保留的 PIP、条件结果、群体对照及已登记的可选输出。没有把未检验或未收敛改写为零。 |
| methods.md | 由实际配置和纳入范围生成的统计口径，正式论文仍需核对材料来源和实验设计。 |
| inputs.tsv | 当前报告本身的交付清单，不依赖旧项目。正式单标记扫描和软件日志在 06。 |

曼哈顿图超过 60000 个点时按物理分箱保留每箱最高点，另均匀取背景。Q–Q 图使用全体排序后抽取至多 1500 个秩。点态参考带采用独立均匀假设，连锁会改变实际分布。计数、校正、最小 P 和 λGC 均来自全部有效检验。相同位点在不同性状中算不同记录。图、表包含研究结果，分发前自行判断公开范围。

### 可选材料

07A 的额外输入只接受数据根内相对路径，首行为表头。

- `--comparison` 可接上一次交付的 tables/summary.tsv，至少含 Trait_ID、Report_Role、N、Study_Hits、Regions。用 ID 并集标记共同、新增、仅历史和角色变化。仅展示数值，不能证明不同参考和试验使用了相同的统计设计。
- `--usage` 接收明确归属于本批 06 或 07 的作业记录。字段顺序为 Job_ID、Study_ID、Result_Run、Module、CPUs、Elapsed_Seconds、State。核时为分配核数乘经过秒数再除以 3600，包含表中失败的作业。拒绝重复编号及其他批次的记录。未提供时不估算。

## 07B 独立核查

可把整个 07A 目录移动至新数据根并保持相对路径，再执行第二条命令。逐性状核查网页载荷、输出表、数量、角色和图像文件，查看 07B_audit/checks.tsv。该命令不会重新计算 06，也不会取用源表型和基因型。

```bash
"$pixi" run --manifest-path "$manifest" --as-is --offline --no-config --clean-env -e analysis bash -c 'cd "$1" && python -B -E -s -m unittest -v tests.test_delivery' run "$repo"
```
