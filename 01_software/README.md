# 01 软件安装和验收 · v5.0.0 M1 修订 2

> M2r1 直接使用下方 M1 修订 2 的安装。M2r1 日常启动从项目根目录运行 `source ./activate.sh`。请保留共享安装，不在共享链接上重装。

本版 01 供项目的所有模块共用。只在新机器或新目录部署时执行安装。

## 日常使用

```bash
cd /path/to/rice-gwas
source ./activate.sh
snakemake --version
```

在 Bash 中，这三行进入项目、激活工作流并显示版本。查看 BPEA 时从同一个项目根目录运行

```bash
bash 01_software/run_env.sh gwas bpea --version
```

应显示 `bpea 0.1.0`。它是 gwas 环境的一项直接依赖。安装完成不会启动任何分析，`06P` 默认关闭。

| 目录或文件 | 用途 |
|---|---|
| `bin/pixi`、`pixi.toml`、`pixi.lock.in` | Pixi 0.82.0、10 个环境和可迁移的锁模板 |
| [软件清单.tsv](软件清单.tsv) | 179 项直接依赖的版本、构建号和用途。安装记录按环境合计 1,224 条 |
| `run_env.sh` | 内部调用时由 Pixi 重新设置线程数和 Python 禁写缓存选项。只影响当前子进程 |
| `packages/` | 离线安装用的 685 个公共包和 23 个项目包。各环境共用归档 |
| `.pixi/envs/`、`pixi.lock` | 当前安装的程序和已定位的锁。Pixi 还会创建空的 default |
| [recipes](recipes/README.md) | 原件和独立重建方法。BPEA 自带运行时、许可证、样例均随包保留 |
| `checks/` | 软件启动、完整性检查和独立模拟用例 |

03A 借用 gapit 的 GCC 和 genotype 的 HTSlib。05I 使用 BCFtools 与 rMVP，05J 使用 PLINK 与 EMMAX。所有调用都来自本版 01。原版 01 和原项目另行保留。

## 在新目录离线恢复

在兼容的 Linux x86-64 计算节点执行，需 glibc 2.28 或兼容版本、系统 Python 3、Bash、GNU tar、gzip 和 ldd。建议预留 30 GiB。每步完成后再执行下一步。

**1　解压。** 从安装包所在目录运行，使用新路径，已有目录即停。

```bash
mkdir "$HOME/rice_01_demo" && tar -xzf rice_gwas_01_v5_0_0_m1r2.tar.gz --keep-old-files -C "$HOME/rice_01_demo"
```

**2　定位。** 根据新目录生成本机锁文件，预期找到 708 个归档。

```bash
cd "$HOME/rice_01_demo/01_software" && /usr/bin/python3 -B place_lock.py --offline
```

**3　安装。** 使用本包的 Pixi。按锁离线安装，禁止与缓存共享硬链接。

```bash
./bin/pixi install --all --locked --offline --no-config --no-hard-links
```

**4　保护 workflow。** 禁止在该环境的 Python 源码及缓存目录中新增或替换缓存。仅适用于本目录的独立安装。日常入口、测试及子进程也禁写字节码。需要升级时在新目录构建。

```bash
.pixi/envs/workflow/bin/python -I -B protect_workflow.py
```

**5　验收。** 在 01 目录分别执行，先查软件能否启动，再逐项检查归档、安装文件、内部链接和动态库。末行分别应为 `PASS 01 basic` 和 `PASS 01 full`。完整检查仍会拒绝未登记或内容不同的缓存。

```bash
bash checks/accept.sh basic
bash checks/accept.sh full
```

## 可选的模拟验收

在计算节点从已安装的 01 目录运行。每次只选一组，建议按组申请 2 核和 8 GiB 内存。输出位置必须不存在。模拟脚本自己生成数据，不能用来处理真实材料。

| 命令 | 检查内容 |
|---|---|
| `bash checks/simulate.sh A "$HOME/rice_test_A"` | 96 份模拟材料、2 条染色体，核对文件格式、8 种模型或设置的主信号和图表 |
| `bash checks/simulate.sh B "$HOME/rice_test_B"` | 83 份模拟材料、3 条染色体，倒序样本，检查编号 009 与 9 是否仍可区分 |
| `bash checks/simulate.sh limits "$HOME/rice_test_limits"` | BPEA 正常、临界、空结果、错误输入，以及缺包、损坏、索引、错误传递、模拟注释、奇异模型和不收敛处理 |

A 和 B 应分别输出 `PASS 01 simulation A` 与 `PASS 01 simulation B`，limits 应输出 `PASS 01 limits`。边界组故意触发一条失败规则和不收敛示例。判断成功需同时检查最后的 PASS 与退出码 0。未通过时保留输出，换一个新目录复验。

单独验收 BPEA 时，从 01 目录执行下面一行。首组使用发行包自带的模拟数据，第二组用 50 份模拟材料及倒序标记表。另测无信号和缺失输入。

```bash
.pixi/envs/analysis/bin/python -I -B checks/sim/bpea.py "$HOME/rice_test_bpea"
```

本包含原用户持有的第三方程序和许可文件，限内部恢复使用。不要把完整包、二进制、源码原件或数据上传到公开仓库。
