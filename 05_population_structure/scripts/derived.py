"""05F、05G、05H 各自从 03E 开始剪枝。每次只生成指定的一种结果。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import stage
from common.pruning import marker_ids, check_subset


def count_meff(bim, keep, drop, total):
    """独立核对保留和移除集合，防止 PLINK 漏掉染色体或异常记录。"""
    count = len(keep)
    if not count or count + len(drop) != total or not keep.isdisjoint(drop):
        raise ValueError("剪枝名单计数或交集错误")
    with bim.open() as stream:
        for row in stream:
            fields = row.split()
            if len(fields) != 6:
                raise ValueError("BIM 列数错误")
            name = fields[1]
            if name in keep:
                keep.remove(name)
            elif name in drop:
                drop.remove(name)
            else:
                raise ValueError(f"BIM 位点重复或不在剪枝名单中 {name}")
    if keep or drop:
        raise ValueError("剪枝名单含未知位点")
    return count


def thin(task, src, tmp, keep, drop):
    """仅 05G 超过上限时调用 PLINK 固定种子抽样。"""
    cap = task.cfg["max_snps"]
    if len(keep) <= cap:
        return tmp/"ld.prune.in"
    task.plink(src, ["--extract", tmp/"ld.prune.in", "--thin-count", cap,
                     "--seed", task.cfg["seed"], "--make-just-bim"], tmp, "thin", env="genotype")
    selected = tmp/"selected.txt"
    with (tmp/"thin.bim").open() as f, selected.open("x") as target:
        for row in f:
            fields = row.split()
            if len(fields) != 6:
                raise ValueError("抽样 BIM 列数错误")
            print(fields[1], file=target)
    names = marker_ids(selected)
    if len(names) != cap or not names <= keep:
        raise ValueError("稀疏面板数量不符或包含剪枝已移除位点")
    drop.update(keep - names)
    keep.intersection_update(names)
    return selected


def run(task, step):
    src, total = task.prefix()
    cfg, out = task.cfg, task.out
    with TemporaryDirectory(dir=out) as work:
        tmp = Path(work)
        task.plink(src, ["--indep-pairwise", cfg["window"], cfg["step"], cfg["r2"]],
                   tmp, "ld", env="genotype")
        keep, drop = marker_ids(tmp/"ld.prune.in"), marker_ids(tmp/"ld.prune.out")
        if not keep or len(keep)+len(drop) != total or not keep.isdisjoint(drop):
            raise ValueError("剪枝未留下有效位点或名单冲突")
        notes = (f"03E 共 {task.n:,} 份材料，{total:,} 个 SNP。PLINK 1.90b4.6 "
                 f"按 SNP 数设置窗口和步长，LD 剪枝后保留 {len(keep):,} 个。")
        if step == "05H":
            meff = count_meff(src.with_suffix(".bim"), keep, drop, total)
            save(out/"meff.tsv", "M_full M_eff Window_SNPs Step_SNPs R2",
                 [[total, meff, cfg["window"], cfg["step"], cfg["r2"]]])
            task.save(notes+" M_eff 为剪枝近似值，研究级阈值另算。", meff=out/"meff.tsv")
            return
        stem = {"05F":"hd", "05G":"sparse30k"}[step]
        selected = thin(task, src, tmp, keep, drop) if step == "05G" else tmp/"ld.prune.in"
        task.plink(src, ["--extract", selected, "--indiv-sort", "0", "--make-bed"],
                   tmp, stem, env="genotype")
        n = len(keep)
        check_subset(src, tmp/stem, keep, drop, task.ids, task.chroms)
        files = {ext:out/f"{stem}.{ext}" for ext in ("bed","bim","fam")}
        for path in files.values():
            (tmp/path.name).rename(path)
    task.save(notes+f" 最终输出 {n:,} 个 SNP，核对 {n*task.n:,} 格剂量及缺失，差异为 0。", **files)


if __name__ == "__main__":
    code = sys.argv.pop(1)
    if code not in ("05F","05G","05H"):
        raise ValueError("请选择 05F、05G 或 05H")
    run(stage(code), code)
