"""05A 用 03E 的 PLINK 面板剪枝。每个原 SNP 必须且只能出现在保留或移除名单中。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import stage
from common.pruning import marker_ids, check_subset


def run(task):
    src,m = task.prefix()
    out,cfg = task.out,task.cfg
    with TemporaryDirectory(dir=out) as work:
        tmp = Path(work)
        task.plink(src,["--indep-pairwise",cfg["window"],cfg["step"],cfg["r2"]],tmp,"ld",env="genotype")
        keep,drop = tmp/"ld.prune.in",tmp/"ld.prune.out"
        task.plink(src,["--extract",keep,"--indiv-sort","0","--make-bed"],tmp,"pruned",env="genotype")
        rows = check_subset(src,tmp/"pruned",marker_ids(keep),marker_ids(drop),task.ids,task.chroms)
        for suffix in (".bed",".bim",".fam"):
            (tmp/("pruned"+suffix)).rename(out/("pruned"+suffix))
        keep.rename(out/"prune.in")
        drop.rename(out/"prune.out")
    save(out/"pruning.tsv","Chrom_ID VCF_Chrom Input Kept Removed",rows)
    kept = sum(r[3] for r in rows)
    task.save(f"genotype PLINK 1.90b4.6。保留全部 {task.n:,} 份材料。原有 {m:,} 个 SNP，保留 {kept:,}，移除 {m-kept:,}。"
              f"逐格核对 {kept*task.n:,} 个分型，差异为 0。\n\n"
              "窗口及步长按 SNP 个数。仅用于 PCA 和祖源估计。没有移除位点时 prune.out 为空。",
              bed=out/"pruned.bed",bim=out/"pruned.bim",fam=out/"pruned.fam",
              kept=out/"prune.in",removed=out/"prune.out",pruning=out/"pruning.tsv")


if __name__=="__main__":
    run(stage("05A"))
