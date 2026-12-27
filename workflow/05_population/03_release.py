"""05C 核对结构、祖源、LD 与主面板的一致性，交付 06 所需的完整接口。"""
from collections import defaultdict
import gzip
import math
import shutil
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,save,content
from common.genotype import parameters
from common.bed import samples,read
from common.tools import tool


def decay(path,max_kb):
    bins=defaultdict(lambda:[0.,0])
    previous=0
    with gzip.open(path,"rt") as f:
        if f.readline().split()!=["#Dist","Mean_r^2","Mean_D'","Sum_r^2","Sum_D'","NumberPairs"]:
            raise ValueError("LD 输出列不符")
        for line in f:
            dist,mean,dm,total,dt,count=line.split()
            d,n=int(dist),int(count)
            if not previous<d<=max_kb*1000 or n<1:
                raise ValueError("LD 距离或配对数错误")
            previous=d
            for avg,s in [(mean,total),(dm,dt)]:
                if (avg,s)==("NA","NA") and avg==dm and mean!="NA":
                    continue
                if not (0<=float(avg)<=1 and 0<=float(s)<=n and math.isclose(float(s)/n,float(avg),abs_tol=.00010001)):
                    raise ValueError("LD 均值与合计不符")
            key=(d+999)//1000
            bins[key][0]+=float(total)
            bins[key][1]+=n
    return [[k,v[0]/v[1],v[1]] for k,v in sorted(bins.items())]


def package(out,deliver,seen):
    """只在用户选择独立交付时复制必要的衍生数据。复制后检查数据身份。"""
    target=out/"data"
    target.mkdir()
    for key,source in deliver.items():
        if source.parent==out:
            continue
        filename=source.name if source.suffix in (".bed",".bim",".fam") else key+source.suffix
        dest=target/filename
        if dest.exists():
            raise ValueError("交付名冲突 "+filename)
        shutil.copyfile(source,dest)
        if content(dest)!=seen[source]:
            raise ValueError("交付文件与来源不同 "+filename)
        seen[dest]=seen[source]
        deliver[key]=dest


def run(root,panel_id,run,structure_run,ancestry_run,standalone,skip_ld):
    out=fresh(location(root,"panels",panel_id,"05C",run))
    a=location(root,"panels",panel_id,"05A",structure_run)
    b=location(root,"panels",panel_id,"05B",ancestry_run)
    seen={}
    structure=receive(root,a,panel_id,verified=seen)
    ancestry=receive(root,b,panel_id,verified=seen)
    if ancestry.pop("structure_table")!=a/"inputs.tsv":
        raise ValueError("祖源与结构不是同一批")
    ids=samples(structure["bed"].with_suffix(""))
    for key in (structure["kinship_ids"],structure["covariates"],ancestry["panel"]):
        if [r["Sample_ID"] for r in records(key)]!=ids:
            raise ValueError("协变量、亲缘矩阵或祖源编号不匹配")
    cfg=parameters(structure["config"])["population"]
    table=structure.pop("qc_table")
    if table.parent.parent!=root/"panels"/panel_id/"03_genotype_qc" or not table.parent.name.startswith("03C_"):
        raise ValueError("03C 来源不符")
    ld=[]
    if not skip_ld:
        files=receive(root,table.parent,panel_id,"vcf","csi")
        tool("genotype",["PopLDdecay","-InVCF",files["vcf"],"-MaxDist",cfg["ld_max_kb"],
                         "-OutStat","decay"],out,"ld.log")
        ld=decay(out/"decay.stat.gz",cfg["ld_max_kb"])
    save(out/"ld.tsv","Upper_kb Mean_R2 Pairs",ld)
    state="NOT_REQUESTED" if skip_ld else ("OK" if ld else "NO_PAIRS")
    save(out/"ld_summary.tsv","State Max_kb Bins Pairs",[[state,cfg["ld_max_kb"],len(ld),sum(r[2] for r in ld)]])
    # 只交付下游实际读取的面板、按 ID 排列的矩阵、规则及来源，保留原文件。
    deliver={k:v for k,v in structure.items() if k not in ("core_ids","dense_ids","sparse_ids","meff_ids")}
    deliver.update(ancestry,ld=out/"ld.tsv",ld_summary=out/"ld_summary.tsv")
    if standalone:
        package(out,deliver,seen)
    status="独立交付，可整体移动 05C 批次目录，保持根目录下相对位置。" if standalone else "共享交付，需要保留 02、03 和 05A/B。"
    note=(f"材料 {len(ids)}，主标记 {len(read(deliver['bed'].with_suffix(''))[0])}。"
          f"LD 状态 {state}，{len(ld)} 个非空的 1 kb 区段。{status}"
          "复用时仍须与 04 记录的面板和参考来源相符。")
    finish(root,out,panel_id,note,deliver,verified=seen)


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--structure-run",required=True)
    p.add_argument("--ancestry-run",required=True)
    p.add_argument("--standalone",action="store_true",help="另存自足的 05C 关联输入")
    p.add_argument("--skip-ld",action="store_true",help="明确跳过 LD 描述，不提供衰减估计")
    run(**vars(p.parse_args()))
