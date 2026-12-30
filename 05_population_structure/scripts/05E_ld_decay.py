"""05E 逐条读取未剪枝的 03E VCF。PopLDdecay 按物理距离计算 r²，按有效位点对加权汇总。"""
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import math
import re
import sys

import pysam

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import figure, save_figure, run_tool, stage


def read_bins(path,limit,width):
    """距离为 bp，分组区间为 (左端, 右端]。输入均值和合计仅保留四位小数。"""
    previous = 0
    with gzip.open(path,"rt") as stream:
        if stream.readline().split()!=["#Dist","Mean_r^2","Mean_D'","Sum_r^2","Sum_D'","NumberPairs"]:
            raise ValueError(f"LD 统计表头不符 {path}")
        for line in stream:
            dist,avg,_,total,_,count = line.split()
            d,r,s,n = int(dist),float(avg),float(total),int(count)
            if (not previous<d<=limit or n<=0 or not 0<=r<=1 or not 0<=s<=n
                    or not math.isclose(s/n,r,abs_tol=.00010001)):
                raise ValueError(f"LD 距离、位点对数或 r² 统计不符 {line}")
            previous = d
            yield (d-1)//width,s,n


def aggregate(bins,rows):
    for index,total,n in rows:
        bins[index][0]+=total
        bins[index][1]+=n


def crossing(points,threshold):
    """只报告首次跨过参考线的实测分箱，不外推。"""
    if not points:
        return "NO_PAIRS","NA"
    if points[0][1]<=threshold:
        return "BELOW_AT_START","NA"
    for previous,now in zip(points,points[1:]):
        if now[1]<=threshold:
            if previous[0]+1!=now[0]:
                return "GAP_AT_CROSSING","NA"
            return "CROSSED",now[0]
    return "NOT_REACHED","NA"


def write_chrom(vcf,header,chrom,path):
    # 一次只保留一条染色体的临时输入，避免把全组装载入内存。
    count,previous = 0,0
    with gzip.open(path,"wt",compresslevel=1) as dst:
        dst.write(header)
        for row in vcf.fetch(chrom):
            name,pos,_ = row.split("\t",2)
            if name!=chrom or int(pos)<=previous:
                raise ValueError(f"VCF 坐标顺序或染色体错误 {chrom}")
            previous = int(pos)
            dst.write(row+"\n")
            count+=1
    return count


def groups(task):
    result = [("ALL","",task.ids)]
    if task.cfg["by_group"]:
        for name in sorted(set(task.groups)-{""}):
            result.append(("GROUP",name,[s for s,g in zip(task.ids,task.groups,strict=True) if g==name]))
    return result


def calculate(tmp,vcf,subset,cfg,stem,m):
    # 显式传入 3.42 的默认过滤条件，记录各亚群实际使用的位点数。
    opts = ["PopLDdecay","-InVCF",vcf,"-MaxDist",cfg["max_distance_kb"],"-OutType",1,
            "-MAF",cfg["min_maf"],"-Het",cfg["max_het"],"-Miss",cfg["max_missing"],"-OutStat",stem]
    if subset:
        opts+=["-SubPop",subset]
    log = tmp/(stem+".log")
    run_tool("genotype",opts,tmp,log)
    text = log.read_text(errors="replace")
    observed = re.findall(r"Remain SNP Number\s*:\s*(\d+)",text)
    if len(observed)!=1 or int(observed[0])>m or "ALL done" not in text:
        raise ValueError(f"LD 软件没有完整报告使用的 SNP 数 {text[-500:]}")
    if subset:
        found = re.findall(r"subPop samples\[found in VCF\] is\s+(\d+)",text)
        if found!=[str(len(subset.read_text().splitlines()))]:
            raise ValueError(f"LD 亚群样本与 VCF 不一致 {text[-500:]}")
    series = read_bins(tmp/(stem+".stat.gz"),cfg["max_distance_kb"]*1000,cfg["bin_kb"]*1000)
    return int(observed[0]),series


def draw(task,curves,threshold):
    fig = figure("Linkage disequilibrium by distance",
                 f"{task.owner}    /    {task.n:,} samples    /    Pair-weighted mean by distance bin",10.5,6.5)
    ax = fig.add_axes([.09,.14,.72,.67])
    colors = ["#096756","#CD7825","#486AA5","#8B547F","#749F48","#AA574A"]
    for i,(name,points) in enumerate(curves):
        if points:
            x,y = zip(*points)
            ax.plot(x,y,label=name,lw=1.6,ms=3,marker=".",color=colors[i%len(colors)])
    ax.axhline(threshold,color="#857768",linestyle="--",linewidth=1,label=f"Reference {threshold:g}")
    upper = max([threshold]+[y for _,pts in curves for _,y in pts])
    ax.set(xlabel="Physical distance (kb, bin upper bound)",ylabel="Mean r²",
           ylim=(0,min(1.025,1.12*upper)))
    ax.grid(axis="y",color="#DBE8E3")
    if not any(points for _,points in curves):
        ax.text(.5,.5,"No valid SNP pairs",ha="center",transform=ax.transAxes)
    ax.legend(loc="upper left",bbox_to_anchor=(1,.98),frameon=False)
    save_figure(fig,task.out/"ld_decay.pdf")


def run(task):
    cfg,out = task.cfg,task.out
    path = task.read("03E","vcf","panel.vcf.gz")
    index = task.read("03E","index","panel.vcf.gz.csi")
    cohorts = groups(task)
    totals = [defaultdict(lambda:[0.,0]) for _ in cohorts]
    markers = [0]*len(cohorts)
    detail,values,summary,curves = [],[],[],[]
    with pysam.TabixFile(str(path),index=str(index)) as vcf, TemporaryDirectory(dir=out) as work:
        tmp = Path(work)
        header = list(vcf.header)
        if not header or header[-1].split("\t")[9:]!=task.ids:
            raise ValueError("VCF 和 FAM 样本顺序不同")
        header = "\n".join(header)+"\n"
        snps = [r["Name"] for r in task.chroms.values() if int(r["SNPs"])]
        if list(vcf.contigs)!=snps:
            raise ValueError("CSI 染色体与 03E 登记不一致")
        subsets = {}
        for j,(scope,_,members) in enumerate(cohorts):
            if scope=="GROUP":
                subsets[j] = tmp/f"g{j}.txt"
                subsets[j].write_text("\n".join(members)+"\n")
        for c,r in task.chroms.items():
            chrom,m = r["Name"],int(r["SNPs"])
            if not m:
                continue
            print(f"LD {chrom}  {m:,} SNP",flush=True)
            with TemporaryDirectory(dir=tmp) as folder:
                directory = Path(folder)
                small = directory/"chr.vcf.gz"
                if write_chrom(vcf,header,chrom,small)!=m:
                    raise ValueError(f"VCF 的 {chrom} 位点数与 03E 不符")
                for j,(scope,label,members) in enumerate(cohorts):
                    if len(members)<3:
                        continue
                    kept,rows = calculate(directory,small,subsets.get(j),cfg,f"g{j}",m)
                    local = defaultdict(lambda:[0.,0])
                    aggregate(local,rows)
                    npairs = sum(v[1] for v in local.values())
                    if npairs>kept*(kept-1)//2:
                        raise ValueError("LD 有效位点对数超过理论上限")
                    aggregate(totals[j],((i,*v) for i,v in local.items()))
                    markers[j]+=kept
                    detail.append([scope,label,chrom,m,kept,npairs])
    width,limit = cfg["bin_kb"],cfg["max_distance_kb"]
    for j,(scope,label,members) in enumerate(cohorts):
        points,curve = [],[]
        for i,(total,n) in sorted(totals[j].items()):
            upper = min((i+1)*width,limit)
            values.append([scope,label,i*width,upper,total/n,n])
            points.append((i,total/n))
            if len(points)>1 and points[-2][0]+1!=i:
                curve.append((i*width,float("nan")))  # 不用连线填补无观测的区段
            curve.append((upper,total/n))
        state,hit = crossing(points,cfg["reference_r2"])
        if len(members)<3:
            state = "TOO_FEW_SAMPLES"
        right = min((hit+1)*width,limit) if hit!="NA" else "NA"
        pairs = sum(v[1] for v in totals[j].values())
        summary.append([scope,label,len(members),markers[j],pairs,len(points),state,right])
        curves.append(("All samples" if scope=="ALL" else task.plot_name(label),curve))
    save(out/"ld_decay.tsv","Scope Group From_kb To_kb Mean_r2 Pairs",values)
    save(out/"ld_summary.tsv","Scope Group N SNPs Pairs Bins Status First_Bin_Upper_kb",summary)
    save(out/"ld_by_chromosome.tsv","Scope Group VCF_Chrom Input SNPs Pairs",detail)
    draw(task,curves,cfg["reference_r2"])
    task.save(f"未剪枝面板共 {task.m:,} 个 SNP，{task.n:,} 份材料。全体有效位点对 {summary[0][4]:,}。"
              f"另登记 {len(cohorts)-1} 个已知亚群。\n\n"
              "按同染色体内有效位点对数加权。首个分箱已低于参考线、范围内未达到、跨越空缺区间或没有有效对时，不估计距离。"
              "小于 3 份的组只记录状态。分箱上界是描述性结果，不代表每个关联位点的边界。",
              ld=out/"ld_decay.tsv",summary=out/"ld_summary.tsv",by_chrom=out/"ld_by_chromosome.tsv",
              plot=out/"ld_decay.pdf")


if __name__=="__main__":
    run(stage("05E"))
