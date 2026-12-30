"""07C 独立复核。原始 VCF 只取深度，所有分析剂量来自 03E。"""
from copy import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import math
import shutil
from xml.parsers import expat

import numpy as np
import pysam

from common.files import records, valid
from common.population import run_tool
from mixed_model import fit, screening, collinear
from post_data import read_stats
from study_data import check_response,decode

DEPTH = ("Trait_ID Region_ID Variant_ID VCF_Chrom POS Start End Panel_N N N_DP Median_DP "
         "N_REF N_HET N_ALT N_Missing Median_DP_REF Median_DP_HET Median_DP_ALT Median_DP_Missing "
         "Local_Records Local_Valid_DP Local_Mean_DP Depth_Status")
COMPLETE = ("Trait_ID Region_ID Variant_ID N Complete_N Missing Missing_Pheno Main_Beta Main_P "
            "Complete_Beta Complete_SE Complete_P Status")
SPLIT = ("Trait_ID Region_ID Target Condition_Region Condition CHR Start End N Complete_N "
         "Base_Beta Base_P Conditional_Beta Conditional_SE Conditional_P Status")


def raw_input(d):
    task = d.task
    path = task.read("02B","variants")
    index = task.read("02B","index")
    ids = [r["Sample_ID"] for r in records(task.read("02B","samples","samples.tsv"))]
    if len(set(ids))!=len(ids) or not set(d.ids)<=set(ids):
        raise ValueError("02B 原始名单与 03E 材料不一致")
    with pysam.VariantFile(str(path),index_filename=str(index)) as raw:
        if list(raw.header.samples)!=ids or not set(d.names.values())<=set(raw.header.contigs):
            raise ValueError("02B 原始 VCF 的材料顺序或染色体不符")
    return path,index


def depth_check(raw,d,t,q,g,obs,pad):
    c,pos,key = q["CHR"],int(q["Rep_BP"]),q["Rep_SNP"]
    chrom = d.names[c]
    lo,hi = max(1,pos-pad),min(d.limits[c],pos+pad)
    ids = [s for s,keep in zip(d.ids,obs,strict=True) if keep]
    ref = key.split(":")[2]
    alt = key.split(":")[3]
    count = valid_dp = total = 0
    depths = None
    for record in raw.fetch(chrom,lo-1,hi):
        if not lo<=record.pos<=hi:
            continue
        count+=1
        target = record.pos==pos and record.ref==ref and record.alts==(alt,)
        if "DP" in record.format:
            values = [record.samples[s]["DP"] for s in ids]
            if any(v is not None and (type(v) is not int or v<0) for v in values):
                raise ValueError("02B FORMAT/DP 非单个非负整数")
            arr = np.asarray(values,dtype=float)
            valid_dp+=int(np.isfinite(arr).sum())
            total+=float(np.nansum(arr))
        elif target:
            arr = np.full(len(ids),np.nan)
        if target:
            if depths is not None:
                raise ValueError("02B 代表位点重复 "+key)
            depths = arr
    if depths is None:
        raise ValueError("02B 中未找到匹配的 CHR/POS/REF/ALT "+key)
    def median(x):
        a = x[np.isfinite(x)]
        return float(np.median(a)) if len(a) else "NA"
    groups = [depths[g[obs]==i] for i in (0,1,2,-1)]
    usable = int(np.isfinite(depths).sum())
    state = ("NO_DP" if not usable else "PARTIAL_DP" if usable<len(ids) else "OK")
    return [t,q["Region_ID"],key,chrom,pos,lo,hi,d.n,len(ids),usable,median(depths),
            *map(len,groups),*map(median,groups),count,valid_dp,total/valid_dp if valid_dp else "NA",state]


def refit(d,t,target,condition,idx,metadata):
    """按完整病例截取有效表型。保留 06A 原协变量和 K，在同一 FAM 顺序下提交 GEMMA。"""
    i = idx.index(target)
    x = idx.calls([target]+([condition] if condition else []))
    obs = np.isfinite(d.y[t]) & (x[target]>=0)
    cov = d.cov
    if condition:
        dosage = x[condition]
        obs &= dosage>=0
        cov = np.column_stack((cov,np.maximum(dosage,0)))
    sub = copy(d)
    sub.step = "06E"  # 复用已验证的 GEMMA 条件检验读写器，只输出 07C 表。
    sub.y = {t:np.where(obs,d.y[t],np.nan)}
    reason = check_response(sub.y[t],cov,d.rules["min_observed"])
    n = int(obs.sum())
    if reason=="OK":
        values = x[target][obs]
        _,af,flags = screening(values[None,:],d.scan)
        if flags[0]:
            reason = flags[0].upper()
        elif collinear(values,af[0],np.linalg.qr(cov[obs])[0]):
            reason = "MODEL_COLLINEAR"
    if reason!="OK":
        return n,["NA","NA","NA",reason]
    with TemporaryDirectory(dir=d.out) as tmp:
        folder = Path(tmp)/"scan"
        result = fit(sub,t,folder,cov,{target:(i,metadata[i][0])})
        row, = read_stats(folder/"statistics.tsv.gz")
        if row["Variant_ID"]!=target or result["N"]!=n:
            raise ValueError("复核标记或有效人数不符")
        if row["Status"]=="OK":
            return n,[row["Beta"],row["SE"],row["P"],"OK"]
        return n,["NA","NA","NA",row["Status"]]


def diagnostics(d,t,regions,idx,metadata,obs,raw,cfg):
    depth,complete,conditions = [],[],[]
    selected = {"Tier 1","Tier 2"}
    cases = list(regions.values())
    for q in cases:
        if q["Evidence_Tier"] not in selected:
            continue
        key = q["Rep_SNP"]
        x = idx.calls([key])[key]
        depth.append(depth_check(raw,d,t,q,x,obs,cfg["depth_bp"]))
        miss,mobs = float((x<0).mean()),float((x[obs]<0).mean())
        if not (math.isclose(miss,float(q["Missing"])) and math.isclose(mobs,float(q["Missing_Pheno"]))):
            raise ValueError("07B 与 03E 缺失率冲突 "+key)
        n = int((obs&(x>=0)).sum())
        stats = ["NA","NA","NA","NOT_TRIGGERED"]
        if max(miss,mobs)>cfg["review_missing"]:
            n,stats = refit(d,t,key,None,idx,metadata)
        complete.append([t,q["Region_ID"],key,int(obs.sum()),n,miss,mobs,*metadata[idx.index(key)][2:],*stats])
    groups = {}
    for q in cases:
        if int(q["Signal_Count"])>1:
            groups.setdefault((q["CHR"],q["Parent_Start"],q["Parent_End"]),[]).append(q)
    for parts in groups.values():
        parts.sort(key=lambda r:int(r["Signal_Index"]))
        if [int(r["Signal_Index"]) for r in parts]!=list(range(1,int(parts[0]["Signal_Count"])+1)):
            raise ValueError("07B 拆分子区间不完整")
        for a,b in zip(parts,parts[1:]):
            if not {a["Evidence_Tier"],b["Evidence_Tier"]}&selected:
                continue
            for q,other in ((a,b),(b,a)):
                target,anchor,c = q["Rep_SNP"],other["Rep_SNP"],q["CHR"]
                pos = int(q["Rep_BP"])
                l,r = max(1,pos-cfg["local_bp"]),min(d.limits[c],pos+cfg["local_bp"])
                if l<=int(other["Rep_BP"])<=r:
                    n,stats = refit(d,t,target,anchor,idx,metadata)
                else:
                    n,stats = "NA",["NA","NA","NA","OUTSIDE_LOCAL"]
                conditions.append([t,q["Region_ID"],target,other["Region_ID"],anchor,c,l,r,int(obs.sum()),n,
                                  *metadata[idx.index(target)][2:],*stats])
    return depth,complete,conditions


def verify_svg(path):
    """按流检查 SVG 格式，避免将整幅高密度 LD 图解析成常驻内存的对象树。"""
    parser = expat.ParserCreate()
    roots = []
    def root(name,attrs):
        roots.append(name)
        parser.StartElementHandler = None
    parser.StartElementHandler = root
    with path.open("rb") as f:
        parser.ParseFile(f)
    if roots!=["svg"]:
        raise ValueError("LDBlockShow SVG 格式错误")


def ld_plot(d,t,row,idx,obs,metadata,cfg,files):
    """只绘制该窗中可用的观测样本分型。图中的描述性 r² 与白化后的精细定位 LD 分开。"""
    c,chrom,w = row["CHR"],row["VCF_Chrom"],valid(row["Window_ID"])
    start,stop = int(row["Start"]),int(row["End"])
    # 不让极低频、不可用或单态的输入导致绘图软件在空窗口失败。
    lo,hi = row["lo"],row["hi"]
    g = decode(idx.bed[lo:hi],d.n)[:,obs]
    calls = (g>=0).sum(axis=1)
    alt = np.maximum(g,0).sum(axis=1)
    maf = np.minimum(alt,2*calls-alt)/np.maximum(2*calls,1)
    chosen = {metadata[i][0][2] for i in range(lo,hi)
              if metadata[i][1]=="OK" and maf[i-lo]>=cfg["min_maf"]}
    if len(chosen)<2:
        return "TOO_FEW_SNPS"
    src = d.task.read("03E","vcf","panel.vcf.gz")
    if not d.task.read("03E","index").samefile(Path(str(src)+".csi")):
        raise ValueError("03E 的 VCF 索引不一致")
    folder = d.out/"ldblocks"/valid(t)
    folder.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=d.out) as tmp:
        work = Path(tmp)
        (work/"samples").write_text("".join(s+"\n" for s,ok in zip(d.ids,obs,strict=True) if ok))
        (work/"positions.tsv").write_text("".join(f"{chrom}\t{p}\t{p}\n" for p in sorted(chosen)))
        run_tool("genotype",["bcftools","view","--no-version","-S","samples","-R","positions.tsv",
                             "-Oz","-o","local.vcf.gz",src],work,work/"bcftools.log")
        # 工具只接触临时文件。核对 VCF 身份与样本后再交给 LDBlockShow。
        seen = set()
        with gzip.open(work/"local.vcf.gz","rt") as vcf:
            for line in vcf:
                if line.startswith("##"):
                    continue
                fields = line.strip().split("\t")
                if line.startswith("#CHROM"):
                    if fields[9:]!=[s for s,ok in zip(d.ids,obs) if ok]:
                        raise ValueError("LD 图样本顺序不符")
                    continue
                pos = int(fields[1])
                if (fields[0]!=chrom or fields[2]!=f"{c}:{pos}:{fields[3]}:{fields[4]}" or pos in seen):
                    raise ValueError("LD 图与 03E 坐标或等位基因不一致")
                seen.add(pos)
        if seen!=chosen:
            raise ValueError("LD 图窗口缺少指定标记")
        run_tool("genotype",["LDBlockShow","-InVCF","local.vcf.gz","-Region",f"{chrom}:{start}-{stop}",
                  "-OutPut","ld","-BlockType",2,"-SeleVar",2,"-MAF",cfg["min_maf"],
                  "-Miss",d.scan["max_missing"]],work,work/"ld.log")
        svg = work/"ld.svg"
        if not svg.exists():
            raise RuntimeError("LDBlockShow 未返回图形 "+(work/"ld.log").read_text()[-600:])
        with gzip.open(work/"ld.site.gz","rt") as f:
            points = [line.split()[:2] for line in f if line.strip()]
        if (len(points)<2 or any(k!=chrom or int(pos) not in chosen for k,pos in points)
                or len({p for _,p in points})!=len(points)):
            raise ValueError("LDBlockShow 返回了不属于窗口的标记或标记不足")
        verify_svg(svg)
        for ext in ("svg","site.gz","TriangleV.gz","blocks.gz"):
            source = work/("ld."+ext)
            target = folder/(w+"."+ext)
            shutil.copyfile(source,target)
            files[f"ld_{t}_{w}_{ext}"]=target
    return "OK" if len(points)==len(chosen) else "PARTIAL_SITE_FILTER"
