"""07B 的区间规则。全体与性状有效样本分别取共同实测分型，绝不用填补值计算 LD。"""
from array import array
from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import combinations
import math
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

from common.population import run_tool
from common.post import A_MODELS, B_MODELS, FORMAL
from study_data import decode,marker_rows


class Positions:
    """保存每条染色体的有序坐标。仅为候选位点解码分型。"""
    def __init__(self,d):
        self.positions = {c:array("q") for c in d.chr}
        self.offset = {}
        for i,(c,key,p,ref,alt) in enumerate(marker_rows(d.bim)):
            if not 1<=p<=d.limits[c]:
                raise ValueError("03E 坐标越界 "+key)
            self.offset.setdefault(c,i)
            self.positions[c].append(p)
        if any(len(v)!=int(d.chr[c]["SNPs"]) for c,v in self.positions.items()):
            raise ValueError("03E 染色体位点数与清单不符")
        self.bed,self.n = d.packed(),d.n

    def index(self,key):
        c,p,ref,alt = key.split(":")
        pos = self.positions[c]
        i = bisect_left(pos,int(p))
        if i==len(pos) or pos[i]!=int(p):
            raise ValueError("未在 03E 中找到 "+key)
        return self.offset[c]+i

    def calls(self,keys):
        return {k:decode(self.bed[self.index(k)],self.n) for k in sorted(keys)}


def r2(x,y):
    valid = (x>=0)&(y>=0)
    n = int(valid.sum())
    a,b = x[valid].astype(np.int64),y[valid].astype(np.int64)
    sx,sy = int(a.sum()),int(b.sum())
    den = (n*int(a@a)-sx*sx)*(n*int(b@b)-sy*sy)
    return n,(n*int(a@b)-sx*sy)**2/den if den else None


def gt_check(x,obs,minimum):
    result = []
    for sub in (x,x[obs]):
        hom = min(int((sub==0).sum()),int((sub==2).sum()))
        result.extend([hom,float((sub<0).mean())])
    flag = "LOW_HOM_PANEL" if result[0]<minimum else "LOW_HOM_OBSERVED" if result[2]<minimum else "PASS"
    return flag,result


def order(h):
    return (h["p"] is None,h["p"] if h["p"] is not None else 1,
            -(h["lod"] or 0),h["pos"],h["key"],h["step"])


def counts(hits,bonf,peff):
    hits = [h for h in hits if h.get("qc","PASS")=="PASS"]
    a = [h for h in hits if h["step"] in A_MODELS]
    return (len({h["step"] for h in a}),len({h["step"] for h in a if h["p"]<bonf}),
            len({h["step"] for h in a if h["p"]<peff}) if peff is not None else None,
            len({h["step"] for h in hits if h["step"] in B_MODELS}))


def decision(regional, linked):
    """局部选点时两组计数均用本候选的直接证据，终评才允许使用全区 A1。"""
    _, a1, a2, b = linked
    if a1 >= 1 and b >= 1:
        return "Tier 1", "STRICT_AND_MULTI"
    if a1 >= 3:
        return "Tier 1", "STRICT_SINGLE_ONLY"
    if regional[1] >= 1:
        return "Tier 2", "REGIONAL_A1"
    if a2 is not None and a2 >= 1 and b >= 1:
        return "Tier 2", "LINKED_A2_AND_MULTI"
    return "Tier 3", "INSUFFICIENT_SUPPORT"


def tier(values):
    return decision(values, values)[0]


def candidate_evidence(key, leads, calls, threshold, bonf, peff):
    """一处变异只比较一次。缺失的配对记录共同实测数和原因，不补零。"""
    linked, missing, pairs = [], [], []
    for other, group in sorted(leads.items()):
        if group[0]["qc"] != "PASS":  # 仅作风险追溯的孤立坐标没有合格支持。
            continue
        n, value = r2(calls[key], calls[other])
        pairs.append(f"{other}={n}")
        if value is None:
            why = "NO_COMMON_CALL" if n == 0 else "ZERO_VARIANCE"
            missing.append(f"{other}={why}")
        elif value >= threshold:
            linked.extend(group)
    local = counts(linked, bonf, peff)
    priority = 4 if missing else {"Tier 1":1, "Tier 2":2, "Tier 3":3}[tier(local)]
    detail = [priority, len(linked), len(leads[key]), *local,
              ",".join(pairs) or "NA", ",".join(missing) or "NA"]
    return detail


def representative(hits, calls, threshold, bonf, peff):
    # 先按模型取最小 P 主峰，再按变异合并同位点提名。06N 不在候选集合。
    leads = {}
    by_key = defaultdict(list)
    for h in sorted(hits, key=order):
        if h["step"] in FORMAL and h["step"] not in leads:
            leads[h["step"]] = h
            by_key[h["key"]].append(h)
    ranked = []
    for key, group in by_key.items():
        detail = candidate_evidence(key, by_key, calls, threshold, bonf, peff)
        for h in group:
            h["candidate"] = detail
        priority, linked, exact = detail[:3]
        best = min(group, key=order)
        gemma = any(h["step"] == "06B" for h in group)
        rank = (priority, -linked, -exact, not gemma, best["p"], best["pos"], key, best["step"])
        ranked.append((rank, best))
    if not ranked:
        raise ValueError("区间没有正式模型主峰")
    return min(ranked, key=lambda item: item[0])[1], leads


def is_seed(h,eligible,pad,bonf):
    if h["step"] not in FORMAL:
        return False
    if h["step"] in B_MODELS or h["p"]<bonf:
        return True
    return any(x["step"] in A_MODELS and x["step"]!=h["step"] and
               x["c"]==h["c"] and abs(x["pos"]-h["pos"])<=pad for x in eligible)


def physical(hits,blocks,length,cfg):
    pad = cfg["seed_bp"]
    spans = []
    for h in hits:
        low,high = max(1,h["pos"]-pad),min(length,h["pos"]+pad)
        # BPEA 以原始种子为准，不沿新边界反复扩张。
        stretch = [(l,r) for l,r in blocks if l<=high and r>=low]
        spans.append((min([low]+[x[0] for x in stretch]),max([high]+[x[1] for x in stretch])))
    merged = []
    for low,high in sorted(spans):
        if not merged or low-merged[-1][1]-1>cfg["merge_gap_bp"]:
            merged.append([low,high])
        else:
            merged[-1][1] = max(high,merged[-1][1])
    return merged


def split(bounds,seeds,calls,obs,blocks,cfg):
    """只在所有跨越切口的种子对均支持分开时才切。排除远端强连锁跨过第三峰的情况。"""
    pad,cutoff = cfg["seed_bp"],cfg["local_r2"]
    markers = sorted({(h["pos"],h["key"]) for h in seeds})
    cuts,notes = {},set()
    for (a,_),(b,_) in zip(markers,markers[1:]):
        if b-a<=pad:
            continue
        left,right = min(a+pad,(a+b)//2),max(b-pad,(a+b)//2+1)
        # 未触及任一原始种子邻域的孤立 BPEA 区间不改变切口。
        if any(l<right and r>left and (l<=a+pad or r>=b-pad) for l,r in blocks):
            notes.add("REVIEW_BPEA")
        else:
            cuts[left,right]=[0.,0.]
    for (a,k),(b,u) in combinations(markers,2):
        if not cuts:
            break
        crossed = [cut for cut in cuts if a<=cut[0]<b]
        if not crossed:
            continue
        x,y = calls[k],calls[u]
        p,q = r2(x,y)[1],r2(x[obs],y[obs])[1]
        if p is None or q is None:
            notes.add("REVIEW_MISSING_LD")
        elif (p>=cutoff)!=(q>=cutoff):
            notes.add("REVIEW_LD_DISAGREEMENT")
        elif p>=cutoff:
            notes.add("KEEP_LINKED")
        else:
            for cut in crossed:
                v = cuts[cut]
                v[0],v[1] = max(v[0],p),max(v[1],q)
            continue
        for cut in crossed:
            del cuts[cut]
    if cuts:
        notes.add("SPLIT_LOW_LD")
    starts = [bounds[0]]+[r for l,r in cuts]
    ends = [l for l,r in cuts]+[bounds[1]]
    label = ",".join(sorted(notes)) or "SINGLE"
    maxima = [max((v[i] for v in cuts.values()),default="NA") for i in (0,1)]
    return list(zip(starts,ends)),label,maxima


def form_regions(hits,calls,obs,blocks,limits,cfg,bonf,peff):
    if any(h["step"] not in FORMAL for h in hits):
        raise ValueError("正式区间中混入探索或复核证据")
    eligible = [h for h in hits if h["qc"]=="PASS"]
    pad = cfg["seed_bp"]
    for h in hits:
        h["seed"] = h["qc"]=="PASS" and is_seed(h,eligible,pad,bonf)
    regions = []
    for c,length in limits.items():
        seeds = [h for h in eligible if h["seed"] and h["c"]==c]
        for low,high in physical(seeds,blocks.get(c,[]),length,cfg):
            inside = [h for h in seeds if low<=h["pos"]<=high]
            pieces,note,maximum = split((low,high),inside,calls,obs,blocks.get(c,[]),cfg)
            for i,(l,r) in enumerate(pieces,1):
                group = [h for h in eligible if h["c"]==c and l<=h["pos"]<=r]
                if not any(h["seed"] for h in group):
                    raise ValueError("分割窗口丢失种子位点")
                regions.append(dict(c=c,start=l,end=r,parent=(low,high),part=i,nparts=len(pieces),
                                    signal=note,maxima=maximum,hits=group,rejected=False))
        # 强信号若未通过样本质控仍须可查，不允许它连接或扩大合格区间。
        rejected = defaultdict(list)
        for h in hits:
            if h["c"]!=c or h["qc"]=="PASS" or (h["step"] in A_MODELS and h["p"]>=bonf):
                continue
            if not any(g["c"]==c and g["start"]<=h["pos"]<=g["end"] for g in regions):
                rejected[h["pos"]].append(h)
        for p,group in rejected.items():
            regions.append(dict(c=c,start=p,end=p,parent=(p,p),part=1,nparts=1,signal="QC_REJECTED",
                                maxima=["NA","NA"],hits=group,rejected=True))
    regions.sort(key=lambda q:(int(q["c"]),q["start"],q["end"]))
    for i,q in enumerate(regions,1):
        q["id"] = f"Q{i:05d}"
        q["rep"],q["leads"] = representative(q["hits"],calls,cfg["direct_r2"],bonf,peff)
        for h in q["hits"]:
            h["region"] = q["id"]
    return regions


def tiles(pos,start,end,max_bp,max_snps):
    """1 起点闭区间。以 03E 全标记计数，不靠过滤后的数量放宽窗口上限。"""
    if not (start>=1 and start<=end and min(max_bp,max_snps)>=1):
        raise ValueError("无效的定位窗口")
    left = start
    while left<=end:
        lo = bisect_left(pos,left)
        right = min(end,left+max_bp-1)
        if bisect_right(pos,right)-lo>max_snps:
            right = pos[lo+max_snps-1]
        n = bisect_right(pos,right)-lo
        if n>max_snps or right<left:
            raise ValueError("重复坐标导致无法在 SNP 限额内切窗")
        if n:
            yield left,right,n
        left = right+1


def plink_ld(d,keys,calls):
    """用 PLINK 独立复核代表及模型主峰间的实测剂量 r²。所有阈值按未四舍五入的值判断。"""
    result = {}
    if len(keys)<2:
        return result
    with TemporaryDirectory(dir=d.out) as tmp:
        path = Path(tmp)
        (path/"ids").write_text("\n".join(sorted(keys))+"\n")
        run_tool("genotype",["plink","--bfile",d.bed.with_suffix(""),"--keep-allele-order",
                 "--extract","ids","--allow-no-sex","--chr-set",max(map(int,d.chr)),
                 "no-x","no-y","no-xy","no-mt","--r2","inter-chr","--ld-window-r2",0,
                 "--threads",d.task.jobs,"--memory",2048,"--out","ld"],path,path/"stdout")
        with (path/"ld.ld").open() as f:
            header = next(f,"").split()
            if not {"SNP_A","SNP_B","R2"}<=set(header):
                raise ValueError("LD_CALC_FAILED 缺少 PLINK LD 表头")
            for line in f:
                row = dict(zip(header,line.split(),strict=True))
                a,b = sorted((row["SNP_A"],row["SNP_B"]))
                if a==b or a not in keys or b not in keys or (a,b) in result:
                    raise ValueError("LD 配对重复或包含未知位点")
                raw = float(row["R2"])
                exact = r2(calls[a],calls[b])[1]
                if math.isnan(raw):
                    if exact is not None:
                        raise ValueError("LD_CALC_FAILED PLINK 返回无效 r²")
                elif exact is None or not math.isclose(raw,exact,rel_tol=1e-5,abs_tol=1e-9):
                    raise ValueError(f"PLINK 与实测剂量 r² 不一致 {a} {b}")
                result[a,b]=exact
    expected = len(keys)*(len(keys)-1)//2
    if len(result)!=expected:
        # PLINK 1.9 会省略共同实测数为零或共同子集单态的配对。
        # 只能为从原始剂量独立确认不可估计的配对记 NA。漏掉有效配对仍是错误。
        returned = len(result)
        for a,b in combinations(sorted(keys),2):
            if (a,b) in result:
                continue
            if r2(calls[a],calls[b])[1] is not None:
                kind = "LD_PARTIAL_MISSING" if returned else "LD_CALC_FAILED"
                raise ValueError(f"{kind} PLINK 返回 {returned}/{expected} 对，缺少 {a} {b}")
            result[a,b] = None
    return result


def clusters(regions,values,cutoff):
    parent = {q["id"]:q["id"] for q in regions}
    def find(k):
        while parent[k]!=k:
            k = parent[k]
        return k
    for a,b in combinations(regions,2):
        if a["c"]==b["c"] and not (a["rejected"] or b["rejected"]):
            val = values[tuple(sorted((a["rep"]["key"],b["rep"]["key"])))]
            if val is not None and val>=cutoff:
                x,y = sorted((find(a["id"]),find(b["id"])))
                parent[y] = x
    return {key:find(key) for key in parent}
