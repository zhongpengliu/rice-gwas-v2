"""03B　对 03A 的全部分型材料做样本评估，输出建议和每一对的证据。
单步运行  snakemake qc_samples
先看 03B_新版本/report.md 和 review.tsv。本步不改分型，不决定最终名单。
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
import csv
import gzip
import math
import subprocess
import sys
import json

import numpy as np
import pysam
import yaml

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent)]
from importlib import import_module
calls = import_module("03A_calls")
import policy
from common.files import arguments, fresh, finish, location, manifest, receive, records, save, unique, valid
from common.inputs import sample_id
from common.paths import distinct_files, required_file

PLINK = calls.GENO / "bin/plink"
SCOPES = policy.SCOPES
LEVELS = ("PASS", "WARN", "REVIEW", "HOLD")
GT = {(0, 0): 0, (0, 1): 1, (1, 0): 1, (1, 1): 2, (None, None): -1}


def parameters(path):
    return policy.sample_rules(policy.parameters(path, "03B"))


@lru_cache(None)
def fraction(value):
    # 用计数交叉相乘比较比例，避免 0.1 和临界值的舍入误差。
    return Fraction(str(value)).as_integer_ratio()


def products(count, total, cutoff):
    a, b = fraction(cutoff)
    # 长小数配置可能使 int64 交叉乘积溢出。仅这种情形改用 Python 整数。
    if isinstance(count,np.ndarray) and b > 2**30:
        count = count.astype(object)
        if isinstance(total,np.ndarray):
            total = total.astype(object)
    return count*b, total*a


def above(count, total, cutoff):
    left, right = products(count,total,cutoff)
    return left > right


def at_least(count, total, cutoff):
    left, right = products(count,total,cutoff)
    return left >= right


def ratio(x, n):
    return f"{x/n:.10g}" if n else "NA"


def inputs(root, panel_id, source, cfg):
    """沿指定的 03A 表找 02B。只验证本步实际依赖的文件，不读原始 VCF。"""
    a = location(root, "panels", panel_id, "03A", source)
    table = required_file(a, "inputs.tsv")
    reg = manifest(a, panel_id)
    b = required_file(root, reg["panel_table"]["Path"]).parent
    if not b.name.startswith("02B_") or b != location(root, "panels", panel_id, "02B", b.name[4:]):
        raise ValueError("03A 引用的 02B 并非此面板")
    expected = dict(panel_table=b/"inputs.tsv", samples=b/"samples.tsv",
                    chromosomes=b/"chromosomes.tsv", calls=a/"calls.tsv")
    upstream = manifest(b, panel_id)
    expected["reference_table"] = required_file(root, upstream["reference_table"]["Path"])
    for key in ("samples","chromosomes","reference_table"):
        if any(upstream[key][k] != reg[key][k] for k in ("Path","Bytes","Content_ID")):
            raise ValueError(f"02B 与 03A 登记不一致 {key}")
    for key, path in expected.items():
        if required_file(root, reg[key]["Path"]) != path:
            raise ValueError(f"交接路径不符 {key}")
    meta = unique(records(expected["samples"]), "Sample_ID")
    fields = "Sample_ID VCF_Order Name Subspecies Source Batch Metadata_Status".split()
    if not meta or list(next(iter(meta.values()))) != fields:
        raise ValueError("样本表字段与 02B 接口不符")
    rows = [row for row in meta.values() if row["VCF_Order"]]
    ids = [sample_id(r["Sample_ID"]) for r in rows]
    if not ids or [r["VCF_Order"] for r in rows] != list(map(str, range(1, len(ids)+1))):
        raise ValueError("样本顺序错误或没有基因型材料")
    chroms = unique(records(expected["chromosomes"]), "VCF_Chrom")
    counts = unique(records(expected["calls"]), "VCF_Chrom")
    if not chroms or list(chroms) != list(counts):
        raise ValueError("03A 与 02B 序列名单或顺序不符")
    keys, active, skipped = set(), [], []
    rules = cfg["calls"]
    for name, row in counts.items():
        ref = chroms[name]
        if any(row[t] != ref[t] for t in ("Reference_Chrom","Chrom_ID","Records")):
            raise ValueError(f"03A 与 02B 序列或记录数不符 {name}")
        key = row["Chrom_ID"]
        if key:
            if not key.isdigit() or int(key) < 1 or str(int(key)) != key or key in keys:
                raise ValueError(f"染色体编号非法或重复 {name}")
            keys.add(key)
        if (int(row["Min_DP"]),int(row["Min_GQ"]),row["Accepted_FILTER"]) != (
                rules["min_dp"], rules["min_gq"], "PASS" if rules["filter_pass_only"] else "PASS,."):
            raise ValueError(f"{name} 03A 实际 DP/GQ/FILTER 为 {row['Min_DP']}/{row['Min_GQ']}/"
                             f"{row['Accepted_FILTER']}，与配置 calls 不符，请使用源批参数")
        c = {k:int(row[k]) for k in calls.COUNTERS}
        excluded = c["Non_SNP"] + c["Failed_FILTER"] + rules["filter_pass_only"]*c["Dot_FILTER"]
        if (min(c.values()) < 0 or sum(c[k] for k in calls.CATEGORIES) != c["SNPs"]*len(rows)
                or (key and c["Records"] != c["SNPs"]+excluded) or (not key and c["SNPs"])):
            raise ValueError(f"03A 记录或分型计数不守恒 {name}")
        state = ("NON_TARGET" if not key else "NO_RECORDS" if not c["Records"]
                 else "NO_ELIGIBLE_SNP" if not c["SNPs"] else "PASS")
        if state != row["Status"] or (state != "PASS" and row["File"]):
            raise ValueError(f"03A 序列状态异常 {name}")
        if state != "PASS":
            skipped.append((name,state))
            continue
        bcf = required_file(a, row["File"])
        if bcf.parent != a/"calls" or bcf.suffix != ".bcf":
            raise ValueError(f"03A 分型文件位置错误 {name}")
        expected["bcf_"+key] = bcf
        expected["csi_"+key] = Path(str(bcf)+".csi")
        active.append((bcf,name,int(ref["Length"]),c))
    if not active or set(reg) != set(expected):
        raise ValueError("03A 无可用染色体或交接项目不完整")
    initial = calls.source_identity([table,*expected.values()])
    if receive(root, a, panel_id) != expected:
        raise ValueError("03A 登记文件与实际引用的文件不一致")
    distinct_files(expected)
    sources = {k:v for k,v in expected.items() if not k.startswith(("bcf_","csi_"))}
    sources["calls_table"] = table
    return rows, active, skipped, initial, sources


def groups_of(rows, minimum):
    grouped = {}
    for j,r in enumerate(rows):
        if r["Subspecies"]:
            grouped.setdefault(r["Subspecies"], []).append(j)
    return {k:idx for k,idx in grouped.items() if len(idx) >= minimum}


def site_sets(gt, groups, cfg):
    """一行一个 SNP，一列一个样本。只统计完整 GT，缺失不计作参考纯合。"""
    c, p = cfg["core"], cfg["identity"]
    n = gt.shape[1]
    missing = (gt == -1).sum(axis=1)
    called = n - missing
    alt = gt.sum(axis=1) + missing
    minor = np.minimum(alt, 2*called-alt)
    het = (gt == 1).sum(axis=1)
    core = ((called > 0) & ~above(missing,n,c["max_missing"])
            & at_least(minor,2*called,c["min_maf"]))
    low = core & ~above(het,called,c["low_background_max_het"])
    shared = core.copy() if groups else np.zeros_like(core)
    # 缺少合格分组时只能按全体建立身份标记，报告中明确降级。
    identity = core & (het < called)
    for members in (groups.values() if groups else [slice(None)]):
        subset = gt[:,members]
        size = subset.shape[1]
        miss = (subset == -1).sum(axis=1)
        valid = size - miss
        shared &= (valid > 0) & ~above(miss,size,c["max_group_missing"])
        identity &= ((valid > 0) & ~above(miss,size,p["max_group_missing"])
                     & ~above((subset == 1).sum(axis=1),valid,p["max_group_het"]))
    return core, shared, low, identity


def genotypes(record):
    for cell in record.samples.values():
        dose = GT.get(cell["GT"])
        dp, gq = cell["DP"], cell["GQ"]
        if (dose is None or (dp is not None and dp < 0) or (gq is not None and gq < 0)
                or (dose >= 0 and (dp is None or gq is None))):
            raise ValueError(f"GT、DP 或 GQ 不符合 03A 定义 {record.contig}:{record.pos}")
        yield dose, -1 if dp is None else dp, -1 if gq is None else gq


def blocks(bcf, chrom, length, ids, counts, rules):
    """按块读取 03A。独立核对索引定位、样本顺序、分型规则和完整计数。"""
    stats = subprocess.check_output([calls.BCFTOOLS,"index","-s",bcf],text=True)
    if stats.rstrip("\n").split("\t") != [chrom,str(length),str(counts["SNPs"])]:
        raise ValueError(f"CSI 计数、序列或长度不符 {chrom}")
    seen = first = middle = last = 0
    n = len(ids)
    size = min(4096,max(1,1_000_000//n))
    buf = np.empty((size,n,3), dtype=np.int32)
    with pysam.VariantFile(str(bcf), index_filename=str(bcf)+".csi") as data:
        calls.check_header(data.header,ids,[{"VCF_Chrom":chrom}])
        if data.header.contigs[chrom].length != length:
            raise ValueError(f"BCF 长度不符 {chrom}")
        for pos in {counts[k] for k in ("First","Middle","Last")} - {0}:
            found = list(data.fetch(chrom,pos-1,pos))
            if len(found) != 1 or found[0].pos != pos:
                raise ValueError(f"CSI 回读不符 {chrom}:{pos}")
        tags = []
        for rec in data.fetch(chrom):
            if (not last < rec.pos <= length or rec.contig != chrom or len(rec.alleles) != 2
                    or any(len(a) != 1 or a.upper() not in "ACGT" for a in rec.alleles)
                    or rec.ref.upper() == rec.alts[0].upper() or list(rec.format) != ["GT","DP","GQ"]
                    or (list(rec.filter) != ["PASS"] and (rules["filter_pass_only"] or list(rec.filter)))):
                raise ValueError(f"03A 顺序、SNP、FILTER 或 FORMAT 异常 {chrom}:{rec.pos}")
            last = rec.pos
            if not first:
                first = last
            if not middle and 2*last >= length:
                middle = last
            buf[len(tags)] = np.fromiter(genotypes(rec),dtype=(np.int32,3),count=n)
            tags.append((last,rec.ref,rec.alts[0]))
            seen += 1
            if len(tags) == size:
                yield tags, buf
                tags = []
        if tags:
            yield tags, buf[:len(tags)]
    if (seen,first,middle,last) != tuple(counts[k] for k in ("SNPs","First","Middle","Last")):
        raise ValueError(f"BCF 记录与 03A 统计不符 {chrom}")


def collect(totals, sample, buf, groups, cfg):
    gt, dp, gq = buf[:,:,0], buf[:,:,1], buf[:,:,2]
    has, het = gt >= 0, gt == 1
    if np.any(has & ((dp < cfg["calls"]["min_dp"]) | (gq < cfg["calls"]["min_gq"]))):
        raise ValueError("03A 存在未达标的有效分型")
    core, shared, low, identity = site_sets(gt,groups,cfg)
    totals["Empty"] += int((~has.any(axis=1)).sum())
    totals["Identity"] += int(identity.sum())
    for name, flag in (("All",slice(None)),("Core",core),("Shared",shared),("Low",low)):
        totals[name] += len(gt) if name == "All" else int(flag.sum())
        sample[name+"_Called"] += has[flag].sum(axis=0)
        sample[name+"_Het_N"] += het[flag].sum(axis=0)
    for label, scores in (("DP",dp),("GQ",gq)):
        for prefix, valid in (("",has),("Missing_",~has & (scores >= 0))):
            sample[prefix+label+"_N"] += valid.sum(axis=0)
            sample[prefix+label+"_Sum"] += scores.sum(axis=0,where=valid)
    # 高质量子集只作敏感性检查，不恢复任何已屏蔽分型。
    s = cfg["samples"]
    strong = has & (dp >= s["diagnostic_dp"]) & (gq >= s["diagnostic_gq"])
    for label, mask in (("High_Quality",core),("High_Quality_Low",low)):
        sample[label+"_Called"] += strong[mask].sum(axis=0)
        sample[label+"_Het_N"] += (strong & het)[mask].sum(axis=0)
    return gt[core].astype(np.int8), core, shared[core], identity[core]


def bed_bytes(gt):
    """PLINK SNP-major。每样本两位，A1 为 ALT，A2 为 REF，缺失编码 01。"""
    code = np.array([3,2,0,1],dtype=np.uint8)[gt]  # -1 索引最后一项
    packed = np.zeros((len(gt),(gt.shape[1]+3)//4),dtype=np.uint8)
    for j in range(4):
        part = code[:,j::4]
        packed[:,:part.shape[1]] |= part << (2*j)
    return packed.tobytes()


def prune(work, markers, width, n, missing, settings):
    """每次向 PLINK 交一条染色体。内部连续编号避免拆分 ID 或混淆重复的位点名。"""
    keep = np.zeros(width,dtype=bool)
    if not len(markers):
        return keep
    if len(markers) == 1:
        keep[markers] = True
        return keep
    with (work/"geno.fam").open("x") as fam:
        for i in range(n):
            print(i+1,i+1,0,0,0,-9,file=fam)
    cmd = [PLINK,"--bfile","geno","--allow-no-sex","--threads","1","--memory","256",
           "--missing","--indep-pairwise",str(settings["ld_window"]),str(settings["ld_step"]),
           str(settings["ld_r2"]),"--out","check"]
    result = subprocess.run(cmd,cwd=work,capture_output=True,text=True)
    if result.returncode:
        raise ValueError(f"PLINK 退出码 {result.returncode} {result.stderr or result.stdout[-800:]}")
    # 同一批身份标记经 BED 交给 PLINK 后，逐份复核总数及缺失数。
    with (work/"check.imiss").open() as f:
        if next(f,"").split()[:5] != ["FID","IID","MISS_PHENO","N_MISS","N_GENO"]:
            raise ValueError("PLINK imiss 表头错误")
        for i, line in zip(range(n),f,strict=True):
            fields = line.split()
            if (fields[:2] != [str(i+1)]*2 or list(map(int,fields[3:5])) != [missing[i],len(markers)]):
                raise ValueError(f"PLINK 样本顺序、总数或缺失数不一致，行 {i+1}")
    included, excluded = [np.fromiter((int(s)-1 for s in (work/("check.prune."+suffix)).read_text().split()),
                                      dtype=np.int64) for suffix in ("in","out")]
    if not len(included) or not np.array_equal(np.sort(np.concatenate([included,excluded])),markers):
        raise ValueError("LD 剪枝位点丢失、重复或清单为空")
    keep[included] = True
    return keep


def bits(mask):
    return int.from_bytes(np.packbits(mask,bitorder="little").tobytes(),"little")


def pair_counts(profiles, ld, shared):
    """每个样本由三个位向量表示。只比较共同有效位点，忽略两条等位的排列顺序。"""
    for (v1,h1,a1),(v2,h2,a2) in combinations(profiles,2):
        common = v1 & v2
        diff = common & ((h1 ^ h2) | (a1 ^ a2))
        yield ((common & ld).bit_count(),(diff & ld).bit_count(),
               common.bit_count(),diff.bit_count(),
               (common & shared).bit_count(),(diff & shared).bit_count())


def chromosome(task):
    item, ids, groups, cfg, scratch = task
    bcf, name, length, expected = item
    n = len(ids)
    totals = Counter()
    labels = [k+s for k in ("All","Core","Low","Shared","High_Quality","High_Quality_Low")
              for s in ("_Called","_Het_N")]
    labels += [k+s for k in ("DP","GQ","Missing_DP","Missing_GQ") for s in ("_N","_Sum")]
    sample = {k:np.zeros(n,dtype=np.int64) for k in labels}
    packed, shared, markers = [], [], []
    width = 0
    missing = np.zeros(n,dtype=np.int64)
    with TemporaryDirectory(dir=scratch) as tmp:
        work = Path(tmp)
        with (work/"geno.bed").open("xb") as bed, (work/"geno.bim").open("x") as bim:
            bed.write(b"\x6c\x1b\x01")
            for tags, buf in blocks(bcf,name,length,ids,expected,cfg["calls"]):
                gt, core, common, eligible = collect(totals,sample,buf,groups,cfg)
                if not len(gt):
                    continue
                # 每块在字节边界补 0。缺失和填充位都不会进入共同有效分母。
                mask = np.packbits([gt.T>=0,gt.T==1,gt.T==2],axis=2,bitorder="little")
                packed.append(mask)
                shared.append(np.packbits(common,bitorder="little"))
                take = np.flatnonzero(eligible)
                markers.append(width+take)
                bed.write(bed_bytes(gt[take]))
                missing += (gt[take] < 0).sum(axis=0)
                for i, site in zip(take,np.flatnonzero(core)[take],strict=True):
                    pos, ref, alt = tags[site]
                    print(1,width+i+1,0,pos,alt,ref,file=bim)
                width += 8*mask.shape[2]
        if (totals["All"],totals["Empty"],sample["All_Called"].sum()) != (
                expected["SNPs"],expected["All_Missing_SNPs"],expected["Called"]):
            raise ValueError(f"03A 与 03B 分型统计不符 {name}")
        if not packed:
            return name, totals, sample, None
        ld = prune(work,np.concatenate(markers),width,n,missing,cfg["identity"])
    totals["LD"] = int(ld.sum())
    mask = np.concatenate(packed,axis=2)
    profiles = [tuple(int.from_bytes(v.tobytes(),"little") for v in row) for row in mask.transpose(1,0,2)]
    common = int.from_bytes(np.concatenate(shared).tobytes(),"little")
    if common.bit_count() != totals["Shared"] or sum(v.bit_count() for v,_,_ in profiles) != sample["Core_Called"].sum():
        raise ValueError(f"{name} 位点掩码计数不符")
    pairs = np.fromiter(pair_counts(profiles,bits(ld),common),dtype=(np.int64,6))
    if len(pairs) != n*(n-1)//2:
        raise ValueError(f"配对总数异常 {name}")
    print(f"{name} 完成。核心 {totals['Core']:,}，身份标记 {totals['Identity']:,}，剪枝后 {totals['LD']:,}",flush=True)
    return name, totals, sample, pairs.reshape(-1,3,2)


def aggregate(active, ids, groups, cfg, out, jobs):
    tasks = [(item,ids,groups,cfg,out) for item in active]
    totals, sample, chroms, coverage = Counter(), Counter(), {}, Counter()
    n = len(ids)
    pairs = np.zeros((n*(n-1)//2,len(SCOPES),3),dtype=np.int64)
    # 按登记顺序汇总，结果不依赖进程完成顺序。每个进程的 PLINK 固定用一个线程。
    with ProcessPoolExecutor(max_workers=min(jobs,len(tasks))) as pool:
        for name, count, stats, local in pool.map(chromosome,tasks):
            totals.update(count)
            sample.update(stats)
            chroms[name] = count, stats
            if local is not None:
                pairs[:,:,:2] += local
                pairs[:,:,2] += local[:,:,0] > 0
                for scope in SCOPES:
                    coverage[scope] += int(count[scope] > 0)
    if not totals["Core"]:
        raise ValueError("核心位点为零，无法评价。请核对输入及频率、缺失率阈值")
    for label in ("All","Core","Shared","Low"):
        if (np.any(sample[label+"_Called"] > totals[label]) or
                np.any(sample[label+"_Het_N"] > sample[label+"_Called"])):
            raise ValueError(f"{label} 有效或杂合计数异常")
    return totals, sample, chroms, pairs, coverage


def evidence(both, different, covered, sites, required_chrom, policy):
    if not 0 <= different <= both <= sites or not 0 <= covered <= required_chrom:
        raise ValueError("配对差异、共同分型数或染色体覆盖异常")
    if (both < policy["min_shared_snps"] or covered != required_chrom or
            not at_least(both,sites,policy["min_shared_fraction"])):
        return "INSUFFICIENT"
    if at_least(both-different,both,policy["priority_concordance"]):
        return "PRIORITY"
    if at_least(both-different,both,policy["review_concordance"]):
        return "REVIEW"
    return "OK"


def write_pairs(out, ids, totals, pairs, coverage, policy):
    n = len(ids)
    nearest = [None]*n
    comparable = np.zeros((n,len(SCOPES)+1),dtype=int)
    flags, counts = [[] for _ in ids], Counter()
    pair_reviews = []
    columns = ["Sample_A","Sample_B"]
    for name in SCOPES:
        columns.extend(name+"_"+s for s in ("Sites","Both","Different","Chrom","Concordance","Evidence"))
    with gzip.open(out/"pairs.tsv.gz","xt",encoding="utf8",newline="",compresslevel=4) as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow([*columns,"Status"])
        for (i,j), row in zip(combinations(range(n),2),pairs,strict=True):
            fields = [ids[i],ids[j]]
            codes = []
            for k,scope in enumerate(SCOPES):
                both,diff,covered = map(int,row[k])
                code = evidence(both,diff,covered,totals[scope],coverage[scope],policy)
                codes.append(code)
                agreement = "NA" if code == "INSUFFICIENT" else ratio(both-diff,both)
                fields.extend([totals[scope],both,diff,covered,agreement,code])
                if code == "INSUFFICIENT":
                    continue
                # 优先在同一评价范围择近邻。平局按共同数，再按原始 ID 稳定排序。
                for a,b in ((i,j),(j,i)):
                    comparable[a,k] += 1
                    old = nearest[a]
                    if (not old or k < old[0] or (k == old[0] and
                        (diff*old[2],-both,ids[b]) < (old[3]*both,-old[2],ids[old[1]]))):
                        nearest[a] = (k,b,both,diff)
            status = next(t for t in ("PRIORITY","REVIEW","OK","INSUFFICIENT") if t in codes)
            if status != "INSUFFICIENT":
                comparable[i,-1] += 1
                comparable[j,-1] += 1
            counts[status] += 1
            writer.writerow([*fields,status])
            if status in ("REVIEW","PRIORITY"):
                measures = []
                for scope,code,(both,diff,_) in zip(SCOPES,codes,row,strict=True):
                    value = ratio(both-diff,both) if code != "INSUFFICIENT" else "NA"
                    measures.append(f"{scope}={code}({value},n={both})")
                detail = " ".join(measures)
                pair_reviews.append(["PAIR",ids[i],ids[j],"",status,"SIMILAR",detail])
                for a,b in ((i,j),(j,i)):
                    flags[a].append((status,ids[b]))
    if sum(counts.values()) != n*(n-1)//2:
        raise ValueError("无序配对数量不符")
    return nearest, comparable, flags, counts, pair_reviews


def group_limits(groups, sample, policy):
    """按可计算的组内观察杂合率估计稳健提示线。离散度为零时不判异常。"""
    limits = {group:("FEW_CALLS",None) for group in groups}
    for name,members in groups.items():
        observed = [sample["Core_Het_N"][j]/sample["Core_Called"][j]
                    for j in members if sample["Core_Called"][j]]
        if len(observed) >= policy["min_group_samples"]:
            center = median(observed)
            mad = median(abs(v-center) for v in observed)
            limits[name] = ("OK",center + policy["group_mad_multiplier"]*1.4826*mad) if mad else ("MAD_ZERO",None)
    return limits


def evaluate(j, meta, sample, totals, chroms, group, nearest, comparable, hits, cfg):
    """给一份材料列出全部原因。先按每项的整数计数判断，最后取最严重的建议。"""
    s = cfg["samples"]
    result = dict(meta)
    group_status, limit = group
    result["Group_Status"] = group_status
    issues = []

    def flag(level,code,detail,chrom=""):
        issues.append(["SAMPLE",meta["Sample_ID"],"",chrom,level,code,detail])

    for name in ("All","Core","Shared","Low","High_Quality","High_Quality_Low"):
        good, h = int(sample[name+"_Called"][j]), int(sample[name+"_Het_N"][j])
        result[name+"_Called"] = good
        result[name+"_Het_N"] = h
        result[name+"_Het"] = ratio(h,good)
        if name in ("All","Core","Shared","Low"):
            result[name+"_Sites"] = totals[name]
            result[name+"_Missing_N"] = totals[name]-good
            result[name+"_Missing"] = ratio(totals[name]-good,totals[name])
    result["Low_Background_Het"] = result.pop("Low_Het")
    for name in ("DP","GQ","Missing_DP","Missing_GQ"):
        total, count = int(sample[name+"_Sum"][j]), int(sample[name+"_N"][j])
        result[name+"_N"] = count
        result[name+"_Sum"] = total
        result["Mean_"+name] = ratio(total,count)
    for name in ("All","Core","Shared"):
        total, miss = totals[name],result[name+"_Missing_N"]
        if total and above(miss,total,s["hold_missing"]):
            level = {"All":"WARN","Core":"HOLD","Shared":"REVIEW"}[name]
            flag(level,name.upper()+"_MISSING",f"{miss}/{total}")
        elif name=="Core" and above(miss,total,s["warning_missing"]):
            flag("WARN","CORE_WARNING",f"{miss}/{total}")

    rates = {}
    for chrom,(ct,sc) in chroms.items():
        sites = ct["Core"]
        if not sites:
            continue
        miss = sites-int(sc["Core_Called"][j])
        rates[chrom] = miss/sites
        if miss == sites:
            severity = "HOLD" if sites >= s["min_chr_sites"] else "REVIEW"
            flag(severity,"CHR_NO_CALLS",f"{miss}/{sites}",chrom)
        elif above(miss,sites,s["review_chr_missing"]):
            flag("REVIEW","CHR_MISSING",f"{miss}/{sites}",chrom)
    worst = max(rates,key=rates.get)
    result.update(Max_Chr=worst, Max_Chr_Missing=f"{rates[worst]:.10g}",
                  Missing_Chr_Count=sum(bool(r[3]) for r in issues))
    called, het = result["Core_Called"],result["Core_Het_N"]
    result["Group_Het_Limit"] = "NA" if limit is None else f"{limit:.10g}"
    if not called:
        flag("HOLD","NO_CORE_CALLS","核心无有效分型")
    else:
        if above(het,called,s["hold_heterozygosity"]):
            flag("HOLD","CORE_HET",f"{het}/{called}")
        if limit is not None and het/called > limit:
            flag("REVIEW","GROUP_HET",f"{het}/{called} > {limit:.10g}")
    low, low_het = result["Low_Called"],result["Low_Het_N"]
    if low and above(low_het,low,s["review_background_het"]):
        flag("REVIEW","LOW_BACKGROUND_HET",f"{low_het}/{low}")
    if not low:
        flag("WARN","NO_LOW_CALLS","低杂合背景无可用分型")
    if not result["High_Quality_Called"]:
        flag("WARN","NO_DIAGNOSTIC_CALLS","高质量子集无可用分型")
    if group_status in ("NO_GROUP","SMALL_GROUP","FEW_CALLS"):
        flag("WARN",group_status,"无可评估分组或有效组员不足")

    for k,scope in enumerate(SCOPES):
        result[scope+"_Comparable"] = int(comparable[k])
    result.update(Nearest_ID="",Nearest_Scope="NA",Nearest_Both=0,Concordance="NA",Comparable_N=0)
    if nearest is None:
        flag("HOLD","NO_COMPARABLE","各评价范围均无达到覆盖要求的配对")
    else:
        k, other, both, different = nearest
        result.update(Nearest_ID=other,Nearest_Scope=SCOPES[k],Nearest_Both=both,
                      Concordance=ratio(both-different,both),Comparable_N=int(comparable[-1]))
        if k:
            flag("REVIEW","LIMITED_IDENTITY","仅非剪枝范围有可比对象")
    result["Similar_N"] = len(hits)
    for kind in ("PRIORITY","REVIEW"):
        match = [x[1] for x in hits if x[0]==kind]
        if match:
            flag("REVIEW","SIMILAR_"+kind,f"{len(match)} 对，见 PAIR 记录")
    result["Recommendation"] = max((r[4] for r in issues),key=LEVELS.index,default="PASS")
    result["Reason"] = ",".join(dict.fromkeys(r[5] for r in issues))
    return result,issues


def priority_groups(rows, hits):
    """优先复核的连通分组仅方便查找。A 和 B、B 和 C 相似不代表 A 和 C 相似。"""
    graph = {r["Sample_ID"]:{b for label,b in edges if label=="PRIORITY"}
             for r,edges in zip(rows,hits,strict=True)}
    names = {}
    group = 0
    for start in sorted(graph):
        if not graph[start] or start in names:
            continue
        group += 1
        todo = {start}
        while todo:
            member = todo.pop()
            if member not in names:
                names[member] = f"G{group:03d}"
                todo.update(graph[member])
    for row in rows:
        row["Priority_Group"] = names.get(row["Sample_ID"],"")


def report(owner, source, rows, totals, chroms, skipped, coverage, counts, groups, limits, cfg):
    n = len(rows)
    states = Counter(r["Recommendation"] for r in rows)
    lines = [
        f"来源为 {owner}/03A_{source}。保留全部 {n:,} 份材料，顺序与源面板一致。这里只提供建议，未确定去留。",
        f"\nPASS {states['PASS']:,}，WARN {states['WARN']:,}，REVIEW {states['REVIEW']:,}，"
        f"HOLD {states['HOLD']:,}。先查看 review.tsv，完整分母见 samples.tsv。",
        "\n## 分型覆盖与杂合",
        "\n| 范围 | SNP | 有效分型 | 缺失分型 | 缺失率 | 观察杂合率 |",
        "|---|---:|---:|---:|---:|---:|"]
    for name in ("All","Core","Shared","Low"):
        size = totals[name]
        good = sum(r[name+"_Called"] for r in rows)
        h = sum(r[name+"_Het_N"] for r in rows)
        rate = f"{1-good/(n*size):.4%}" if size else "NA"
        het = f"{h/good:.4%}" if good else "NA"
        lines.append(f"| {name} | {size:,} | {good:,} | {n*size-good:,} | {rate} | {het} |")
    lines.extend(["\n| 序列 | 全量 | 核心 | 共同核心 | 低背景 | 身份候选 | LD 剪枝后 |",
                  "|---|---:|---:|---:|---:|---:|---:|"])
    for name,(c,_) in chroms.items():
        lines.append(f"| {name} | {c['All']:,} | {c['Core']:,} | {c['Shared']:,} | {c['Low']:,} | {c['Identity']:,} | {c['LD']:,} |")
        if not c["Core"]:
            lines[-1] = lines[-1].replace(f"| {name} |",f"| {name}（无核心位点） |")
    if skipped:
        lines.append("\n未参与的序列　"+"，".join(f"{name} ({state})" for name,state in skipped))
    s = cfg["samples"]
    lines += ["\n## 亚群与阈值影响",
              "\n下表各异常列独立计数，允许重叠。组内杂合提示线只作复核。",
              f"\n| 亚群 | 材料 | 全量缺失>{s['hold_missing']:.2%} | 核心缺失>{s['warning_missing']:.2%} | 核心缺失>{s['hold_missing']:.2%} | 核心杂合>{s['hold_heterozygosity']:.2%} | 提示线 | PASS | WARN | REVIEW | HOLD |",
              "|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|"]
    by_group = {}
    for r in rows:
        by_group.setdefault(r["Subspecies"],[]).append(r)
    for group,subset in [*by_group.items(),(None,rows)]:
        label = "合计" if group is None else group or "未登记"
        limit = f"{limits[group][1]:.4%}" if group in limits and limits[group][1] is not None else "NA"
        hist = Counter(r["Recommendation"] for r in subset)
        high = [sum(above(r[name+"_Missing_N"],totals[name],limit) for r in subset)
                for name,limit in [("All",s["hold_missing"]),("Core",s["warning_missing"]),("Core",s["hold_missing"])]]
        high.append(sum(above(r["Core_Het_N"],r["Core_Called"],s["hold_heterozygosity"]) for r in subset))
        lines.append("| "+" | ".join(map(str,[label,len(subset),*high,limit,*(hist[k] for k in LEVELS)]))+" |")
    lines.append(f"\n参与位点分组检查的亚群（至少 {s['min_group_samples']} 份）　"+("、".join(groups) or "无"))
    if not groups:
        lines.append("未做亚群共同核心检查。身份位点按全体评估，Shared 不可用。")
    lines += ["未登记或人数不足的组仍参与全体计算。人数不足或 MAD 为零时不设组内提示线。NA 表示无分母或无法评价。",
              "\n## 身份比较",
              f"\n共 {sum(counts.values()):,} 对。优先复核 {counts['PRIORITY']:,}，复核 {counts['REVIEW']:,}，"
              f"未触发 {counts['OK']:,}，所有范围证据不足 {counts['INSUFFICIENT']:,}。",
              "有标记的染色体数　"+"，".join(f"{k} {coverage[k]}" for k in SCOPES)+"。",
              "每个范围只比较共同有效分型，另核对共同覆盖、染色体与位点数。任一可靠范围达到复核线就保留证据。"
              "配对线索不能直接证明技术重复。无可靠配对的材料不会自动判为正常。"]
    reasons = Counter(code for r in rows for code in r["Reason"].split(",") if code)
    lines.append("\n异常原因（按材料去重）　"+("，".join(f"{k} {v}" for k,v in sorted(reasons.items())) or "无"))
    lines.append("\n## 重点复核")
    for code,title in [("CORE_MISSING","核心高缺失"),("CORE_HET","核心高杂合"),
                       ("LOW_BACKGROUND_HET","低背景高杂合"),("NO_COMPARABLE","无可靠可比对象")]:
        names = [r["Sample_ID"] for r in rows if code in r["Reason"].split(",")]
        head = "、".join(names[:30]) or "无"
        lines.append(f"\n{title} {len(names)} 份　{head}"+("（前 30 份，详见 review.tsv）" if len(names)>30 else ""))
    clusters = {}
    for r in rows:
        if r["Priority_Group"]:
            clusters.setdefault(r["Priority_Group"],[]).append(r["Sample_ID"])
    if clusters:
        lines.append("\n优先复核的连通分组。组内并非每对都达到阈值，请查 PAIR 记录。\n")
        for key in sorted(clusters):
            lines.append(f"- {key}　"+"、".join(clusters[key]))
    lines += ["\n## 实际配置","\n~~~yaml",yaml.safe_dump(cfg,sort_keys=False).rstrip(),"~~~"]
    return "\n".join(lines)


def run(root, panel_id, run, source, config=policy.DEFAULT, jobs=1, reserved=None):
    if jobs < 1:
        raise ValueError("--jobs 至少为 1")
    cfg = parameters(config)
    target = location(root,"panels",panel_id,"03B",run)
    if reserved is None and target.exists():
        raise FileExistsError(f"输出已经存在，已停止。请使用新编号 {target}")
    print(f"核对 {panel_id}/03A_{source} 的交接和样本顺序",flush=True)
    meta, active, skipped, initial, products = inputs(root,panel_id,source,cfg)
    out = fresh(target, reserved)
    ids = [r["Sample_ID"] for r in meta]
    groups = groups_of(meta,cfg["samples"]["min_group_samples"])
    print(f"03B 并行上限 {jobs}，可并行染色体 {min(jobs, len(active))}", flush=True)
    totals, sample, chroms, pairs, coverage = aggregate(active,ids,groups,cfg,out,jobs)
    nearest, comp, hits, counts, details = write_pairs(out,ids,totals,pairs,coverage,cfg["identity"])
    limits = group_limits(groups,sample,cfg["samples"])
    rows = []
    for j, m in enumerate(meta):
        near = nearest[j]
        if near is not None:
            near = near[0],ids[near[1]],near[2],near[3]
        group = limits.get(m["Subspecies"],("SMALL_GROUP" if m["Subspecies"] else "NO_GROUP",None))
        row, issues = evaluate(j,m,sample,totals,chroms,group,near,comp[j],hits[j],cfg)
        rows.append(row)
        details.extend(issues)
    if [r["Sample_ID"] for r in rows] != ids or sum(r["All_Called"] for r in rows) != sum(t[3]["Called"] for t in active):
        raise ValueError("样本 ID 或有效分型总数与 03A 不一致")
    priority_groups(rows,hits)
    save(out/"samples.tsv",list(rows[0]),(list(row.values()) for row in rows))
    save(out/"review.tsv","Type Sample_ID Partner_ID Chrom Level Reason Detail",details)
    notes = report(panel_id,source,rows,totals,chroms,skipped,coverage,counts,groups,limits,cfg)
    if calls.source_identity(initial) != initial:
        raise ValueError("运行过程中 03A 或其输入发生变化，停止交接")
    products.update(sample_qc=out/"samples.tsv",pairs=out/"pairs.tsv.gz",
                    review=out/"review.tsv",report=out/"report.md")
    finish(root,out,panel_id,notes,products)


if __name__ == "__main__":
    parser = arguments(__doc__,"panel_id")
    parser.add_argument("--from",dest="source",type=valid,required=True,help="已完成的 03A 结果编号")
    parser.add_argument("--jobs",type=int,default=1,help="最多并行处理的染色体数")
    parser.add_argument("--settings", dest="config", type=json.loads, default=policy.DEFAULT, help="Snakemake 传入本步参数")
    try:
        run(**vars(parser.parse_args()))
    except (OSError,KeyError,ValueError,subprocess.CalledProcessError) as exc:
        sys.exit(f"03B 停止，{exc}")

