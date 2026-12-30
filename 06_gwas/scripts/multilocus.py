"""06H/I。dense 查验 05F，full 读完整 03E。按性状剔除不可用标记后再按列均值填补。"""
from collections import Counter
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import math

import numpy as np

from common.association import MODEL_CPU
from common.files import records, save
from common.population import fam_ids, run_tool
from mixed_model import batches, collinear
from study_data import Design, bed_matrix, decode, check_response, marker_rows, threshold

COLUMNS = ("Trait_ID Model Variant_ID CHR POS REF ALT N Beta SE P Status Scope N_Missing ALT_Freq "
           "Engine_Beta Raw_P Engine_P Log10_P Precision Selected Pass_P_HD Pass_P_Full Selected_and_Pass_P Pass_Legacy").split()
SUMMARY = ("Trait_ID Model N PCs Status Full_SNPs Panel_SNPs H Threshold_HD Threshold_Full "
           "Not_In_Model_Panel Filtered_In_Trait Tested Valid Invalid Pass_P_HD Pass_P_Full "
           "Selected Selected_and_Pass_P Hits Max_Forward Reached_Limit").split()
MARKERS = ("Trait_ID Full_SNPs Panel_SNPs LD_Excluded Missing MAF Monomorphic Collinear "
           "Usable Tested Invalid Model_Collinear Internal_Floor Log_T Selected Status").split()


def panel(task,d):
    if task.cfg["markers"]=="full":
        return np.ones(d.m,dtype=bool)
    if task.read("05F","export_table") != task.read("06A","export_table"):
        raise ValueError("05F 和 06A 必须使用相同的 03E")
    if fam_ids(task.read("05F","fam","hd.fam"))!=d.ids:
        raise ValueError("05F 样本或顺序与 06A 不一致")
    # 按 03E 的变异键核对 05F 的全部位点，不在 06 重做剪枝。
    dense = marker_rows(task.read("05F","bim","hd.bim"))
    first = next(dense,None)
    mask = np.zeros(d.m,dtype=bool)
    for i,mark in enumerate(marker_rows(d.bim)):
        if mark==first:
            mask[i] = True
            first = next(dense,None)
    if first is not None or not mask.any():
        raise ValueError("05F 标记缺失、错序或等位基因不符")
    packed = bed_matrix(task.read("05F","bed","hd.bed"),d.n,int(mask.sum()))
    base = d.packed()
    indices = np.flatnonzero(mask)
    for start in range(0,len(indices),2048):
        if not np.array_equal(decode(packed[start:start+2048],d.n),
                              decode(base[indices[start:start+2048]],d.n)):
            raise ValueError("05F 与 03E 的同一标记分型不一致")
    return mask


def prepare(d,t,mask,tmp,model):
    obs = np.isfinite(d.y[t])
    samples = np.flatnonzero(obs)
    save(tmp/"observed.tsv",["Sample_ID","Value",*(f"PC{i}" for i in range(1,d.cov.shape[1]))],
         ([d.ids[i],d.y[t][i],*d.cov[i,1:]] for i in samples))
    if model=="MLMM":
        k = np.loadtxt(d.k,ndmin=2)
        np.savetxt(tmp/"kinship.tsv",k[np.ix_(obs,obs)],fmt="%.17g",delimiter="\t")
    q = np.linalg.qr(d.cov[obs])[0]
    reasons = Counter()
    offset = 0
    # 每格 1 字节。只导出有表型的材料，缺失仍为 -1，R 端复核计数后再填入组内均值。
    with (tmp/"dose.bin").open("xb") as raw,(tmp/"map.tsv").open("x") as tags,(tmp/"scope.tsv").open("x") as scope:
        print("Marker\tChrom_ID\tPosition\tMissing\tALT_Count",file=tags)
        print("Marker\tMissing\tALT_Freq\tFilter",file=scope)
        for rows,g,(miss,af,why) in batches(d,obs):
            selected = np.flatnonzero(mask[offset:offset+len(rows)])
            offset+=len(rows)
            use = []
            for i in selected:
                c,key,p,_,_ = rows[i]
                reason = why[i]
                if not reason and collinear(g[i],af[i],q):
                    reason = "Collinear"
                if not reason:
                    use.append(i)
                    print(key,c,p,miss[i],g[i].sum()+miss[i],sep="\t",file=tags)
                flag = reason.upper() if reason else "USE"
                reasons[flag]+=1
                freq = format(af[i],".12g") if miss[i]<len(samples) else "NA"
                print(key,miss[i],freq,flag,sep="\t",file=scope)
            if reasons["USE"]*len(samples)>=2**31:
                raise ValueError("本性状的 GAPIT 矩阵超出 R 短向量范围，请显式选择 dense 面板或调整剪枝参数")
            if use:
                g[use].astype(np.int8,copy=False).tofile(raw)
    if (offset!=d.m or sum(reasons.values())!=int(mask.sum())
            or (tmp/"dose.bin").stat().st_size!=len(samples)*reasons["USE"]):
        raise ValueError("多位点输入范围、样本数或剂量长度不符")
    return len(samples),reasons


def statistic(r):
    """原始下溢不按人为常数判显著。仅在 MLMM 系数表能核对时由 log10(P) 恢复。"""
    def number(x):
        return math.nan if x in ("NA","NaN") else float(x)
    raw,p,beta = (number(r[k]) for k in ("Raw_P","Engine_P","Beta"))
    if r["Precision"]=="MODEL_COLLINEAR":
        return "MODEL_COLLINEAR",None
    if not math.isfinite(beta) or not math.isfinite(raw) or not 0<=raw<=1:
        return "INVALID_STAT",None
    if raw==0:
        if r["Precision"]=="LOG_T":
            logp = float(r["Log10_P"])
            if not math.isfinite(logp) or logp>=math.log10(np.finfo(float).tiny):
                raise ValueError("MLMM 下溢标志与 log10(P) 不一致")
            exponent = math.floor(logp)
            return "OK",Decimal(f"{10**(logp-exponent):.14g}e{exponent}")
        return ("INTERNAL_FLOOR" if r["Precision"]=="INTERNAL_FLOOR" else "UNDERFLOW"),None
    if not 0<p<=1 or not math.isfinite(p):
        return "INVALID_STAT",None
    return "OK",p


def support(n,m,pc,model,maxsteps):
    if m<2:
        return "TOO_FEW_MARKERS"
    if model=="MLMM":
        # mlmm_cof 将未入模标记分两块，最末一步的第二块也要保留矩阵维度。
        if m-round(m/2)-(maxsteps-1)<2:
            return "TOO_FEW_MARKERS"
        if n<=pc+maxsteps+1:
            return "TOO_FEW_OBSERVATIONS"
    if n*m>=2**31:
        raise ValueError("本性状的 GAPIT 矩阵超出 R 短向量范围，请显式选择 dense 面板或调整剪枝参数")
    return "OK"


def merged(d,t,model,mask,tmp,out,counts,hd,full):
    """每行对应完整 03E 的一个 SNP。未进 05F 和性状内被过滤的标记分开报告。"""
    scope,fit = records(tmp/"scope.tsv"),records(tmp/"result.tsv")
    hits = []
    n = int(np.isfinite(d.y[t]).sum())
    with gzip.open(out/"statistics.tsv.gz","xt",compresslevel=4) as f:
        print(*COLUMNS,sep="\t",file=f)
        for i,(chrom,key,pos,ref,alt) in enumerate(marker_rows(d.bim)):
            start = [t,model,key,chrom,pos,ref,alt,n]
            if not mask[i]:
                print(*start,"NA","NA","NA","NOT_IN_PANEL","NONE",*(["NA"]*12),sep="\t",file=f)
                continue
            a = next(scope,None)
            if a is None or a["Marker"]!=key:
                raise ValueError("多位点设计标记缺行或错序 "+key)
            state = a["Filter"]
            beta,p,level = "NA","NA","NONE"
            pass_hd = pass_full = intersection = "NA"
            raw = ["NA"]*6
            if state=="USE":
                r = next(fit,None)
                if r is None or r["Marker"]!=key:
                    raise ValueError("GAPIT 输出标记缺行或错序 "+key)
                state,value = statistic(r)
                raw = [r[k] for k in ("Beta","Raw_P","Engine_P","Log10_P","Precision","Selected")]
                counts["TESTED"] += 1
                counts["SELECTED"] += r["Selected"]=="1"
                counts["SINGULAR"] += state=="MODEL_COLLINEAR"
                counts["FLOOR"] += state=="INTERNAL_FLOOR"
                counts["LOG"] += r["Precision"]=="LOG_T"
                if state=="OK":
                    beta,p,level = r["Beta"],str(value),threshold(d.plan[t],value)
                    pass_hd,pass_full = int(value<hd),int(value<full)
                    counts["HD"] += pass_hd
                    counts["FULL"] += pass_full
                    if model=="MLMM":
                        intersection = int(pass_hd and r["Selected"]=="1")
                        counts["INTERSECTION"] += intersection
                else:
                    counts["INVALID"] += 1
            legacy = intersection if model=="MLMM" else pass_hd
            row = [*start,beta,"NA",p,state,level,a["Missing"],a["ALT_Freq"],
                   *raw,pass_hd,pass_full,intersection,legacy]
            print(*row,sep="\t",file=f)
            if legacy==1:
                hits.append(row)
    if (next(scope,None) is not None or next(fit,None) is not None
            or counts["TESTED"]!=counts["USE"]):
        raise ValueError("GAPIT 标记总数与输入不一致")
    return hits


def run(task,model):
    d = Design(task)
    if model=="MLMM" and (task.read("05C","kinship","kinship.tsv")!=d.k
                          or task.read("05C","ids","kinship_ids.tsv")!=task.read("06A","kinship_ids")):
        raise ValueError("06I 的 05C 亲缘矩阵或行列顺序与 06A 不符")
    cfg = task.cfg
    mask = panel(task,d)
    tagged = int(mask.sum())
    H = tagged if cfg["markers"]=="dense" else "NA"
    hd,full = d.rules["alpha"]/tagged,d.rules["alpha"]/d.m
    pc,steps = d.rules["pcs"],cfg.get("max_steps",0)
    summary,markers,hits,files = [],[],[],{}
    (d.out/"traits").mkdir()
    # 一次只让一份建模矩阵驻留内存，避免按性状并行复制整面板。
    for t in d.traits:
        print(model,t,flush=True)
        n = int(np.isfinite(d.y[t]).sum())
        counts = Counter()
        status = check_response(d.y[t],d.cov,d.rules["min_observed"])
        result = ["NA"]*11
        with TemporaryDirectory(dir=d.out) as folder:
            tmp = Path(folder)
            if status=="OK":
                n,counts = prepare(d,t,mask,tmp,model)
                status = support(n,counts["USE"],pc,model,steps)
            if status=="OK":
                out = d.out/"traits"/t
                out.mkdir()
                script = Path(__file__).with_name("multilocus.R")
                run_tool("gapit",[*MODEL_CPU,"Rscript","--vanilla",script,model,out,cfg["seed"],steps],
                         tmp,out/"model.log")
                matched = merged(d,t,model,mask,tmp,out,counts,hd,full)
                hits.extend(matched)
                tested,invalid = counts["TESTED"],counts["INVALID"]
                filtered = sum(counts[k] for k in ("MISSING","MAF","MONOMORPHIC","COLLINEAR"))
                if tested+filtered!=tagged or not 0<=invalid<=tested:
                    raise ValueError("多位点汇总数量不一致 "+t)
                files.update({"stats_"+t:out/"statistics.tsv.gz","log_"+t:out/"model.log"})
                maximum = limit = selected = intersection = "NA"
                if model=="MLMM":
                    files.update({"steps_"+t:out/"steps.tsv","selected_"+t:out/"selected.tsv"})
                    selected,intersection = counts["SELECTED"],counts["INTERSECTION"]
                    if sum(1 for _ in records(out/"selected.tsv"))!=selected:
                        raise ValueError("MLMM 选中标记数量不一致")
                    maximum = max(int(row["ncof"]) for row in records(out/"steps.tsv"))
                    limit = int(maximum>=steps-1)
                else:
                    files["cofactors_"+t] = out/"cofactors.tsv"
                status = "OK" if tested>invalid else "NO_VALID_TEST"
                result = [filtered,tested,tested-invalid,invalid,counts["HD"],counts["FULL"],
                          selected,intersection,len(matched),maximum,limit]
            summary.append([t,model,n,pc,status,d.m,tagged,H,hd,full,d.m-tagged,*result])
            marks = [counts[k] for k in ("MISSING","MAF","MONOMORPHIC","COLLINEAR","USE")]
            if counts["TESTED"]==0:
                if not counts:
                    marks = ["NA"]*5
                marks += ["NA"]*6
            else:
                marks += [counts[k] for k in ("TESTED","INVALID","SINGULAR","FLOOR","LOG")]
                marks += [counts["SELECTED"] if model=="MLMM" else "NA"]
            markers.append([t,d.m,tagged,d.m-tagged,*marks,status])
    save(d.out/"markers.tsv",MARKERS,markers)
    save(d.out/"summary.tsv",SUMMARY,summary)
    save(d.out/"hits.tsv",COLUMNS,hits)
    note = ("BLINK 仅运行 Kansas 内核，无外部 K。内部零值记 INTERNAL_FLOOR，不计命中。"
            if model=="BLINK" else "MLMM 使用 05C sXX 的有效样本子矩阵，取首个最小 extBIC。"
            "仅对原系数表可核对的极小 P 以 LOG_T 复算。命中要求入选且通过面板 P 阈值。")
    task.save(f"GAPIT 4.1.0 {model}。完整面板 {d.m:,} 个 SNP，{cfg['markers']} 预选 {tagged:,} 个。"
              f"模型按有效材料筛选，缺失按有效材料均值填补。{len(d.traits)} 个性状共 {len(hits)} 个命中。"
              "Scope 对应 06A 性状和研究阈值（≤）。Pass_P_HD 和 Pass_P_Full 分别以面板和全量分母严格比较（<）。"
              "Pass_Legacy 在 BLINK 等同 Pass_P_HD，在 MLMM 等同 Selected_and_Pass_P。未测或无效位点 P 保留 NA，固定效应按 ALT 输出。"+note,
              summary=d.out/"summary.tsv",markers=d.out/"markers.tsv",hits=d.out/"hits.tsv",**files)
