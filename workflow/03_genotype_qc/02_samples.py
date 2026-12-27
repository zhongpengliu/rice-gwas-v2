"""03B 评估全部材料。全体核心位点用于质量，LD 剪枝后用共同非缺失位点评估相似性。"""
from collections import Counter
from math import ceil
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,unique,save,content
from common.genotype import evidence,parameters
from common.bed import encode,read,decode,markers
from common.tables import read_table,SAMPLES
from common.tools import plink


def core(folder,files,ids,cfg):
    n=len(ids)
    all_missing=np.zeros(n,dtype=np.int64)
    het=np.zeros_like(all_missing)
    missing=np.zeros_like(het)
    low_het=np.zeros_like(het)
    low_n=np.zeros_like(het)
    absent={s:[] for s in ids}
    current=None
    total=kept=0
    def record_absence(chrom):
        if size:
            for j in np.where(valid==0)[0]:
                absent[ids[j]].append(chrom)
    rules=cfg["core"]
    with (folder/"core.bed").open("xb") as bed,(folder/"core.bim").open("x") as bim:
        bed.write(b"\x6c\x1b\x01")
        for row,d in evidence(files,ids):
            if current!=row.contig:
                if current:
                    record_absence(current)
                current=row.contig
                size=0
                valid=np.zeros(n,dtype=np.int64)
            total+=1
            mis=d<0
            all_missing+=mis
            called=n-int(mis.sum())
            if not called or (n-called)/n>rules["max_missing"]:
                continue
            ac=int(d.sum())+n-called
            if min(ac,2*called-ac)/(2*called)<rules["min_maf"]:
                continue
            kept+=1
            size+=1
            valid+=~mis
            missing+=mis
            het+=d==1
            if int((d==1).sum())/called<=cfg["sites"]["max_het"]:
                low_het+=d==1
                low_n+=~mis
            bed.write(encode(d))
            print(row.contig,row.id,0,row.pos,row.alts[0],row.ref,file=bim,sep="\t")
    if not kept:
        raise ValueError("无核心位点，不能判断材料")
    record_absence(current)
    if int(all_missing.sum())!=total*n-sum(int(r["called"]) for r in records(files["calls"])):
        raise ValueError("逐材料与逐位点分型数不符")
    with (folder/"core.fam").open("x") as f:
        for name in ids:
            print(name,name,0,0,0,-9,file=f)
    return total,kept,all_missing,missing,het,low_het,low_n,absent


def fingerprint(folder,nchrom,params,cap):
    plink(folder/"core",nchrom,["--indep-pairwise",params["window"],params["step"],params["r2"]],folder/"fingerprint")
    chosen=set((folder/"fingerprint.prune.in").read_text().split())
    packed,n=read(folder/"core")
    indices=[i for i,(_,marker,*_) in enumerate(markers(folder/"core")) if marker in chosen]
    if len(indices)!=len(chosen) or not chosen:
        raise ValueError("LD 剪枝未得到匹配的指纹位点")
    if len(indices)>cap:
        indices=np.asarray(indices)[np.linspace(0,len(indices)-1,cap,dtype=int)]
    return decode(packed[indices],n).T


def pair_metrics(folder,ids,d,rules):
    # 逐块用整数可精确表示的点积统计。缺失/缺失不计入一致。
    n,k=d.shape
    overlap=np.zeros((n,n),dtype=np.int64)
    same=np.zeros_like(overlap)
    for start in range(0,k,2048):
        block=d[:,start:start+2048]
        covered=(block>=0).astype(np.float32)
        overlap+=(covered@covered.T).astype(np.int64)
        for g in (0,1,2):
            mask=(block==g).astype(np.float32)
            same+=(mask@mask.T).astype(np.int64)
    limit=max(rules["min_pair_calls"],ceil(k*rules["min_pair_fraction"]))
    hits={s:[] for s in ids}
    eligible=Counter()
    nearest={}
    pairs=[]
    for i,u in enumerate(ids):
        for j in range(i+1,n):
            v=ids[j]
            shared=int(overlap[i,j])
            if shared<limit:
                continue
            matches=int(same[i,j])
            score=matches/shared
            for a,b in ((u,v),(v,u)):
                eligible[a]+=1
                if a not in nearest or score>nearest[a][0]:
                    nearest[a]=(score,b)
            if score>=rules["pair_min_concordance"]:
                level="PRIORITY" if score>=rules["priority_min_concordance"] else "REVIEW"
                pairs.append([u,v,shared,matches,score,level])
                hits[u].append(v)
                hits[v].append(u)
    save(folder/"pairs.tsv","ID1 ID2 Shared Concordant Concordance Level",pairs)
    return hits,eligible,nearest,limit,len(pairs)


def run(root,panel_id,run,calls_run):
    out=fresh(location(root,"panels",panel_id,"03B",run))
    a=location(root,"panels",panel_id,"03A",calls_run)
    files=receive(root,a,panel_id)
    ids=[r["Sample_ID"] for r in records(files["ids"])]
    meta=unique(read_table(files["samples"],SAMPLES),"Sample_ID")
    cfg=parameters(files["config"])
    rules=cfg["sample_review"]
    total,k,raw,mis,het,low,den,absent=core(out,files,ids,cfg)
    nchrom=sum(bool(r["Chrom_ID"]) for r in records(files["chromosomes"]))
    d=fingerprint(out,nchrom,cfg["pruning"]["core"],cfg["population"]["sparse_max_snps"])
    hits,eligible,near,limit,npairs=pair_metrics(out,ids,d,rules)
    rows=[]
    for i,name in enumerate(ids):
        hold,review=[],[]
        mr=mis[i]/k
        hr=het[i]/(k-mis[i]) if mis[i]<k else None
        low_hr=low[i]/den[i] if den[i] else None
        if mr>rules["hold_missing_above"]:
            hold.append("CORE_MISSING")
        elif mr>rules["note_missing_above"]:
            review.append("BORDERLINE_MISSING")
        if hr is None or hr>rules["hold_het_above"]:
            hold.append("NO_CALLS" if hr is None else "CORE_HET")
        if low_hr is not None and low_hr>rules["review_low_background_het_above"]:
            review.append("BACKGROUND_HET")
        if absent[name]:
            hold.append("CHROMOSOME_MISSING")
        if not eligible[name]:
            hold.append("INSUFFICIENT_OVERLAP")
        if hits[name]:
            review.append("SIMILAR")
        state="HOLD" if hold else "REVIEW" if review else "KEEP"
        group=meta.get(name,{}).get("Subspecies","")
        nearest,neighbor=near.get(name,("",""))
        rows.append([name,group,raw[i]/total,k,mis[i],mr,hr,low_hr,",".join(absent[name]),eligible[name],
                     neighbor,nearest,len(hits[name]),state,",".join(hold+review)])
    summary=out/"samples.tsv"
    save(summary,"Sample_ID Group All_Missing Core_N Core_Missing_Count Core_Missing Core_Het Low_Background_Het "
         "Missing_Chromosomes Comparable Nbr Concordance Flagged_Pairs Proposed Reasons",rows)
    # 同批次但已变更的统计和配对也不得套用旧决定。
    token=content(a/"inputs.tsv")+"."+content(summary)+"."+content(out/"pairs.tsv")
    save(out/"review.tsv","Panel Evidence_Run Evidence_ID Sample_ID Proposed Decision Reason",
         ([panel_id,run,token,row[0],row[-2],"",""] for row in rows if row[-2]!="KEEP"))
    finish(root,out,panel_id,f"核心 {k}/{total} 个 SNP。指纹位点 {d.shape[1]}，共同有效下限 {limit}。"
           f"共 {len(ids)*(len(ids)-1)//2} 对，达到覆盖要求 {sum(eligible.values())//2} 对，"
           f"高度相似 {npairs} 对。相似性仅供复核，不证明同一材料。未自动使用外部身份资料。",
           dict(calls_table=a/"inputs.tsv",review=out/"review.tsv",pairs=out/"pairs.tsv",samples=summary))


if __name__=="__main__":
    p=arguments(__doc__,"panel_id")
    p.add_argument("--calls-run",required=True)
    run(**vars(p.parse_args()))
