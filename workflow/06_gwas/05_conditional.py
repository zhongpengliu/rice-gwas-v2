"""06E 条件检验。每个区间分别加入一个主位点剂量，重算邻近位点，不向主扫描补写结论。"""
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,finish,records,save
from common.regions import bounds,local,dosages,mean_fill
from common.gemma import fit,SUMMARY
from common.association import response
from common.bed import read,markers,decode


def run(root,study_id,run,region_run):
    out=fresh(location(root,"studies",study_id,"06E",run))
    p=location(root,"studies",study_id,"06D",region_run)
    d,files,_,loci=local(root,study_id,p)
    pad=d.cfg["regions"]["conditional_pad_bp"]
    tests=[]
    details=[]
    extra={}
    leads=dosages(d,{r["Lead"] for r in loci}) if loci else {}
    for row in loci:
        lead,c,label=row["Lead"],row["Chrom_ID"],row["Region"]
        left,right=bounds(int(row["Position"]),pad,d.lengths[c])
        lead_x=mean_fill(leads[lead],d.use)
        cov=np.column_stack([d.cov,lead_x])
        reason=response(d.y,cov,d.cfg["scan"]["min_observed"])
        scope=set()
        collinear=0
        q=np.linalg.qr(cov[d.use])[0]
        packed,n=read(d.prefix)
        if reason=="OK":
            for i,(chrom,key,pos,*_) in enumerate(markers(d.prefix)):
                if chrom!=c or not left<=pos<=right or key==lead:
                    continue
                v=decode(packed[i],n)
                if not np.any(v[d.use]>=0):
                    continue
                values=mean_fill(v,d.use)[d.use]
                values-=values.mean()
                residual=values-q@(q.T@values)
                if residual@residual<=.000101*(values@values):
                    collinear+=1
                else:
                    scope.add(key)
            if not scope:
                reason="NO_INDEPENDENT_MARKER"
        folder=out/label
        first=[label,lead,c,left,right,int((leads[lead][d.use]<0).sum()),collinear]
        if reason!="OK":
            tests.append([*first,reason,0,0,0,"","NA"])
            continue
        folder.mkdir()
        summary=fit(d,folder,scope,cov,c)
        save(folder/"summary.tsv",SUMMARY,[summary])
        second=min((r for r in records(folder/"statistics.tsv") if r["Status"]=="OK"),key=lambda r:float(r["P"]))
        tests.append([*first,"OK",summary[7],summary[6],summary[8],second["Marker"],second["P"]])
        for r in records(folder/"statistics.tsv"):
            if r["Status"]=="OK" and r["Scope"]!="NONE":
                details.append([label,lead,r["Marker"],r["P"],r["Beta"],r["Scope"]])
        extra["statistics_"+label]=folder/"statistics.tsv"
    save(out/"conditional.tsv","Region Lead Chrom_ID Start End Lead_Imputed Collinear Status Valid Invalid "
         "Study_Hits Best_Other P_Best_Other",tests)
    save(out/"residual_hits.tsv","Region Lead Other P Beta Scope",details)
    note=(f"{d.trait}。分别评估 {len(loci)} 个区间，{len(details)} 条剩余单性状显著记录。"
          "主位点缺失仅在协变量中按有表型材料的平均剂量填补。亲缘、PC、样本和检验阈值保持不变。"
          "条件结果只用于复核邻近信号。")
    finish(root,out,study_id,note,dict(extra,conditional=out/"conditional.tsv",
           residual_hits=out/"residual_hits.tsv",region_table=p/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--region-run",required=True)
    run(**vars(p.parse_args()))
