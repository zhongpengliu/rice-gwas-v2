"""06H 按事前计划汇总。缺性状、跨版本、重复模型或错误依赖均停止。可选步骤缺席须有明确记录。"""
from collections import defaultdict
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import arguments,location,fresh,receive,finish,records,unique,save
from common.association import parameters
from common.gemma import SUMMARY


def row(file):
    item,=records(file)
    return item


def attach(root,owner,out,batch,regions,extras):
    selected={}
    links={}
    tables=defaultdict(dict)
    for v in regions:
        r=location(root,"studies",owner,"06D",v)
        interval=receive(root,r,owner)
        b=interval["association_table"].parent
        if b.parent!=out.parent or not b.name.startswith("06B_"):
            raise ValueError("结果层级异常")
        main=receive(root,b,owner)
        fit=row(main["summary"])
        t=fit["Trait_ID"]
        if main["batch_table"]!=batch/"inputs.tsv" or t in selected or fit["Chrom_ID"]!="ALL":
            raise ValueError("主模型重复、批次或范围有误")
        selected[t]=(fit,interval,main)
        links[b/"inputs.tsv"]=links[r/"inputs.tsv"]=t
        tables[t].update(scan=b/"inputs.tsv",regions=r/"inputs.tsv")
    for step,name,versions in extras:
        for v in versions:
            path=location(root,"studies",owner,step,v)
            payload=receive(root,path,owner)
            key="association_table" if step=="06C" else "region_table"
            source=payload[key]
            t=links.get(source)
            if t is None or tables[t]["scan" if step=="06C" else "regions"]!=source:
                raise ValueError("可选分析与本批次不匹配 "+v)
            label=name
            if step=="06C":
                info=row(payload["summary"])
                if info["Trait_ID"]!=t or int(info["N"])!=int(selected[t][0]["N"]):
                    raise ValueError("补充模型样本不一致")
                label="model_"+info["Model"]
            if label in tables[t]:
                raise ValueError("重复登记 "+label)
            tables[t][label]=path/"inputs.tsv"
    return selected,tables


def support(model,files,snps,cfg):
    info=row(files["summary"])
    threshold=cfg["scan"]["alpha"]/int(info["M"])
    ok=info["Fit"] in ("OK","CONVERGED")
    valid=bad=0
    evidence=[]
    for r in records(files["secondary"]):
        if r["Status"]=="OK":
            valid+=1
        else:
            bad+=1
        if r["Marker"] in snps:
            usable=ok and r["Status"]=="OK"
            evidence.append([snps[r["Marker"]],r["Marker"],model,r["P"] if usable else "NA",
                             r["Status"],threshold,int(float(r["P"])<=threshold) if usable else "NA"])
    if valid!=int(info["Valid"]) or bad!=int(info["Invalid"]):
        raise ValueError("补充模型检验数不一致")
    seen={r[1] for r in evidence}
    for key,label in snps.items():
        if key not in seen:
            evidence.append([label,key,model,"NA","NOT_TESTED",threshold,"NA"])
    return evidence


def interactions(files,loci,rules):
    audit=json.loads(files["diagnostics"].read_text())
    eligible=audit["variance_fit"]=="CONVERGED"
    strict=set()
    exploratory=set()
    for pair in records(files["interaction"]):
        if not eligible:
            if pair["SIG_BONF"]!="NA" or pair["SIG_BH_FDR"]!="NA":
                raise ValueError("未收敛互作不能用于推断")
            continue
        if pair["SIG_BONF"]!="Yes" and pair["SIG_BH_FDR"]!="Yes":
            continue
        for loc in loci:
            pad=rules["interaction_pad_bp"]
            if any(str(pair["CHR"+k])==loc["Chrom_ID"] and
                   int(loc["Start"])-pad<=int(pair["BP"+k])<=int(loc["End"])+pad for k in ("1","2")):
                (strict if pair["SIG_BONF"]=="Yes" else exploratory).add(loc["Region"])
    return audit,strict,exploratory-strict


def run(root,study_id,run,input_run,region_run,secondary_run,conditional_run,finemap_run,gene_run):
    out=fresh(location(root,"studies",study_id,"06H",run))
    a=location(root,"studies",study_id,"06A",input_run)
    plan=receive(root,a,study_id,"plan","config","sizes","study","panel","ld","ld_summary","cv",
                 "status","pruning","panel_config","phenotypes","reference_table","population_table")
    cfg=parameters(plan["config"])
    targets={r["Trait_ID"]:r for r in records(plan["plan"]) if r["Use"]=="RUN"}
    extras=[("06C","model",secondary_run),("06E","conditional",conditional_run),
            ("06F","finemap",finemap_run),("06G","genes",gene_run)]
    selected,tables=attach(root,study_id,out,a,region_run,extras)
    if selected.keys()!=targets.keys():
        raise ValueError("性状交付集合与运行计划不一致")
    overview=[]
    loci=[]
    checks=[]
    models=[]
    epi=[]
    links=[]
    payload=dict(plan,batch_table=a/"inputs.tsv")
    for i,(tid,meta) in enumerate(targets.items(),1):
        info,region,scan=selected[tid]
        locs=list(records(region["regions"]))
        leads={r["Lead"]:r["Region"] for r in locs}
        if (info["N"]!=meta["N"] or info["Scoped"]!=meta["Markers"] or
                sum(int(r["Hits"]) for r in locs)!=int(info["Trait_Hits"]) or len(leads)!=len(locs)):
            raise ValueError("主位点汇总与设计不符")
        condition={}
        fine={}
        genes=defaultdict(int)
        strict=set()
        explor=set()
        interaction="NOT_REQUESTED"
        for name,table in tables[tid].items():
            ident=f"T{i}_{name}"
            payload[ident]=table
            links.append([tid,name,ident])
            if name in ("scan","regions"):
                continue
            data=receive(root,table.parent,study_id)
            if name.startswith("model_"):
                model=name[6:]
                m=row(data["summary"])
                models.append([tid,model,*[m[k] for k in ("Panel","N","M","Fit","Valid","Invalid")]])
                if model=="remmax":
                    z,strict,explor=interactions(data,locs,cfg["secondary"])
                    interaction=z["variance_fit"]
                    epi.append([tid,interaction,z["M_pairs"],z["n_exact_lt_pcut_pairs"],
                                *[z[k] if z[k] is not None else "NA" for k in
                                  ("n_sig_bonf","n_sig_bh_fdr","top_hub_snp_share","hub_inflation_warning")]])
                else:
                    checks.extend([[tid,*r] for r in support(model,data,leads,cfg)])
            elif name=="conditional":
                condition=unique(records(data["conditional"]),"Region")
                if set(condition)!=set(leads.values()):
                    raise ValueError("条件分析缺少区间")
            elif name=="finemap":
                fine=unique(records(data["pip"]),"Marker")
                if any(r["Status"]!="OK" for r in fine.values()):
                    raise ValueError("主窗口包含无效 PIP")
            elif name=="genes":
                for g in records(data["overlap"]):
                    genes[g["Region"]]+=1
        for loc in locs:
            label=loc["Region"]
            lead=loc["Lead"]
            effect=condition.get(label)
            cond=effect["Status"] if effect else "NOT_REQUESTED"
            residual=effect["Study_Hits"] if cond=="OK" else "NA"
            pip=fine[lead]["PIP"] if lead in fine else "NA"
            state=("STRICT" if label in strict else "EXPLORATORY_BH" if label in explor else "NONE"
                   ) if interaction=="CONVERGED" else interaction
            loci.append([*loc.values(),cond,residual,pip,genes[label] if "genes" in tables[tid] else "NA",state])
        overview.append([tid,meta["Report_Role"],meta["Method"],*[info[k] for k in SUMMARY[2:-2]],
                         len(locs),len(set(r["LD_Cluster"] for r in locs)),
                         *["INCLUDED" if k in tables[tid] else "NOT_REQUESTED" for k in ("conditional","finemap","genes")],
                         interaction])
    save(out/"summary.tsv","Trait_ID Report_Role Method N Scoped Tested Filtered Invalid Valid Study_Hits Trait_Hits "
         "Regions LD_Clusters Conditional FineMap Genes Interaction",overview)
    save(out/"loci.tsv","Trait_ID Region Chrom_ID Start End Lead Position P Beta ALT Scope Hits LD_Cluster Missing "
         "High_Missing Conditional Residual_Study_Hits Lead_PIP Overlapping_Genes Interaction",loci)
    save(out/"support.tsv","Trait_ID Region Lead Model P Status Threshold Within_Model_Significant",checks)
    save(out/"models.tsv","Trait_ID Model Panel N M Fit Valid Invalid",models)
    save(out/"interaction.tsv","Trait_ID Fit Pair_Family Reported Bonferroni BH Hub_Share Hub_Warning",epi)
    save(out/"sources.tsv","Trait_ID Component Key",links)
    for label in ("summary","loci","support","models","interaction","sources"):
        payload[label]=out/(label+".tsv")
    note=(f"按计划完整交付 {len(overview)} 个性状、{len(loci)} 个区间。仅主模型产生主关联结果。"
          "补充支持按相同主标记、单模型校正阈值汇报，不累计为独立重复。"
          "互作按原稀疏集全部位点对校正，严格与探索性区间互斥。")
    finish(root,out,study_id,note,payload)


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--input-run",required=True)
    p.add_argument("--region-run",action="append",required=True)
    for k in ("secondary","conditional","finemap","gene"):
        p.add_argument("--"+k+"-run",action="append",default=[])
    run(**vars(p.parse_args()))
