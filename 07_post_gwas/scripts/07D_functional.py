"""07D。只注释 07B 的 Tier 1/2 窗口。原始组装、共享数据库和 03E 不写入。"""
from pathlib import Path
import sys
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]),str(HERE),str(HERE.parents[1]/"06_gwas/scripts")]
from common.association import stage
from common.files import records, save, unique
from common.files import content, manifest
from common.paths import required_file
from collections import Counter,defaultdict
from bisect import bisect_left,bisect_right
from tempfile import TemporaryDirectory
import csv
import gzip
import json
import subprocess
import pysam

from common.annotations import declaration, functional_mode
from common.pilaf import NETWORK
from common.population import run_tool
from study_data import marker_rows

WINDOW="Trait_ID Region_ID Window_ID"
VARIANTS="Variant_ID CHR VCF_Chrom POS REF ALT Gene_ID Gene_Name Transcript Consequence Impact Warnings"
SCORE=WINDOW+" Gene_ID Rank Score Orthologs QTL Publications Coexpression"
QC=WINDOW+" CHR Start End SNPs Reference_Genes Scored_Genes Mode Status"
ENV=Path(sys.prefix).parent


def names_by_chrom(sequences,aliases):
    inverted={v:k for k,v in aliases.items()}
    if len(inverted)!=len(aliases):
        raise ValueError("资源别名歧义")
    names={}
    for row in sequences:
        c,ref=row["Chrom_ID"],row["Reference_Chrom"]
        if c and names.setdefault(c,inverted.get(ref,ref))!=inverted.get(ref,ref):
            raise ValueError('同一染色体映射到多个名称 '+c)
    if len(set(names.values()))!=len(names):
        raise ValueError("资源染色体别名不唯一")
    return names


def panel_targets(task,windows):
    """先用 BIM 形成目标集合，再独立回读 VCF，核对完整变异键。"""
    intervals=defaultdict(list)
    raw={}
    for w in windows:
        c=w["CHR"]
        if raw.setdefault(c,w["VCF_Chrom"])!=w["VCF_Chrom"]:
            raise ValueError("同一染色体包含多个序列名")
        intervals[c].append((int(w["Start"]),int(w["End"])))
    merged={}
    for c,bounds in intervals.items():
        ranges=merged[c]=[]
        for lo,hi in sorted(bounds):
            if not 1<=lo<=hi:
                raise ValueError("07B 窗口越界")
            if ranges and lo<=ranges[-1][1]+1:
                ranges[-1][1]=max(hi,ranges[-1][1])
            else:
                ranges.append([lo,hi])
    expected={}
    cursor=Counter()
    for c,key,pos,ref,alt in marker_rows(task.read("03E","bim")):
        if c not in merged:
            continue
        parts=merged[c]
        while cursor[c]<len(parts) and pos>parts[cursor[c]][1]:
            cursor[c]+=1
        if cursor[c]<len(parts) and parts[cursor[c]][0]<=pos:
            expected[(c,pos)]=(key,c,raw[c],pos,ref,alt)
    variants=[]
    with pysam.VariantFile(str(task.read("03E","vcf")),index_filename=str(task.read("03E","index")),
                           drop_samples=True) as vcf:
        for c in sorted(merged,key=int):
            chrom=raw[c]
            for lo,hi in merged[c]:
                for v in vcf.fetch(chrom,lo-1,hi):
                    item=expected.pop((c,v.pos),None)
                    if item is None or v.id!=item[0] or (v.ref,v.alts)!=(item[4],(item[5],)):
                        raise ValueError(f"VCF 与 BIM 变异不一致 {chrom} {v.pos}")
                    variants.append(item)
    if expected:
        raise ValueError("03E 索引未读全目标位点")
    return variants


def consequences(record,item,seq):
    key,c,vcf,pos,ref,alt=item
    cols=record.rstrip("\r\n").split("\t")
    if len(cols)<8 or cols[:5]!=[seq,str(pos),key,ref,alt]:
        raise ValueError("SnpEff 改变变异身份或顺序 "+key)
    ann=[s[4:] for s in cols[7].split(";") if s.startswith("ANN=")]
    if len(ann)!=1 or not ann[0]:
        raise ValueError("缺少 SnpEff ANN "+key)
    for text in ann[0].split(","):
        a=text.split("|")
        if (len(a)<16 or a[0]!=alt or not a[1] or a[2] not in ("LOW","MODIFIER","MODERATE","HIGH")
                or "ERROR_" in a[15] or "WARNING_REF_DOES_NOT_MATCH_GENOME" in a[15]):
            raise ValueError(f"SnpEff 注释不可用 {key} {text}")
        yield [*item,a[4] or "NA",a[3] or "NA",a[6] or "NA",a[1],a[2],a[15] or "NA"]


def annotate(task,base,items,names):
    """不向程序目录放库。独立工作目录只引用 02E 已登记的二进制文件。"""
    db=base/"data/ref"
    db.mkdir(parents=True)
    (db/"snpEffectPredictor.bin").symlink_to(task.read("02E","snpeff"))
    if "snpeff_sequence" in task.tables["02E"]:
        (db/"sequence.bin").symlink_to(task.read("02E","snpeff_sequence"))
    (base/"snpEff.config").write_text("data.dir = ./data\nref.genome : Project reference\n")
    out=task.out/"functional_variants.tsv.gz"
    n=0
    with gzip.open(out,"xt",encoding="utf8") as target:
        writer=csv.writer(target,delimiter="\t",lineterminator="\n")
        writer.writerow(VARIANTS.split())
        if not items:
            return out,n
        with (base/"query.vcf").open("x") as f:
            print("##fileformat=VCFv4.2",file=f)
            for c in sorted({row[1] for row in items},key=int):
                print(f"##contig=<ID={names[c]}>",file=f)
            print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",file=f)
            for key,c,_,pos,ref,alt in items:
                print(names[c],pos,key,ref,alt,".","PASS",".",sep="\t",file=f)
        java=ENV/"annotation/bin/java"
        cmd=["bash",ENV.parents[1]/"run_env.sh","annotation",java,"-Xmx6g",
             f"-XX:ActiveProcessorCount={task.jobs}","-jar",ENV/"annotation/share/snpeff/snpEff.jar",
             "ann","-noLog","-noStats","-noDownload","-c","snpEff.config","ref","query.vcf"]
        with (base/"out.vcf").open("x") as f:
            subprocess.run(cmd,cwd=base,stdout=f,check=True)
        with (base/"out.vcf").open() as f:
            data=(line for line in f if not line.startswith("#"))
            for line,item in zip(data,items,strict=True):
                for consequence in consequences(line,item,names[item[1]]):
                    writer.writerow(consequence)
                    n+=1
    return out,n


def score_rows(scores,expected):
    if scores.keys()!=set(expected):
        raise ValueError("RicePilaf 基因与 02E 不符")
    rows=[]
    for gene,parts in scores.items():
        if len(parts)!=4 or any(type(n) is not int or n<0 for n in parts):
            raise ValueError("RicePilaf 分项不全 "+gene)
        rows.append((gene,sum(parts),*parts))
    return sorted(rows,key=lambda x:(-x[1],x[0]))


def pilaf(task,base,info,mode_name,windows,genes,counts):
    use=mode_name=="COMPATIBLE_4D"
    specs={}
    by_chrom=defaultdict(list)
    for gene,r in genes.items():
        by_chrom[r["Chrom_ID"]].append((int(r["Start"]),int(r["End"]),gene))
    if use:
        resource=info["ricepilaf"]
        if any(resource.get(k,v)!=task.cfg[k] for k,v in NETWORK.items()):
            raise ValueError("RicePilaf 网络与 02E 不符")
        names=names_by_chrom(genes.values(),resource.get("aliases",{}))
        (base/"static").mkdir()
        (base/"static/app_data").symlink_to(task.sources["annotation_table"].parent.parent/resource["app_data"])
    keys=[]
    for w in windows:
        c,lo,hi=w["CHR"],int(w["Start"]),int(w["End"])
        ids=sorted(g for l,h,g in by_chrom[c] if h>=lo and l<=hi)
        lookup={g.removeprefix("gene:"):g for g in ids}
        if len(lookup)!=len(ids):
            raise ValueError("RicePilaf 归一化后基因 ID 重复")
        interval=f"{names[c]}:{lo}-{hi}" if use and ids else ""
        if use and ids:
            specs[interval]=sorted(lookup)
        keys.append((w,interval,lookup))
    result={}
    if specs:
        (base/"query.json").write_text(json.dumps({"regions":specs,"settings":task.cfg}))
        run_tool("ricepilaf",[ENV/"ricepilaf/bin/python","-I","-B",HERE/"ricepilaf_score.py"],
                 base,base/"pilaf.log")
        result=json.loads((base/"answer.json").read_text())
        if result.keys()!=specs.keys():
            raise ValueError("RicePilaf 窗口覆盖不完整")
    qc,scores,ties=[],[],[]
    for w,interval,lookup in keys:
        wid=[w[k] for k in WINDOW.split()]
        rows=score_rows(result.get(interval,{}),lookup) if use else []
        status=("SCORED" if lookup else "NO_REFERENCE_GENES") if use else "DISABLED_3D"
        n=Counter(r[1] for r in rows)
        for rank,(g,value,*parts) in enumerate(rows,1):
            record=[*wid,lookup[g],rank,value,*parts]
            scores.append(record)
            if n[value]>1:
                ties.append(record)
        qc.append([*wid,w["CHR"],w["Start"],w["End"],counts[tuple(wid)],len(lookup),len(rows),mode_name,status])
    files={}
    for alias,name,header,data in (("scores","ricepilaf_scores",SCORE,scores),
                                   ("ties","ricepilaf_ties",SCORE,ties),("window_qc","window_qc",QC,qc)):
        files[alias]=task.out/(name+".tsv")
        save(files[alias],header,data)
    return files,len(scores)


def source_chromosomes(task):
    """07B → 06A → 02B。确认 GFF 和面板引用同一份 02A，包含没有基因的序列。"""
    def parent(folder,key):
        row=manifest(folder,folder.parent.name)[key]
        path=required_file(task.root,row["Path"])
        task.track(path)
        if path.stat().st_size!=int(row["Bytes"]) or content(path)!=row["Content_ID"]:
            raise ValueError("染色体来源变化 "+key)
        return path
    design=task.read("07B","design_table").parent
    panel=parent(design,"panel_table").parent
    if parent(panel,"reference_table")!=task.read("02E","reference_table"):
        raise ValueError("02E 与面板组装不同")
    return list(records(parent(panel,"chromosomes")))


def run(task):
    ref=task.sources["annotation_table"].parent.parent
    name=task.read("02E","annotation_manifest").relative_to(ref)
    config,files=declaration(task.root,ref.name,name.as_posix())
    listed=task.tables["02E"].keys()-{"reference_table","report","annotations","compatibility"}
    if listed!=files.keys():
        raise ValueError("02E 配套文件清单发生变化，请核对资源并重新登记新批次")
    status={r["Resource"]:r["Status"] for r in records(task.read("02E","compatibility","compatibility.tsv"))}
    mode_name=functional_mode(status,task.cfg["ricepilaf"])
    for alias,path in files.items():
        if (alias.startswith("pilaf_") or alias=="ricepilaf") and mode_name=="DISABLED_3D":
            continue
        if task.read("02E",alias)!=path:
            raise ValueError("注释登记路径发生变化 "+alias)
    genes=unique(records(task.read("02E","annotations","annotations.tsv")),"Gene_ID")
    windows=list(records(task.read("07B","windows","windows.tsv")))
    regions={(q["Trait_ID"],q["Region_ID"]):q for q in records(task.read("07B","regions","regions.tsv"))
             if q["Evidence_Tier"] in ("Tier 1","Tier 2")}
    items=panel_targets(task,windows)
    positions=defaultdict(list)
    for _,c,_,p,ref,alt in items:
        positions[c].append(p)
    counts={}
    for w in windows:
        key=tuple(w[k] for k in WINDOW.split())
        q=regions[key[:2]]
        a=positions[w["CHR"]]
        n=bisect_right(a,int(w["End"]))-bisect_left(a,int(w["Start"]))
        if (key in counts or n!=int(w["SNPs"]) or q["CHR"]!=w["CHR"] or
            not int(q["Start"])<=int(w["Start"])<=int(w["End"])<=int(q["End"])):
            raise ValueError(f"07B 窗口或 03E 位点数不符 {key}")
        counts[key]=n
    if {k[:2] for k in counts}!=regions.keys():
        raise ValueError("Tier 1/2 并未全部交付窗口")
    chroms=source_chromosomes(task)
    names=names_by_chrom(chroms,config["snpeff"].get("aliases",config["aliases"]))
    with TemporaryDirectory(dir=task.out) as tmp:
        path,n=annotate(task,Path(tmp),items,names)
        files,total=pilaf(task,Path(tmp),config,mode_name,windows,genes,counts)
    task.save(f"SnpEff 5.2a 核对 {len(items)} 个唯一 SNP，保留 {n} 条后果。"
              f"共 {len(windows)} 个窗口。模式 {mode_name}，RicePilaf 评分 {total} 行。"
              "全体同分另列，未启用、无基因与错误分开处理。",functional=path,**files)


if __name__=="__main__":
    run(stage("07D"))
