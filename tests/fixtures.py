"""按参数生成独立的模拟项目。无外部数据、真实材料名或已知答案。"""
import csv
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import pysam
import pysam.bcftools
import yaml

SRC=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(SRC/"workflow"))
from common.tables import SAMPLES,TRAITS
from common.files import records


def config(path,data):
    path.write_text(yaml.safe_dump(data,sort_keys=False,allow_unicode=True),encoding="utf8")


def example(root,n=67,k=3,m=70,seed=312,kind="vcf",fmt="tsv",groups=3,quality=True,exceptions=False,design=None,names_override=None):
    """任意目标染色体数、样本数、表头和 ID 顺序，额外序列无变异。"""
    rng=np.random.default_rng(seed)
    ref=root/"references/refA"
    panel=root/"panels/lines"
    study=root/"studies/measure"
    p,s=panel/"02_inputs",study/"02_inputs"
    for folder in (ref,p/"raw",s/"raw"):
        folder.mkdir(parents=True)
    names=[f"Alt_scaffold_{i+1:02}" for i in range(k)]
    length=(m+2)*120
    fa=ref/"genome.fa"
    fa.write_text("".join(f">{name} reference\n"+"ACGT"*(length//4)+"\n" for name in names)+">extra\nATTNCG\n")
    pysam.faidx(str(fa))
    (ref/"chromosomes.tsv").write_text("".join(f"{c}\t{i}\n" for i,c in enumerate(names,1)))
    config(ref/"reference.yaml",dict(reference_id="refA",assembly="Demo-1",nuclear_chromosomes=k,
                                     fasta=fa.name,fai=fa.name+".fai",chromosome_map="chromosomes.tsv"))
    ids=names_override if names_override is not None else ["001","1",*[f"P{i:04}" for i in range(2,n)]]
    if len(ids)!=n or len(set(ids))!=n:
        raise ValueError("模拟编号错误")
    gtfile=p/"raw"/("a.bcf" if kind=="bcf" else "a.vcf.gz")
    aliases={f"ctg{i+1}":name for i,name in enumerate(names)}
    header=pysam.VariantHeader()
    for key in aliases:
        header.contigs.add(key,length=length)
    header.formats.add("GT",1,"String","genotype")
    if quality:
        header.formats.add("DP",1,"Integer","depth")
        header.formats.add("GQ",1,"Integer","quality")
    for name in ids:
        header.add_sample(name)
    truth=[]
    with pysam.VariantFile(str(gtfile),"wb" if kind=="bcf" else "wz",header=header) as out:
        for c,chrom in enumerate(aliases,1):
            for j in range(m):
                pos=120*j+1
                r=out.new_record(contig=chrom,start=pos-1,alleles=("A","G"))
                geno=2*rng.binomial(1,rng.uniform(.15,.70),n)
                geno[rng.random(n)<.025]=1
                if design is not None:
                    geno=design[0][:,(c-1)*m+j].copy()
                if exceptions:
                    geno[1]=geno[0]
                    geno[2]=1
                truth.append(geno)
                for i,name in enumerate(ids):
                    sample=r.samples[name]
                    sample["GT"]=((0,0),(0,1),(1,1))[geno[i]]
                    if quality:
                        sample["DP"]=3 if j%2==0 else 15
                        sample["GQ"]=10 if j%2==0 else 40
                    if exceptions:
                        if i==3 and j%2==0:
                            sample["GT"]=(None,None)
                        if j==0:
                            if quality and i==4:
                                sample["DP"]=2
                            if quality and i==5:
                                sample["GQ"]=9
                            if i==6:
                                sample["GT"]=(None,1)
                            if quality and i==7:
                                sample["DP"]=None
                out.write(r)
    if kind=="bcf":
        pysam.bcftools.index("-c",str(gtfile))
        ext=".csi"
    else:
        pysam.tabix_index(str(gtfile),preset="vcf",csi=kind=="csi")
        ext=".csi" if kind=="csi" else ".tbi"
    config(panel/"panel.yaml",dict(panel_id="lines",reference_id="refA",aliases=aliases,
                                   genotypes={"file":gtfile.name,"index":gtfile.name+ext}))
    with (p/"samples.tsv").open("w") as f:
        print(*SAMPLES,sep="\t",file=f)
        for i in reversed(range(n)):
            print(ids[i],"",f"Group{i%groups}" if groups else "","synthetic","",sep="\t",file=f)
        print("MetaOnly","","","","",sep="\t",file=f)
    traits=[("Height","H","SINGLE","PRIMARY"),("SizeA","Size","BLUP","PRIMARY"),
            ("SizeB","Size","BLUP","PRIMARY"),("Legacy","L","PRECOMPUTED","SENSITIVITY"),
            ("Raw","R","UNASSIGNED","REVIEW_ONLY")]
    with (s/"traits.tsv").open("w") as f:
        print(*TRAITS,sep="\t",file=f)
        for i,(col,tid,method,role) in enumerate(traits):
            print(col,tid,"",tid,"cm" if tid!="R" else "UNKNOWN",2000+i,"site",
                  method,"RAW","UNKNOWN",role,"KEEP",json.dumps(["NA","#DIV/0!"]),sep="\t",file=f)
    ph=s/"raw"/("measure."+fmt)
    config(study/"study.yaml",dict(study_id="measure",panel_id="lines",reference_id="refA",
           multi_min_observed=max(3,n//2),phenotypes=dict(file=ph.name,worksheet="Data" if fmt=="xlsx" else None,
                                                          header_row=1,id_column="Line")))
    y=truth[m//2]*2.5+rng.normal(size=n)
    if design is not None:
        y=design[1]
    rows=[["Line",*[r[0] for r in traits]]]
    for i in reversed(range(n if design is not None else n-1)):
        rows.append([ids[i],y[i]+10,y[i]+rng.normal()+12,y[i]+rng.normal()+17,30+rng.normal(),
                     ["#DIV/0!","3NA4","NA",0,"=1+2"][i%5]])
    rows.append(["PhenoOnly",12,5,6,31,""])
    if fmt=="xlsx":
        from openpyxl import Workbook
        book=Workbook()
        book.active.title="Data"
        for row in rows:
            book.active.append(row)
        book.save(ph)
        book.close()
    else:
        with ph.open("w",newline="") as f:
            csv.writer(f,delimiter="\t" if fmt=="tsv" else ",").writerows(rows)
    return ids,truth


def call(module,step,root,*args,fail=None,timeout=150):
    """验收使用真实命令行。所有输入、输出限于本次测试的临时目录。"""
    file,=(SRC/"workflow"/module).glob(step+"_*.py")
    result=subprocess.run([sys.executable,"-I","-B",str(file),str(root),*args],text=True,
                          stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=timeout)
    if fail is None and result.returncode!=0:
        raise AssertionError(result.stdout[-2500:])
    if fail is not None and (not result.returncode or fail not in result.stdout):
        raise AssertionError("expected "+fail+"\n"+result.stdout[-1800:])
    return result.stdout


def intake(root):
    call("02_inputs","01",root,"refA","r1")
    call("02_inputs","02",root,"lines","r1","--reference-run","r1")
    call("02_inputs","03",root,"measure","r1")
    call("02_inputs","04",root,"measure","r1","--reference-run","r1","--panel-run","r1","--trait-run","r1")
    return root/"studies/measure/02_inputs/02D_r1"
