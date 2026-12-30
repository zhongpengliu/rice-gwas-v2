"""只在隔离的合成面板中新建编码注释和小库，保留原 02E。用分析环境运行，建库调用共享 01。"""
import hashlib
import json
from pathlib import Path
import pickle
import subprocess
import sys

import yaml
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from common.pilaf import REFS,DB
SOFT=(BASE/"01_software/.pixi").resolve().parent
ENV=SOFT/".pixi/envs"


def library(dest,genes):
    import gffutils
    def database(rel,rows):
        target=dest/rel
        target.parent.mkdir(parents=True,exist_ok=True)
        text="##gff-version 3\n"+"".join("\t".join(map(str,r))+"\n" for r in rows)
        db=gffutils.create_db(text,dbfn=str(target),from_string=True,disable_infer_genes=True,
                              disable_infer_transcripts=True)
        db.conn.close()
    def table(rel,value):
        path=dest/(rel+".pickle")
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open("xb") as f:
            pickle.dump(value,f)
    def text(rel,rows):
        path=dest/rel
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text("".join(line+"\n" for line in rows))
    # 每个参考各有一个可重现的同源基因。另设区间中同分的基因。
    genes=[(gene,f"Chr{int(c):02d}",lo,hi,strand) for gene,c,lo,hi,strand in genes]
    ids=[g[0] for g in genes]
    for ref in ("Nb",*REFS):
        names=ids if ref=="Nb" else [ref+"_"+i for i in ids]
        database(DB if ref=="Nb" else f"annotations/{ref}/{ref}.gff.db",
                 [(ch,"demo","gene",lo,hi,".",s,".","ID="+n) for n,(_,ch,lo,hi,s) in zip(names,genes)])
        table(f"gene_id_mapping/ogi_mapping/{ref}_to_ogi",{n:f"OG{i}" for i,n in enumerate(names)})
        if ref!="Nb":
            database(f"alignments/Nb_{ref}/Nb_{ref}.gff.db",
                     [(ch,"demo","match",lo,hi,".",s,".",f"ID=aln{i};Name={ch}:{lo}-{hi}")
                      for i,(_,ch,lo,hi,s) in enumerate(genes)])
    text("gene_descriptions/Nb/Nb_gene_descriptions.csv",
         ["Gene_ID,Description,UniProtKB/Swiss-Prot"]+[f"{g},simulated,prot{i}" for i,g in enumerate(ids)])
    table("gene_id_mapping/msu_mapping/msu_to_rap",{g:[f"RAP{i}"] for i,g in enumerate(ids)})
    for item in ("gene_id_mapping/iric_mapping/msu_to_iric","iric_data/interpro","iric_data/pfam"):
        table(item,{})
    table("qtaro/qtaro",{ids[0]:{"size":{"length":["sim-1","sim-2"]}}})
    table("text_mining/pubmed_per_gene",{ids[0]:{"sim-1":1},ids[1]:{"sim-1":2}})
    net="network_modules/OS-CX"
    blocks=[ids[:5],ids[5:]] if len(ids)>5 else [ids]
    blocks.append([f"bg{i}" for i in range(200)])
    text(net+"/MSU/clusterone/30/clusterone-module-list.tsv",["\t".join(b) for b in blocks])
    table(net+"/MSU_to_modules/clusterone/30/genes_to_modules",
          {n:{i} for i,b in enumerate(blocks,1) for n in b})
    for term in ("go","to","po","pathway"):
        table("enrichment_analysis/genes_to_ontology_pathway/genes_to_"+term,
              {g:{term+"1"} for g in ids})
    for i in range(1,len(blocks)+1):
        for label in ("go","to","po","ora","spia","pe"):
            kind="ontology" if label in ("go","to","po") else "pathway"
            text(f"enrichment_analysis/OS-CX/output/clusterone/30/{kind}_enrichment/{label}/results/{label}-df-{i}.tsv",
                 ["Term\tValue\tID",label+"1\t0.01\t1"])


def coding(root,mode):
    from common.files import records
    if not (root/"truth.npy").is_file() or root.is_symlink():
        raise ValueError("仅用于含模拟真值的新验收项目")
    ref=root/"references/Plant"
    chroms=list(records(ref/"02A_r1/sequences.tsv"))
    tag=mode
    mode="db_"+mode
    base=ref/mode
    base.mkdir()
    db=base/"data/toy"
    db.mkdir(parents=True)
    fasta=ref/yaml.safe_load((ref/"reference.yaml").read_text())["fasta"]
    (db/"sequences.fa").symlink_to(fasta)
    # 主模拟首条染色体有相同评分和转座子，最后一条另有负链和无标记基因。
    genes=[]
    lines=["##gff-version 3"]
    for i,seq in enumerate(chroms):
        chrom=seq["Reference_Chrom"]
        sites=[3101,20101,12101,14101,16101,22101] if i==0 else [7101]
        if i==len(chroms)-1 and tag!="empty":
            sites=[int(seq["Length"])-5399,int(seq["Length"])-9399,int(seq["Length"])-7499]
        for j,pos in enumerate(sites):
            lo=pos-99-j%3
            if tag=="multi" and i==len(chroms)-1 and j==0:
                lo+=1000
            hi=lo+(1298 if tag=="multi" and i==0 and j==0 else 299)
            strand="-" if (j%2 or i==len(chroms)-1) else "+"
            name=f"LOC_OsSIM{i:02d}g{j:03d}"
            genes.append((name,seq["Chrom_ID"],lo,hi,strand))
            note="retrotransposon" if j==5 else "simulated"
            for feature,attrs in (("gene",f"ID={name};Name={name};Note={note};biotype=protein_coding"),
                                  ("mRNA",f"ID=tx_{name};Parent={name};biotype=protein_coding"),
                                  ("exon",f"ID=ex_{name};Parent=tx_{name}"),
                                  ("CDS",f"ID=cds_{name};Parent=tx_{name}")):
                lines.append("\t".join([chrom,"sim",feature,str(lo),str(hi),".",strand,
                                        "0" if feature=="CDS" else ".",attrs]))
    gff=base/"genes.gff3"
    gff.write_text("\n".join(lines)+"\n")
    (db/"genes.gff").symlink_to(gff)
    (base/"snpEff.config").write_text("data.dir = ./data\ntoy.genome : Synthetic\n")
    jar=ENV/"annotation/share/snpeff/snpEff.jar"
    subprocess.run(["bash",SOFT/"run_env.sh","annotation",ENV/"annotation/bin/java","-Xmx768m",
                    "-jar",jar,"build","-noLog","-gff3","-noCheckCds","-noCheckProtein",
                    "-c","snpEff.config","toy"],check=True,cwd=base)
    subprocess.run(["bash",SOFT/"run_env.sh","ricepilaf", ENV/"ricepilaf/bin/python","-I","-B",
                    Path(__file__).resolve(),"build",base/"app_data",json.dumps(genes)],check=True)
    names=[g[0] for g in genes]
    (base/"cross.tsv").write_text("Gene_ID\tAlternate_ID\n"+ "".join(
        f"{g}\tRAP{i}\n" for i,g in enumerate(names))+f"{names[2]}\tRAP1\n")
    (base/"known.tsv").write_text("Gene_ID\tName\n"+names[0]+"\tDemoA\n")
    info=dict(assembly="Demo",version="sim")
    fp=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
    manifest=dict(assembly="Demo",gff3=mode+"/genes.gff3",gene_map=mode+"/cross.tsv",
                  known_genes=dict(info,path=mode+"/known.tsv"),
                  snpeff=dict(info,path=mode+"/data/toy/snpEffectPredictor.bin",sequence=mode+"/data/toy/sequence.bin",
                              fasta_sha256=fp(fasta),gff3_sha256=fp(gff)),
                  ricepilaf=dict(info,path=f"{mode}/app_data/{DB}",app_data=mode+"/app_data",
                                    aliases={f"Chr{int(c['Chrom_ID']):02d}":c["Reference_Chrom"] for c in chroms}))
    with (ref/f"annotations_{tag}.yaml").open("x") as f:
        yaml.safe_dump(manifest,f,sort_keys=False)
    print("Created synthetic SnpEff and RicePilaf resources",mode,len(genes),flush=True)


if __name__=="__main__":
    if sys.argv[1]=="build":
        library(Path(sys.argv[2]),json.loads(sys.argv[3]))
    else:
        coding(Path(sys.argv[1]).resolve(),sys.argv[2])
