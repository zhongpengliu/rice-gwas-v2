"""三个独立声明。样本编号按原始文本比较，不从文件名猜测资源版本。"""
from .paths import required_file, inside, relative_name
from .settings import load_yaml, check_fields, identifier, text, positive
from .files import valid


def read(root,scope,name):
    base=inside(root,scope+"/"+valid(name))
    singular=scope[:-1] if scope!="studies" else "study"
    path=required_file(base,singular+".yaml")
    data=load_yaml(path)
    if data.get(singular+"_id")!=name:
        raise ValueError(f"{path} 编号与目录不一致")
    return base,path,data


def reference(root,name):
    base,path,cfg=read(root,"references",name)
    check_fields(cfg,dict(reference_id=identifier,assembly=text,nuclear_chromosomes=positive,
                          fasta=relative_name,fai=relative_name,chromosome_map=relative_name),str(path))
    if cfg["fai"]!=cfg["fasta"]+".fai":
        raise ValueError("FAI 必须与 FASTA 同名")
    return cfg,{"reference":path,**{k:required_file(base,cfg[k]) for k in ("fasta","fai","chromosome_map")}}


def panel(root,name):
    base,path,cfg=read(root,"panels",name)
    cfg.setdefault("aliases",{})
    check_fields(cfg,dict(panel_id=identifier,reference_id=identifier,aliases=lambda a:type(a) is dict
                          and all(text(k) and text(v) for k,v in a.items()),
                          genotypes=dict(file=relative_name,index=relative_name)),str(path))
    file,index=cfg["genotypes"]["file"],cfg["genotypes"]["index"]
    if not ((file.endswith(".vcf.gz") and index in (file+".tbi",file+".csi"))
            or (file.endswith(".bcf") and index==file+".csi")):
        raise ValueError("需要 VCF.gz 及同名 TBI/CSI，或 BCF 及同名 CSI")
    data=inside(base,"02_inputs")
    return cfg,dict(panel=path,variants=required_file(data,"raw/"+file),
                    index=required_file(data,"raw/"+index),samples=required_file(data,"samples.tsv"))


def study(root,name):
    base,path,cfg=read(root,"studies",name)
    check_fields(cfg,dict(study_id=identifier,panel_id=identifier,reference_id=identifier,
                          multi_min_observed=lambda x:x is None or positive(x),
                          phenotypes=dict(file=relative_name,worksheet=lambda x:x is None or text(x),
                                          header_row=positive,id_column=text)),str(path))
    src=cfg["phenotypes"]
    file=src["file"]
    if not file.lower().endswith((".xlsx",".tsv",".csv")) or file.lower().endswith(".xlsx")!=(src["worksheet"] is not None):
        raise ValueError("Excel 必须明确工作表，TSV/CSV 的 worksheet 必须为 null")
    data=inside(base,"02_inputs")
    return cfg,dict(study=path,observations=required_file(data,"raw/"+file),
                    traits=required_file(data,"traits.tsv"))


def sample_id(value):
    if not text(value) or any(c.isspace() for c in value) or value.startswith(('"',"“")) or value.endswith(('"',"”")):
        raise ValueError(f"样本编号应为无空格的明确文本 {value!r}")
    return value
