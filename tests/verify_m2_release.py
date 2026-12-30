"""在模拟数据上核对两次独立执行的 06A–P 数值表与声明来源，验证预览边界。"""
import gzip
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import yaml

BASE = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(BASE),str(BASE/"tests")]
from common.association import STEPS,association_sections
from common.files import receive
from common.interfaces import model_parents
from common.settings import load_yaml
from common.plan import role_for
from native import launch


def tables(config):
    cfg = load_yaml(config)
    root = Path(cfg["data_root"])
    if not __debug__ or not (root/"truth.npy").is_file():
        raise ValueError("只核查带有模拟真值的项目")
    parameters = association_sections(cfg["gwas"],tuple(STEPS))
    output = {}
    for code in STEPS:
        name = code+"_"+cfg.get("runs",{}).get(code,cfg["run"])
        folder = root/"studies"/cfg["study"]/name
        items = receive(root,folder,cfg["study"])
        parents = model_parents(code,parameters[code])
        for parent,key in parents.items():
            run = cfg.get("runs",{}).get(parent,cfg["run"])
            assert items[key].parent.name==parent+"_"+run and items[key].name=="inputs.tsv",(code,key)
        assert {k for k in items if k.endswith("_table")}==set(parents.values()),code
        registered = {p for p in items.values() if folder in p.parents}
        assert not {p for p in folder.rglob("*.tsv*") if p.name!="inputs.tsv"}-registered,code
        output[code] = {p.relative_to(folder):p for p in registered
                        if p.name.endswith((".tsv",".tsv.gz"))}
        assert output[code],code
    return output


def data(path):
    return gzip.open(path,"rb").read() if path.suffix==".gz" else path.read_bytes()


def compare(first,second):
    left,right = tables(first),tables(second)
    for code,a in left.items():
        b = right[code]
        assert a.keys()==b.keys(),(code,a.keys()^b.keys())
        for name,path in a.items():
            assert path!=b[name] and data(path)==data(b[name]),(code,name)
        print("PASS",code,len(a),"tables",flush=True)
    print("PASS repeated files",sum(map(len,left.values())))


def boundaries(config):
    cfg = load_yaml(config)
    root = Path(cfg["data_root"])
    # 只比较目标与缺失上游，其他独立模拟研究可同时写入自己的新批次。
    def requested(v):
        paths = {}
        for step in ["02E",*STEPS]:
            owner = role_for(step)
            run = v.get("runs",{}).get(step,v["run"])
            folder = root/("references" if owner=="reference" else "studies")/v[owner]/(step+"_"+run)
            paths[folder] = (folder.stat().st_mtime_ns if folder.exists() else None)
        return paths
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"preview.yaml"
        def missing(target,step,command,updates=None,requested_step="06P"):
            v = load_yaml(config)
            v.setdefault("runs",{}).update({step:"unavailable",requested_step:"preview"})
            if updates:
                for name,opt in updates.items():
                    v["gwas"][name].update(opt)
            path.write_text(yaml.safe_dump(v,sort_keys=False))
            prior = requested(v)
            r = launch(path,target,"-n")
            assert prior==requested(v)
            log = r.stdout+r.stderr
            if r.returncode==0 or step+"_unavailable" not in log or command not in log:
                raise AssertionError(log[-1600:])
            print("PASS stopped",target,step,command)
        missing("gwas_bpea","02E","input_annotations")
        missing("gwas_bpea","06K","gwas_rmvp_mlm")
        missing("gwas","06K","gwas_rmvp_mlm",{"rmvp_mlm":{"enabled":False}})

        missing("gwas_farmcpu","06A","gwas_design",requested_step="06M")
        missing("gwas_farmcpu","05I","pop_rmvp_shared",{"farmcpu":{"genotype_source":"rmvp_shared"}},"06M")
        missing("gwas_remmax","05G","pop_sparse_panel",requested_step="06O")
        missing("gwas_remmax","06A","gwas_design",requested_step="06O")
        for target in ("gwas_farmcpu","gwas_remmax"):
            path.write_text(yaml.safe_dump(cfg,sort_keys=False))
            prior = requested(cfg)
            r = launch(path,target,"-n")
            assert r.returncode and "输出已经存在" in r.stdout+r.stderr and prior==requested(cfg)
            print("PASS protected",target)
        for key,value in (("imputation","mode"),("seed",77),("max_iter",1000)):
            v = load_yaml(config)
            v["gwas"]["remmax"][key] = value
            path.write_text(yaml.safe_dump(v,sort_keys=False))
            prior = requested(v)
            r = launch(path,"gwas","-n")
            if not r.returncode or "06O 参数已变化" not in r.stdout+r.stderr or prior!=requested(v):
                raise AssertionError((r.stdout+r.stderr)[-1600:])
            print("PASS changed option needs new run",key)



if __name__=="__main__":
    a,b = map(Path,sys.argv[1:])
    compare(a,b)
    boundaries(b)
