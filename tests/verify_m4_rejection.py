"""对合成结果的内存副本制造反例。只读已交付目录，原始清单及项目结果均不改动。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from copy import deepcopy
from unittest.mock import patch
import sys

BASE=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(BASE),str(BASE/"tests")]
from common import batches
from common.files import records
from common.settings import load_yaml


def verify(root):
    cfg=load_yaml(root/"merged.yaml")
    assert (root/"truth.npy").is_file() and str(root)==cfg["data_root"]
    sources=cfg["post_gwas"]["correction"]["source_runs"]
    def merge():
        return batches.read_batches(root,cfg["study"],sources)
    first,second=merge()
    print("PASS original synthetic sources accepted",flush=True)
    def reject(reason,word):
        try:
            merge()
        except ValueError as e:
            assert word in str(e),(reason,str(e))
            print("PASS",reason,str(e)[:100],flush=True)
        else:
            raise AssertionError(reason)

    def perturb(filename,reason,change,word):
        def altered(path):
            rows=list(records(path))
            if path.name==filename and path.parent==first.paths[path.parent.name[:3]].parent:
                change(rows)
            return rows
        with patch.object(batches,"records",altered):
            reject(reason,word)
    table="haplotype_contrasts.tsv"
    perturb(table,"omitted candidate",lambda r:r.pop(),"逐条相符")
    perturb(table,"unexpected candidate",lambda r:r.append(dict(r[0],Gene_ID="extra")),"逐条相符")
    perturb(table,"duplicate candidate",lambda r:r.append(r[0]),"重复")
    perturb(table,"non-estimable with P",lambda r:r[0].update(Haplotype_Test_Status="INSUFFICIENT_DATA"),"主检验")
    perturb(table,"unavailable P under OK",lambda r:r[0].update(QK_Net_Contrast_P="NA"),"主检验")
    perturb("top_candidates.tsv","same count, different key",lambda r:r[0].update(Gene_ID="wrong"),"入选标记")
    perturb("plan.tsv","wrong planned denominator",lambda r:r[0].update(Family_N="777"),"分母")
    perturb("summary.tsv","missing zero-candidate trait in 07A",lambda r:r.pop(),"覆盖")
    for step,field,value in [("07D","ricepilaf",False),("07F","site_max_het",.05),
                             ("07E","top_n",4),("06A","pcs",3)]:
        # 在已装载的上下文中一次只变动一个定义。检验与全批配置无关。
        altered=deepcopy(second)
        assert altered.rules[step][field]!=value
        altered.rules[step][field]=value
        with patch.object(batches,"Batch",side_effect=[first,altered]):
            reject("incompatible "+step+"."+field,"规则不一致")
    for step in ("03E","04D","02E"):
        altered=deepcopy(second)
        altered.paths[step]=Path("different")/step/"inputs.tsv"
        with patch.object(batches,"Batch",side_effect=[first,altered]):
            reject("different "+step+" origin","规则不一致")
    alt=deepcopy(second)
    alt.rules["07B"]["extensions"].append("06P")
    with patch.object(batches,"Batch",side_effect=[first,alt]):
        reject("different BPEA branch","规则不一致")
    # 模拟相同文件名与字节数、实际内容已变化的交接，绝不改写输入文件。
    with TemporaryDirectory() as tmp:
        p=Path(tmp)/"x.tsv"
        original=(first.paths["07F"].parent/table).read_bytes()
        p.write_bytes(original[:-1]+b"?")
        previous=batches.required_file
        def substituted(root,name):
            return p if name==first.tables["07F"]["contrasts"]["Path"] else previous(root,name)
        with patch.object(batches,"required_file",substituted):
            try:
                first.get("07F","contrasts")
            except ValueError as e:
                assert "交付不符" in str(e)
                print("PASS equal-length substitution blocked")
            else:
                raise AssertionError("equal-length content change")
    assert len(merge())==2
    print("PASS unchanged sources still accepted")


if __name__=="__main__":
    verify(Path(sys.argv[1]).resolve())
