"""07B 只读 07A 副本。核对页面与表格、有效数、阈值、图像及附加证据，不依赖研究工作目录。"""
from base64 import b64decode
from io import BytesIO
import json
import re
from PIL import Image
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.files import RELEASE,arguments,fresh,location,records,unique,save,finish,receive


def verify_image(data):
    with Image.open(BytesIO(data)) as image:
        if image.format!="PNG" or min(image.size)<350:
            raise ValueError("图像格式或尺寸不符合约定")
        image.verify()


def verify(files,study_id):
    html=files["html"].read_text()
    tags=re.findall(r'<script id="payload" type="application/json">(.*?)</script>',html,re.S)
    if (len(tags)!=1 or re.search(r'\s(?:src|href)\s*=\s*["\'](?:https?:)?//',html,re.I)
            or "default-src 'none'" not in html or "/*INTERACTIVE*/" in html or "/*STYLE*/" in html):
        raise ValueError("页面有外部引用或未完整生成")
    data=json.loads(tags[0])
    meta=data["meta"]
    if (meta["study"]!=study_id or meta["version"]!=RELEASE or data["methods"]!=files["methods"].read_text()
            or meta["simulation"]!=("模拟数据软件验收演示" in data["methods"])):
        raise ValueError("图册版本、研究或方法与文件不符")
    summary=unique(records(files["summary"]),"Trait_ID")
    plan=unique(records(files["plan"]),"Trait_ID")
    ids=[r["id"] for r in data["traits"]]
    if (not ids or ids!=list(summary) or ids!=[k for k in plan if plan[k]["Use"]=="RUN"] or
            len(plan)!=meta["family"] or sum(int(r["Markers"]) for r in records(files["sizes"]))!=meta["markers"]):
        raise ValueError("交付集合、计数或顺序不符")
    for key,name in (("models","models"),("support","support"),("interactions","interaction")):
        if data[key]!=list(records(files[name])):
            raise ValueError("补充结果未正确交付 "+key)
    if data["history"]!=([list(r.values()) for r in records(files["comparison"])] if "comparison" in files else []):
        raise ValueError("历史对照与页面不符")
    loci=list(records(files["loci"]))
    if {r["Trait_ID"] for r in loci}-set(ids):
        raise ValueError("有额外性状的区间")
    checks=[]
    for i,item in enumerate(data["traits"],1):
        tid=item["id"]
        row=summary[tid]
        label=f"T{i:03}"
        if item["summary"]!=row or item["plan"]!=plan[tid] or row["Report_Role"]!=meta["role"]:
            raise ValueError("性状角色或统计不符 "+tid)
        region=[r for r in loci if r["Trait_ID"]==tid]
        if (region!=item["regions"] or len(region)!=int(row["Regions"]) or
                sum(int(r["Hits"]) for r in region)!=int(row["Trait_Hits"]) or
                int(row["Scoped"])!=int(row["Filtered"])+int(row["Tested"]) or
                int(row["Tested"])!=int(row["Valid"])+int(row["Invalid"]) or
                int(row["Study_Hits"])>int(row["Trait_Hits"]) or
                abs(float(plan[tid]["Trait_Threshold"])/meta["family"]-float(plan[tid]["Study_Threshold"]))>1e-16):
            raise ValueError("区间或检验数量不符 "+tid)
        for key,rows in item["detail"].items():
            if rows!=list(records(files[label+"_"+key])):
                raise ValueError("区间明细不符 "+key)
        view=b64decode(item["image"],validate=True)
        verify_image(view)
        if view!=files[label+"_plot"].read_bytes():
            raise ValueError("网页与导出图件不符")
        if len(item["stats"]["mobile"])!=2:
            raise ValueError("缺少移动图")
        for encoded in item["stats"]["mobile"]:
            verify_image(b64decode(encoded,validate=True))
        checks.append([tid,row["N"],row["Valid"],row["Regions"],"PASS"])
    return checks


def run(root,study_id,run,report_run):
    out=fresh(location(root,"studies",study_id,"07B",run))
    source=location(root,"studies",study_id,"07A",report_run)
    files=receive(root,source,study_id)
    if any(not p.is_relative_to(source) for p in files.values()):
        raise ValueError("交付依赖外部文件")
    checks=verify(files,study_id)
    save(out/"checks.tsv","Trait_ID N Valid Regions Result",checks)
    finish(root,out,study_id,f"{len(checks)} 个性状的静态页面数据、表格、方法和嵌入图件一致。"
           "这是交付一致性检查，不能替代原始记录复核或独立生物学验证。",
           dict(checks=out/"checks.tsv",report_table=source/"inputs.tsv"))


if __name__=="__main__":
    p=arguments(__doc__,"study_id")
    p.add_argument("--report-run",required=True)
    run(**vars(p.parse_args()))
