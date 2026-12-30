"""07I 离线报告。所有表格按 Trait_ID 筛选，标题与摘要始终标明整个交付批次。"""
from decimal import Decimal
from html import escape
from html.parser import HTMLParser
from urllib.parse import quote

from common.post import DELIVERY_FILES
from report_text import banner, coverage_text
from tables import EXCEL_NUMBER


STYLE="""
*{box-sizing:border-box}body{margin:0;background:#f5f8f7;color:#18384a;font:15px/1.6 -apple-system,BlinkMacSystemFont,"PingFang SC","Microsoft Yahei",sans-serif}
main,nav{max-width:1320px;width:92%;margin:auto}nav,header,.row{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
nav{padding:17px 0;font-size:13px}nav b{letter-spacing:2px}a{color:#00695e;text-decoration:none;font-weight:600}a:hover{text-decoration:underline}
nav a{margin-left:18px}header{background:#14394a;color:#fff;padding:30px 36px;border-radius:16px}
header p{margin:4px 0;color:#c5e0e3}h1,h2,h3{line-height:1.35;margin:0}h1{font-size:31px;letter-spacing:.5px;margin:8px 0}
header small{color:#94e4c4;letter-spacing:1px}h2{font-size:20px}h3{font-size:16px}p{margin:7px 0 14px}
strong{color:#00695e}header aside{padding-left:28px;border-left:1px solid #57828c}header aside b{font-size:26px;display:block}header aside span{font-size:13px;color:#c5e0e3}
section{background:white;border-radius:14px;padding:24px;margin:18px 0;border:1px solid #dfe7e5;min-width:0}
.stats{display:grid;grid-template-columns:repeat(5,1fr);gap:10px;margin:14px 0}
.stats article{background:white;border:1px solid #dfe7e5;border-radius:12px;padding:17px 20px}
.stats b{display:block;font-size:26px;line-height:1.3;color:#0b6a62}
small,.note,figcaption,footer{font-size:13px;color:#516979}
.pill{display:inline-block;font-size:12px;background:#e1f4ed;color:#066557;padding:3px 9px;border-radius:7px;font-weight:600}
.alert{color:#8f4517;background:#fff0e0}#warning{border-left:4px solid #b96a2b}
.scroll{overflow:auto;max-height:445px}table{border-collapse:collapse;width:100%;font-size:13px;white-space:nowrap;font-variant-numeric:tabular-nums}
td,th{padding:10px 13px;border-bottom:1px solid #edf0ef;text-align:left}th{color:#4a6670;background:#edf4f2;position:sticky;top:0;z-index:1}
tr:last-child td{border-bottom:none}tr:hover{background:#f2f8f6}select,button{font:inherit;font-size:14px;border:1px solid #a9c5c1;padding:6px 11px;border-radius:8px;background:white;color:#145249;max-width:100%}
button{cursor:pointer}button[aria-pressed=true]{background:#086961;color:white;border-color:#086961}
.grid,.downloads{display:grid;grid-template-columns:1fr 1fr;gap:14px}figure{margin:0;border:1px solid #e2eae9;border-radius:10px;overflow:hidden;min-width:0}
figure img{width:100%;height:auto;display:block}figcaption{border-top:1px solid #e2eae9;padding:11px 14px;display:flex;gap:10px;justify-content:space-between;align-items:center;flex-wrap:wrap}
figcaption span{max-width:100%;overflow-wrap:anywhere}figcaption a{margin-left:10px}
.tabs{margin:16px 0;display:flex;gap:7px;flex-wrap:wrap}
.downloads a{display:block;background:#f0f7f5;padding:13px 17px;border-radius:9px}footer{margin:12px 0 38px}summary{cursor:pointer;color:#086961;font-weight:bold}details{margin-top:12px}li{margin:5px 0}
[hidden]{display:none!important}section,header,p,li,footer{overflow-wrap:anywhere}section h2 span{font-size:13px;color:#087264;margin-right:9px;letter-spacing:1px}
@media(max-width:760px){.grid,.downloads{grid-template-columns:1fr}.stats{grid-template-columns:repeat(2,1fr)}.stats article{padding:10px 15px}.stats article:last-child{grid-column:span 2}.stats b{font-size:22px}
section,header{padding:17px}h1{font-size:24px}header aside{border-left:0;padding:0}header aside b{font-size:21px}nav a{margin:0 11px 0 0}h2{font-size:18px}td,th{padding:8px 11px}}
.scroll{border:1px solid #e0e9e7;border-radius:8px;margin:12px 0 6px}
details{border-top:1px solid #e5ecea;padding-top:11px}section small{display:block;margin-top:9px}
.scroll td:first-child,.scroll th:first-child{position:sticky;left:0;background:#f5f9f8;color:#144956;font-weight:600}
.scroll th:first-child{z-index:2;background:#e3f0ed}.note{line-height:1.8}
[data-empty]{padding:12px;background:#f5f8f7;border-radius:7px;color:#5c717a;font-size:14px}
a:focus-visible,summary:focus-visible,button:focus-visible,select:focus-visible{outline:3px solid #db892f;outline-offset:3px}
.badges{display:flex;flex-wrap:wrap;gap:7px;margin:12px 0}.badges span{font-size:13px;border-radius:6px;border:1px solid #cce2dc;color:#165a54;padding:5px 10px}
[data-summary]{line-height:1.85}.accent{border-left:4px solid #137f70;padding-left:14px}
h2{margin-bottom:10px}.row h2{margin-bottom:0}section:target{scroll-margin-top:18px}
@media print{.tabs,select,nav{display:none}figure,tr{break-inside:avoid}.scroll{max-height:none;overflow:visible}td,th{white-space:normal;padding:3px;font-size:7pt;overflow-wrap:anywhere}table{table-layout:fixed}section{padding:8px}body{background:white}}
"""

SCRIPT="""
const pick=document.getElementById('trait'), btns=[...document.querySelectorAll('.tabs button')];
function filterReport(){
 const trait=pick.value;
 const cat=document.querySelector('.tabs [aria-pressed=true]').dataset.cat;
 let n=0;
 document.querySelectorAll('[data-traits]').forEach(e=>{
   const ids=e.dataset.traits.split(' ');
   const show=(!trait||!e.dataset.traits||ids.includes(trait))&&(!e.dataset.cat||!cat||e.dataset.cat===cat);
   e.hidden=!show;
   if(show&&e.tagName==='FIGURE') n++;
 });
 document.getElementById('empty').hidden=n!==0;
 document.querySelectorAll('tbody').forEach(b=>{
   const wrap=b.closest('.scroll');
   const any=[...b.rows].some(r=>!r.hidden);
   wrap.hidden=!any;
   wrap.nextElementSibling.hidden=any;
 });

}
pick.addEventListener('change',filterReport);
btns.forEach(b=>b.onclick=()=>{btns.forEach(v=>v.setAttribute('aria-pressed',String(b===v)));filterReport()});
filterReport();
"""


def html(v):
    return escape(str(v),quote=True)


def shown(value):
    raw=str(value)
    if EXCEL_NUMBER.fullmatch(raw) and ("." in raw or "e" in raw.lower()) and len(raw)>9:
        return '<span title="'+html(raw)+'">'+html(f"{Decimal(raw):.4g}")+'</span>'
    return html(raw)


def table(name,rows,labels,empty="所选范围无记录。"):
    cells="".join('<th scope="col">'+html(x)+"</th>" for x in labels.values())
    body=[]
    for r in rows:
        line="".join("<td>"+shown(r[k])+"</td>" for k in labels)
        body.append('<tr data-traits="'+html(r["Trait_ID"])+'">'+line+"</tr>")
    return (f'<div class="scroll"><table id="tab-{name}"><thead><tr>'+cells+'</tr></thead><tbody>'+
            ''.join(body)+'</tbody></table></div><p data-empty hidden>'+html(empty)+'</p>')


def gallery(d):
    names=["全部","表型与群体","关联分析","局部定位","候选基因","稳健性","育种参考"]
    buttons="".join(f'<button type="button" data-cat="{i or ""}" aria-pressed="{"true" if not i else "false"}">{s}</button>'
                    for i,s in enumerate(names))
    cards=[]
    for fig in d.plots:
        title=html(fig["title"])
        urls={ext:quote(p.relative_to(d.out).as_posix()) for ext,p in fig["files"].items()}
        links="".join(f'<a href="{url}">{ext.upper()}</a>' for ext,url in urls.items())
        img=(f'<a href="{urls["png"]}"><img loading="lazy" alt="{title}" src="{urls["png"]}"></a>' if "png" in urls else "")
        cards.append(f'<figure data-cat="{fig["category"]}" data-traits="{html(" ".join(fig["traits"]))}">'+img+
                     f'<figcaption><span>{title}</span><span>{links}</span></figcaption></figure>')
    return '<div class="tabs">'+buttons+'</div><p id="empty" class="note" hidden>该条件下没有可展示的图件。</p><div class="grid">'+''.join(cards)+'</div>'


def report_tables(d):
    """字段名用于核对原值，网页列头用于阅读。"""
    model=dict(Trait_ID="性状",Step="设置",Analysis="模型或分支",Layer="角色",N="有效 N",Status="状态",
               Hit_N="命中",Valid="有效检验",Not_In_Panel="未上面板",Comparable="可比主峰",Reproduced="复现主峰")
    multi=dict(Trait_ID="性状",Step="设置",Variant_ID="变异",N="有效 N",P="P",LOD="LOD",
               Comparison_Status="比较状态",Unique_Hit="独有",Expected_N="应比较",Comparable_N="可比",
               Other_Hit_N="其他命中",Limitation_Reasons="限制原因",GT_QC="分型质控",Region_ID="区间",
               Evidence_Tier="等级",Other_Regional_Models="同区其他设置",LD_Status="直接 LD 状态",
               Direct_LD_Models="直接 LD 支持",LD_Comparable_N="可比较配对")
    primary=dict(Trait_ID="性状",Variant_ID="变异",N="有效 N",P="GEMMA P",Scope="显著范围",Lead_06C="06C 主峰",
                 GT_QC="分型质控",Region_ID="区间",Evidence_Tier="等级",Window_ID="定位窗",Fine_Status="定位状态",Destination="去向")
    reg=dict(Trait_ID="性状",Region_ID="区间",CHR="染色体",Start="起点 bp",End="终点 bp",Rep_SNP="代表 SNP",
             Rep_Priority="代表档位",A1="区域 A1",A2="区域 A2",B="区域 B",Linked_A1="直接 A1",Linked_A2="直接 A2",
             Linked_B="直接 B",QC_Flag="质控",Regional_Tier="初评",Evidence_Tier="终评",Tier_Reason="判定依据",
             SameChr_LD_Cluster="LD 簇",InterChr_LD_Status="跨染色体",Candidates="候选")
    return {
        "traits":(d.trait_rows,dict(Trait_ID="性状",Unit="单位",N="有效 N",Valid="有效检验",Trait_Hits="性状内显著",
                Study_Hits="研究级显著",Primary_No_Window="未入窗",Consensus_Regions="区间",LD_Clusters="LD 簇",
                Windows="窗口",Candidates="候选",Formal_Available="可用正式设置",LOO_Settings="移除设置",
                Exploratory_Status="06N 状态",Coverage_Status="计划状态")),
        "models":(d.models+d.exploration,model),
        "primary":(d.primary,primary),
        "unmapped":(d.primary_out,primary),
        "regions":(d.region_evidence,reg),
        "single":(d.single_only,reg),
        "leads":(d.model_leads,dict(Trait_ID="性状",Region_ID="区间",Step="设置",Variant_ID="候选主峰",
                 Rep_Priority="档位",Direct_Count="直接支持",Exact_N="同位点提名",Candidate_Paired_N="共同实测数",
                 Candidate_Missing_LD="缺失配对与原因")),
        "robust":(d.robust,dict(Trait_ID="性状",Region_ID="区间",Original_Tier="原等级",Strict_Tier="严格 LD",
                 Observed_Tier="有表型子集",Observed_N="子集 N",Observed_Status="子集状态",Observed_Missing_LD="缺失配对",
                 LOO_Tested="有效移除",LOO_With_Hit="实际有命中",LOO_Changed="变级",Dependent_Models="影响等级的设置")),
        "omissions":(d.leave,dict(Trait_ID="性状",Region_ID="区间",Model="移除设置",Lead="主峰",Panel_Paired_N="全体共同 N",
                 Observed_Paired_N="子集共同 N",Panel_r2="全体 r²",Observed_r2="子集 r²",Without_Tier="移除后",
                 Without_Reason="判定原因",Changed="变级",Status="状态")),
        "coverage":(d.multi_summary,dict(Trait_ID="性状",Step="设置",Model="模型",Status="状态",Hit_N="命中",
                   SHARED="共享",UNIQUE_CONFIRMED="确认独有",PANEL_LIMITED="面板受限",QC_LIMITED="位点受限",
                   MODEL_UNAVAILABLE="设置不可用",MIXED_LIMITATION="混合受限",Panel_Full="面板受限且全量过线",
                   Outside="区间外",No_Comparable_LD="无可比配对")),
        "unique":(d.unique,multi),
        "limited":(d.panel_limited,multi),
        "explore":(d.exploratory_hits,multi),
        "genes":(d.candidate_depth,dict(Trait_ID="性状",Region_ID="区间",Gene_ID="基因",Rank="排序",Score="得分",
                Max_PIP="主窗 PIP",MAGMA_P="MAGMA P",Min_Functional_P="功能变异 P",RicePilaf_Rank="RicePilaf 排名",
                Haplotype_Test_Status="单倍型检验",Depth_Audit_Status="深度诊断",QK_Net_Contrast_P="原始 P",
                BH_Trait="性状 q",BH_Batch="批次 q",BH_Planned="计划 q",Known_Gene_Overlap="已知重叠",Independent_Validation_Status="独立验证")),
        "checks":(d.checks,dict(Trait_ID="性状",Direction="方向",Loci="评分位点",N_Observed="有效材料",
                  CV5_Signed_R2="五折 R²",CV5_Status="复核状态",Ranking_Status="排名状态")),
        "interaction":(d.interactions,dict(Trait_ID="性状",Step="来源",Status="互作状态",Strict_Hits="严格命中",
                       BH_Hits="BH 命中",Note="提示")),
        "bpea":(d.bpea,dict(Trait_ID="性状",QTL_ID="边界编号",CHR="染色体",START="起点 bp",END="终点 bp",
                   Representative="代表",Source_Model="模型"))}


def webpage(d,notes):
    m=d.info
    scope="全计划" if m["Delivery_Scope"]=="FULL_STUDY_PLAN" else "本批子集"
    flag='<span class="pill alert">模拟数据 · 仅供流程验收</span>' if d.task.cfg["simulation"] else ""
    stats=[("面板材料",d.n),("全量 SNP",d.m),("GEMMA 显著记录",m["Primary_Hits"]),("Tier 1 / 2 区间",len(d.kept)),
           ("入选候选记录",len(d.candidates))]
    metrics="".join(f"<article><small>{k}</small><b>{v:,}</b></article>" for k,v in stats)
    trait_select="".join(f'<option value="{html(t)}">{html(t)}</option>' for t in d.traits)
    key=" · ".join(f"{code} {html(g) if g is not None else '未分组'}" for g,code in d.group_codes.items())
    titles=dict(integrated="综合证据表 · Excel",supplement="论文附表 S1–S6 · Excel",methods="中英文方法 · Markdown",
                supplementary="多位点命中全表 · TSV",report="运行概况与参数 · Markdown")
    links={**DELIVERY_FILES,"report":"report.md"}
    downloads="".join(f'<a href="{links[k]}">{label} ↗</a>' for k,label in titles.items())
    alerts="".join("<li>"+html(note)+"</li>" for note in notes)
    source={k:html(v) for k,v in m.items()}
    strict=d.settings["07H"]["strict_r2"]
    base=d.settings["07B"]["direct_r2"]
    first=d.plan[d.traits[0]]
    tables={name:table(name,rows,labels) for name,(rows,labels) in report_tables(d).items()}
    def group(name,label):
        return f'<details><summary>{label}</summary>{tables[name]}</details>'
    doc=f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{source['Study']} · 水稻 GWAS 研究报告</title><style>{STYLE}</style></head>
<body><nav><b>RICE GWAS　/　5.0</b><div><a href="#results">主检验</a><a href="#region">区间</a><a href="#additional">多位点</a><a href="#candidate">候选基因</a><a href="#figures">图件</a><a href="#files">下载</a></div></nav>
<main><header><div><small>07I　/　{source['Study']} · {source['Role']}　{flag}</small><h1>水稻全基因组关联研究</h1>
<p>来源批次 {source['Batch_ID']}　·　{source['Mode']} 评分　·　{source['Delivery_Scope']}　·　{source['Fusion_Rule']}</p></div>
<aside><span>{scope}展示的性状</span><b>{m['Delivery_Coverage']}</b><span>07G 校正覆盖 {m['Correction_Coverage']}　·　计划分母 {m['M_Planned']}</span></aside></header>
<div class="stats">{metrics}</div>
<section id="results"><div class="row"><h2><span>01</span>主检验与性状覆盖</h2><label>查看性状　<select id="trait"><option value="">本批全部</option>{trait_select}</select></label></div>
<p class="note">表格和图件随性状切换，页首和摘要始终统计整个交付批次。GEMMA 按 ALT 报告效应。M = {d.m:,}，T = {source['Traits_Planned']}，性状内 P ≤ {shown(first['Trait_Threshold'])}，研究级 P ≤ {shown(first['Study_Threshold'])}。完整精度见综合证据表。</p>
{tables['traits']}
{group('primary','全部主检验显著位点与去向')}{group('unmapped','主检验显著但未进入定位窗口')}
{group('models','按性状检查正式设置与探索设置')}
<details><summary>数据来源与分母</summary><p>面板 {source['Panel']}　·　06A {source['Source_06A']}　·　07B {source['Source_07B']}　·　07E {source['Source_07E']}　·　07F {source['Source_07F']}　·　07G {source['Source_07G']}　·　07H {source['Source_07H']}</p>
<p>分组 {source['Group_Source']}　·　{key}</p><p>本批性状 {source['Traits']}</p>
<p data-summary>{html(coverage_text(d))}</p></details></section>
<section id="region"><h2><span>02</span>区间证据与固定区间复核</h2>
<div class="badges"><span>{m['Region_Count']} 个区间</span><span>{m['LD_Clusters']} 个 LD 簇</span><span>{m['Windows']} 个窗口</span><span>{m['Strict_Single_Only']} 个仅单位点一致</span></div>
<p class="note">正式设置 {source['Formal_Models']}。区域支持和代表直接支持单列。原始 r² ≥ {base}，严格复核 r² ≥ {strict}。移除时保留原代表。可比记录包含本区没有命中的可用设置。</p>
{tables['regions']}{group('single','仅靠严格单位点一致进入 Tier 1')}{group('leads','代表候选档位、共同实测人数和缺失 LD 原因')}
{tables['robust']}{group('omissions','逐一移除的支持与变级原因')}
{group('interaction','REMMAX 互作证据（独立记录）')}{group('bpea','BPEA 辅助定界（不计票）')}</section>
<section id="additional"><div class="row"><h2><span>03</span>多位点命中与比较范围</h2><a href="supplementary_hits.tsv" download>完整 TSV ↓</a></div>
<p class="note">原表共 {m['Supplementary_Rows']} 条。同一变异有正式对照命中即为共享。只有所有对照均可比且未命中，才能确认独有。
面板未覆盖、检验受限和不可用模型分开记录。区域重叠或高 LD 不能替代同位点命中。</p>
{tables['coverage']}
{group('unique','确认独有的同位点命中')}{group('limited','仅受面板限制且达到全量线，另列区域与直接 LD 支持')}
{group('explore','06N BLUPmrMLM 全部探索命中，含区间外记录')}
<small>06N 以最终 LOD ≥ 3 记录，不参与建区、选代表、分级或移除。未交付可比配对时没有排除 LD 支持的依据。</small></section>
<section id="candidate"><h2><span>04</span>候选基因与单倍型检验</h2>
<p class="note">07G 批次分母 {m['M_Batch']}，计划分母 {m['M_Planned']}，本批可估计 {m['Estimable']} 条。按实际入选记录计数，区间可少选或零入选。NA 表示缺少可估计结果或未完成计划校正。</p>{tables['genes']}
<p class="note accent">独立验证状态 {source['Independent_Status']}。已知基因重叠不代表独立验证。Tier 表达验证优先级，不是已校准的错误发现率。</p></section>
<section id="figures"><h2><span>05</span>研究图件</h2><p class="note">分组图例　{key}。跨性状图仅涉及本批。点击图片查看原图。</p>{gallery(d)}</section>
<section><h2><span>06</span>材料评价</h2><p class="note">五折复核保留负 R²。仅方向已确认且具备评分条件的性状进入附表 S6。</p>{tables['checks']}</section>
<section id="warning"><h2><span>07</span>注意事项</h2><ul>{alerts}</ul></section>
<section id="files"><h2><span>08</span>研究文件</h2><p class="note">{html(banner(d))}</p><div class="downloads">{downloads}</div></section>
<footer>离线报告　·　请完整保留 07I 目录，以便浏览图件和下载附表。</footer></main>
<script>{SCRIPT}</script></body></html>"""
    with (d.out/"index.html").open("x") as f:
        print(doc,file=f)


class EvidencePage(HTMLParser):
    """回读实际页面。为保留精度，短显示值使用对应单元格的完整 title 值。"""
    def __init__(self):
        super().__init__()
        self.tables={}
        self.links=set()
        self.current=None
        self.value=None
        self.exact=None

    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag=="a":
            self.links.add(a["href"])
        if tag=="table":
            self.current=a["id"]
            if self.current in self.tables:
                raise ValueError("报告重复表格 "+self.current)
            self.tables[self.current]=[]
        if tag=="tr" and "data-traits" in a:
            self.tables[self.current].append([a["data-traits"]])
        if tag=="td":
            self.value=""
            self.exact=None
        if tag=="span" and self.value is not None:
            self.exact=a.get("title")

    def handle_data(self,data):
        if self.value is not None:
            self.value+=data

    def handle_endtag(self,tag):
        if tag=="td":
            self.tables[self.current][-1].append(self.exact if self.exact is not None else self.value)
            self.value=None


def check_publication(d,report):
    doc=(d.out/"index.html").read_text()
    methods=(d.out/DELIVERY_FILES["methods"]).read_text()
    for line in (banner(d),coverage_text(d)):
        if line not in report or line not in methods or html(line) not in doc:
            raise ValueError("首页、方法与交付摘要口径不同")
    page=EvidencePage()
    page.feed(doc)
    page.close()
    required=set(DELIVERY_FILES.values())-{"index.html"}
    if not (required|{"report.md"})<=page.links or any(not (d.out/file).is_file() for file in required):
        raise ValueError("07I 业务文件或下载入口不完整")
    for name,(rows,labels) in report_tables(d).items():
        actual=page.tables.pop("tab-"+name)
        if len(actual)!=len(rows):
            raise ValueError("网页表格行数不同 "+name)
        for row,values in zip(rows,actual,strict=True):
            if values!=[row["Trait_ID"],*[str(row[col]) for col in labels]]:
                raise ValueError(f"网页与原交付不同 {name} {row['Trait_ID']}")
    if page.tables:
        raise ValueError("报告出现未经核实的表格")
