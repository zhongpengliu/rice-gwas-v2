"use strict";
const byId=id=>document.getElementById(id);
const data=JSON.parse(byId("payload").textContent);
const meta=data.meta;
const traits=data.traits;
const format=x=>Number(x).toLocaleString("en-US");
const sci=x=>Number(x).toExponential(3);
const present=x=>x!=null&&x!==""&&x!=="NA";
const num=(x,n=3)=>present(x)?Number(x).toFixed(n):"—";
const readable=x=>present(x)?String(x):"—";
const meaning={OK:"通过",NOT_REQUESTED:"未纳入",NOT_TESTED:"未检验",NONCONVERGED:"未收敛",
 NOT_CONVERGED:"未收敛",UNVERIFIED:"未确认",CONVERGED:"已收敛",INVALID_STAT:"数值无效",
 NO_INDEPENDENT_MARKER:"无独立位点",TOO_FEW_MARKERS:"标记不足",STUDY:"研究内",TRAIT:"单性状",
 EXPLORATORY_BH:"探索性 BH",STRICT:"严格",NONE:"未见支持",NOT_SELECTED:"未选择",HOLD:"暂缓",RUN:"纳入",
 SUBSPECIES:"亚种",Subspecies:"已登记群体",Ancestry:"推断祖源",UNAVAILABLE:"不可用",UNASSIGNED:"未分组",
 NO_PAIRS:"无合格位点对",ZERO:"真实零分",SCORED:"有分数",NO_REFERENCE_GENES:"区间内无基因",
 SINGLE:"单环境",BLUP:"多环境 BLUP",PRECOMPUTED:"既有估计",PRIMARY:"主分析",SENSITIVITY:"敏感性分析"};
const label=x=>Object.hasOwn(meaning,x)?meaning[x]:readable(x);
function add(parent,tag,text,cls){
 const node=document.createElement(tag);
 if(text!==undefined)node.textContent=text;
 if(cls)node.className=cls;
 parent.appendChild(node);
 return node;
}
function table(parent,cols,rows,empty){
 parent.replaceChildren();
 if(!rows.length){add(parent,"div",empty||"本批没有对应记录。","empty");return;}
 const t=add(parent,"table");
 const header=add(add(t,"thead"),"tr");
 for(const c of cols)add(header,"th",c).scope="col";
 const body=add(t,"tbody");
 for(const row of rows){
   const tr=add(body,"tr");
   for(const value of row)add(tr,"td",readable(value),value==="研究内"?"accent":"");
 }
}
function expandable(parent,title,columns,rows,empty){
 const group=add(parent,"details");
 add(group,"summary",title+"　"+format(rows.length));
 table(add(group,"div",undefined,"table"),columns,rows,empty);
}
function download(url,file){
 const a=document.createElement("a");
 a.href=url;a.download=file;document.body.appendChild(a);a.click();a.remove();
}
function saveText(text,name){
 const url=URL.createObjectURL(new Blob(["\uFEFF",text],{type:"text/plain;charset=utf-8"}));
 download(url,name);
 setTimeout(()=>URL.revokeObjectURL(url),1000);
}
const current=()=>traits[Number(byId("traits").value)];
const forTrait=rows=>rows.filter(r=>r.Trait_ID===current().id);
byId("version").textContent="v"+meta.version;
byId("scope").textContent=label(meta.role)+"　/　"+meta.batch;
byId("title").textContent=meta.study+" · 水稻关联分析";
document.title=byId("title").textContent;
byId("context").textContent="面板 "+meta.panel+"　·　参考 "+meta.reference+"　·　GEMMA LMM　·　"+meta.pcs+" PC";
byId("simulation").hidden=!meta.simulation;
const total=k=>traits.reduce((sum,t)=>sum+Number(t.summary[k]),0);
for(const [title,x] of [["面板材料",meta.n],["主面板 SNP",meta.markers],["本批性状",traits.length],
 ["关联区间",total("Regions")],["通过研究内校正的位点记录",total("Study_Hits")]]){
 const card=add(byId("overview"),"div",undefined,"stat");
 add(card,"span",title);add(card,"strong",format(x));
}
traits.forEach((t,i)=>{add(byId("traits"),"option",t.id+(t.plan.Name_CN?" · "+t.plan.Name_CN:"")).value=i;});
function showRegions(){
 const t=current(),q=byId("search").value.trim().toLowerCase();
 const hits=t.regions.filter(r=>[r.Region,r.Lead,r.Chrom_ID,r.LD_Cluster].join(" ").toLowerCase().includes(q));
 const rows=hits.map(r=>[r.Region,r.Chrom_ID+" · "+format(r.Start)+"–"+format(r.End),r.Lead,sci(r.P),
   num(r.Beta),label(r.Scope),r.LD_Cluster,num(r.Lead_PIP),label(r.Conditional),label(r.Interaction)]);
 table(byId("loci"),["区间","染色体 · 范围 (bp)","主位点","P 值","β (ALT)","校正范围","LD 簇","PIP","条件检验","互作"],
   rows,q?"没有匹配的区间或标记。":"没有位点达到单性状阈值，未生成关联区间。");
 byId("locusnote").textContent="显示 "+hits.length+" / "+t.regions.length+" 个区间。坐标为 1 起始闭区间。横线表示未提供或不可估计。条件检验列显示运行状态。";
}
function draw(){
 const t=current(),a=t.plan,s=t.summary;
 byId("traitname").textContent=t.id+(a.Name_CN?" · "+a.Name_CN:"");
 byId("info").replaceChildren();
 for(const [title,value] of [["方法",label(a.Method)],["单位",a.Unit],["有效材料",s.N],["有效检验",format(s.Valid)],
  ["模型过滤",format(s.Filtered)],["无效数值",format(s.Invalid)],["LD 簇",s.LD_Clusters]]){
    add(add(byId("info"),"span",title),"strong",value);
 }
 byId("plot").src="data:image/png;base64,"+t.image;
 ["man","qq"].forEach((key,i)=>{byId(key).src="data:image/png;base64,"+t.stats.mobile[i];});
 byId("studyLine").textContent="研究内阈值 "+sci(a.Study_Threshold);
 byId("traitLine").textContent="单性状阈值 "+sci(a.Trait_Threshold);
 byId("traitLine").hidden=a.Study_Threshold===a.Trait_Threshold;
 byId("displayed").textContent="图上 "+format(t.stats.displayed)+" / "+format(s.Valid)+" 个有效检验";
 byId("message").textContent="最小 P 值为 "+sci(t.stats.minimum)+"，标记 "+t.stats.peak+"。"+
    "单性状阈值下 "+format(s.Trait_Hits)+" 个位点，其中 "+format(s.Study_Hits)+" 个通过研究内校正。";
 byId("search").value="";showRegions();
 const extras=byId("extras");extras.replaceChildren();
 const details=t.detail;
 const models=forTrait(data.models);
 if(models.length)expandable(extras,"补充模型",["模型","面板","有效材料","输入标记","拟合","有效记录","无效记录"],
   models.map(r=>[r.Model,r.Panel,r.N,r.M,label(r.Fit),r.Valid,r.Invalid]));
 if(forTrait(data.support).length)expandable(extras,"相同主位点的补充检验",["区间","模型","主位点","P 值","状态","模型内阈值"],
   forTrait(data.support).map(r=>[r.Region,r.Model,r.Lead,present(r.P)?sci(r.P):"—",label(r.Status),sci(r.Threshold)]));
 if(details.conditional)expandable(extras,"条件检验",["区间","主位点","状态","有效检验","剩余研究内显著数","其他最小 P"],
   details.conditional.map(r=>[r.Region,r.Lead,label(r.Status),r.Valid,r.Status==="OK"?r.Study_Hits:"—",
     present(r.P_Best_Other)?sci(r.P_Best_Other):"—"]));
 if(details.windows)expandable(extras,"精细定位窗口",["窗口","起点","终点","使用标记","迭代","状态","可信集"],
   details.windows.map(r=>[r.Window,r.Start,r.End,r.Used,r.Iterations,label(r.Status),r.CS]));
 if(details.frequencies)expandable(extras,"主位点等位基因频率",["标记","群体","有效表型","有分型","ALT 计数","ALT 频率"],
   details.frequencies.map(r=>[r.Lead,r.Group||"全体",r.N_Observed,r.N_Called,r.ALT_Count,num(r.ALT_Frequency)]));
 if(details.contrasts)expandable(extras,"群体频率差",["标记","群体 A","群体 B","频率 A","频率 B","A − B"],
   details.contrasts.map(r=>[r.Lead,r.Group_A,r.Group_B,num(r.Freq_A),num(r.Freq_B),num(r.A_minus_B)]),
   "缺少可比较的群体或主位点。");
 if(details.overlap)expandable(extras,"区间基因与外部证据",["区间","基因","符号","RAP 编号","MAGMA 原始 P","RicePilaf","原始分数"],
   details.overlap.map(r=>[r.Region,r.Gene_ID,r.Symbol,r.RAP_ID,r.MAGMA_P,label(r.RicePilaf_Status),r.RicePilaf_Total]));
 const epi=forTrait(data.interactions);
 if(epi.length)expandable(extras,"互作校正",["拟合","配对分母","返回","Bonferroni","探索性 BH","集中度","警告"],
   epi.map(r=>[label(r.Fit),r.Pair_Family,r.Reported,r.Bonferroni,r.BH,num(r.Hub_Share),r.Hub_Warning]));
}
const groups=Object.entries(meta.groups).map(([a,b])=>label(a)+" "+format(b)).join("，");
add(byId("origin"),"p","校正范围包含 "+meta.family+" 个同角色性状，本批交付 "+traits.length+" 个。统计以性状为单位，跨性状合计未按位置去重。");
add(byId("origin"),"p","分组来源为 "+label(meta.group_source)+"。"+groups+"。祖源 K "+(meta.chosen_k||"未估计")+"。LD 统计"+(meta.ld.State==="OK"?"已完成":label(meta.ld.State))+"。");
add(byId("origin"),"p",meta.usage?"已登记 "+meta.usage.jobs+" 个作业，合计 "+num(meta.usage.hours,4)+" 分配核时。":"本批没有提供作业用量，不估算核时。");
for(const block of data.methods.split("\n\n"))add(byId("methodstext"),"p",block.replace(/^#+ /,""));
if(data.history.length)expandable(byId("history"),"历史同口径记录",["性状","状态","原角色","本次角色","原 N","本次 N","原显著数","本次显著数","原区间","本次区间"],data.history);
byId("stamp").textContent=meta.study+"　/　"+meta.batch+"　/　"+meta.version;
byId("traits").addEventListener("change",draw);
byId("search").addEventListener("input",showRegions);
byId("chart").onclick=()=>download(byId("plot").src,current().id+".png");
byId("methods").onclick=()=>saveText(data.methods,"methods.md");
byId("print").onclick=()=>window.print();
byId("export").onclick=()=>{
 const t=current();
 if(!t.regions.length)return;
 const header=Object.keys(t.regions[0]);
 const text=[header,...t.regions.map(r=>header.map(k=>r[k]))].map(row=>row.join("\t")).join("\n");
 saveText(text+"\n",t.id+"_regions.tsv");
};
byId("traits").addEventListener("change",()=>{byId("export").disabled=!current().regions.length;});
byId("export").disabled=!current().regions.length;
draw();
