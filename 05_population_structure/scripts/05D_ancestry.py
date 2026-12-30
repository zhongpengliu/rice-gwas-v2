"""05D 对剪枝面板逐个运行 K 和种子。原始 Q、P 和日志保留在各自的 models 目录。"""
from pathlib import Path
import re
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import figure, save_figure, run_tool, stage


def fit_result(folder,n,m,k):
    log = (folder/"run.log").read_text(errors="replace")
    if not re.search(r"^Converged in \d+ iterations",log,re.M):
        if re.search(r"maximum .*iterations|failed to converge|not converg|iteration limit|did not converge",log,re.I):
            return "NOT_CONVERGED",None,None
        raise ValueError(f"祖源计算日志不完整 {folder}")
    scores = re.findall(r"CV error \(K="+str(k)+r"\):\s*(\S+)",log)
    if len(scores)!=1:
        raise ValueError(f"缺少唯一的 K={k} 交叉验证结果 {folder}")
    cv = float(scores[0])
    if not np.isfinite(cv) or cv<0:
        return "INVALID_CV",None,None
    q = np.loadtxt(folder/f"pruned.{k}.Q",ndmin=2)
    p = np.loadtxt(folder/f"pruned.{k}.P",ndmin=2)
    if (q.shape!=(n,k) or p.shape!=(m,k)
            or any(not np.isfinite(z).all() or z.min()<0 or z.max()>1 for z in (q,p))
            or np.max(np.abs(q.sum(axis=1)-1))>k*1e-6):
        raise ValueError(f"祖源 Q/P 矩阵维度、比例或总和错误 {folder}")
    return "OK",cv,q


def match_components(reference,q):
    """不同种子的祖源编号可以互换。最小化 Q 列匹配后的平方差。"""
    _,order = linear_sum_assignment(-(reference.T@q))
    error = np.sqrt(np.mean((q[:,order]-reference)**2))
    return float(error),",".join(str(i+1) for i in order)


def summarize(fits):
    # 只在全部重复有效的 K 之间按平均 CV 选择。并列取较小 K。
    eligible = {}
    for k,items in fits.items():
        ok = [r for r in items if r["Status"]=="OK"]
        if len(ok)==len(items):
            eligible[k] = float(np.mean([r["CV"] for r in ok]))
        if ok:
            ref = min(ok,key=lambda r:(r["CV"],r["Seed"]))
            for r in ok:
                r["RMSE"],r["Permutation"] = match_components(ref["Q"],r["Q"])
                r["Reference_Seed"] = ref["Seed"]
    selected = min(eligible,key=lambda k:(eligible[k],k)) if eligible else None
    return selected,eligible


def group(q,minimum):
    if len(q)==1:
        return "K1"
    if q.max()<minimum or np.sum(q==q.max())!=1:
        return "MIXED"
    return f"Q{int(q.argmax())+1}"


def draw(task,fits,means,k,chosen):
    q = chosen["Q"]
    fig = figure("Genetic ancestry",f"{task.owner}    /    {task.n:,} samples    /    K = {k}    /    Seed {chosen['Seed']}")
    axes = fig.subplots(2,1,gridspec_kw={"height_ratios":[1.05,1]})
    ax,bar = axes
    for value,items in fits.items():
        for r in items:
            if r["CV"] is not None:
                ax.scatter(value,r["CV"],s=25,color="#9DBDB0")
    ax.plot(list(means),list(means.values()),"o-",color="#176D5A",markersize=4,label="Mean CV, complete K")
    ax.scatter(k,means[k],s=65,color="#D57D26",zorder=3,label="Selected K")
    ax.set(xlabel="Ancestry components (K)",ylabel="Cross-validation error",xticks=list(fits))
    ax.legend(loc="best",frameon=False)
    ax.grid(axis="y",color="#E4ECE8")
    order = np.lexsort((-q.max(axis=1),q.argmax(axis=1)))
    bottom = np.zeros(task.n)
    colors = ["#087864","#D8913F","#416E9B","#A35779","#95AD50","#844E2B","#7071A0","#5ABCC2","#C45948","#D0B057"]
    for j in range(k):
        vals = q[order,j]
        bar.bar(range(task.n),vals,width=1,bottom=bottom,color=colors[j%len(colors)],
                label="Q"+str(j+1),linewidth=0,rasterized=True)
        bottom+=vals
    bar.set(xlim=(-.5,task.n-.5),ylim=(0,1),xticks=[],ylabel="Ancestry proportion",
            xlabel="Individuals sorted by dominant component for display only")
    if k<=16:
        bar.legend(ncol=min(8,k),loc="upper center",bbox_to_anchor=(.5,-.13),frameon=False)
    fig.subplots_adjust(top=.82,bottom=.16,left=.10,right=.96,hspace=.42)
    save_figure(fig,task.out/"ancestry.pdf")


def run(task):
    prefix,m = task.prefix(pruned=True)
    cfg,out = task.cfg,task.out
    if cfg["k_max"]>=min(m,task.n) or cfg["cv"]>m*task.n:
        raise ValueError("祖源 K 或交叉验证折数与当前面板不匹配")
    fits,files = {},{}
    # 在本步 Slurm 配额内顺序运行各模型，单模型使用本步线程数，不再嵌套提交。
    for k in range(cfg["k_min"],cfg["k_max"]+1):
        fits[k] = []
        for seed in cfg["seeds"]:
            folder = out/"models"/f"K{k}"/f"seed{seed}"
            folder.mkdir(parents=True)
            print(f"ADMIXTURE K={k}, seed={seed}",flush=True)
            run_tool("genotype",["admixture",f"--cv={cfg['cv']}","-j"+str(task.jobs),
                                 "-s",seed,prefix.with_suffix(".bed"),k],folder,folder/"run.log")
            status,cv,q = fit_result(folder,task.n,m,k)
            fits[k].append(dict(K=k,Seed=seed,CV=cv,Status=status,Q=q))
            files[f"K{k}_{seed}_log"] = folder/"run.log"
            if status=="OK":
                for ext in ("Q","P"):
                    files[f"K{k}_{seed}_{ext}"] = folder/f"pruned.{k}.{ext}"
    selected,means = summarize(fits)
    rows = []
    for k,items in fits.items():
        for r in items:
            rows.append([k,r["Seed"],r["Status"],r["CV"] if r["CV"] is not None else "NA",
                         means.get(k,"NA"),r.get("Reference_Seed","NA"),r.get("Permutation","NA"),
                         r.get("RMSE","NA"),int(k==selected)])
    save(out/"cv.tsv","K Seed Status CV Mean_CV Reference_Seed Permutation RMSE Selected_K",rows)
    if selected is None:
        raise ValueError("没有全部重复均合格的 K，见 cv.tsv。未交付祖源结果")
    chosen = min(fits[selected],key=lambda r:(r["CV"],r["Seed"]))
    q = chosen["Q"]
    save(out/"ancestry.tsv",["Sample_ID","Subspecies","Ancestry","Max_Q",*[f"Q{i+1}" for i in range(selected)]],
         ([s,label,group(v,cfg["min_ancestry"]),v.max(),*v]
          for s,label,v in zip(task.ids,task.groups,q,strict=True)))
    draw(task,fits,means,selected,chosen)
    rms = max(r["RMSE"] for r in fits[selected])
    note = (f"{task.n:,} 份材料、{m:,} 个剪枝 SNP。按完整重复的平均 CV 选择 K={selected}，"
            f"均值 {means[selected]:.6g}。展示最低 CV 的种子 {chosen['Seed']}。")
    if len(cfg["seeds"])>1:
        note += f" 该 K 匹配成分后与展示重复的最大 RMSE 为 {rms:.5g}。"
    else:
        note += " 仅一个种子，未评估重复稳定性。"
    if selected in (min(means),max(means)):
        note += "\n\nBOUNDARY　最低 CV 位于有效范围边界，尚未确认内部最低点。"
    if len(means)<len(fits):
        note += "\n\nINCOMPLETE　缺少有效重复的 K 已隔离，搜索范围不完整，详见 cv.tsv。"
    note += "\n\nK 不代表真实自然群体数。原亚群与祖源分列保留，未重写标签或删除材料。"
    task.save(note,cv=out/"cv.tsv",ancestry=out/"ancestry.tsv",plot=out/"ancestry.pdf",**files)


if __name__=="__main__":
    run(stage("05D"))
