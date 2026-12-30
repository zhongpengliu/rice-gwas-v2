"""05B 用 05A 的剪枝面板计算 PCA。输出所有可用主成分，不按表型选择列。"""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from common.files import save
from common.population import figure, save_figure, stage


def read_pcs(prefix,ids,count):
    eig = np.loadtxt(prefix.with_suffix(".eigenval"),ndmin=1)
    lines = [line.split() for line in prefix.with_suffix(".eigenvec").read_text().splitlines()]
    if (eig.shape!=(count,) or not np.isfinite(eig).all() or np.any(np.diff(eig)>0)
            or [r[:2] for r in lines]!=[[s,s] for s in ids] or any(len(r)!=count+2 for r in lines)):
        raise ValueError("PCA 的特征值、样本编号、行序或列数异常")
    vectors = np.array([row[2:] for row in lines],dtype=float)
    if not np.isfinite(vectors).all():
        raise ValueError("PCA 结果中出现非有限值")
    # 仅保留可识别方向。PLINK 文本约有六位有效数字，正交检查允许舍入误差。
    rank = int(np.sum(eig>max(eig[0]*1e-10,0)))
    pcs = vectors[:,:rank]
    if not rank or np.max(np.abs(pcs.T@pcs-np.eye(rank)))>1e-4:
        raise ValueError("没有正特征值或主成分不正交")
    design = np.column_stack([np.ones(len(ids)),pcs])
    if np.linalg.matrix_rank(design)!=rank+1:
        raise ValueError("主成分与截距不满秩")
    return eig[:rank],pcs


def spectrum(prefix, ids, eig, pcs):
    """按全部特征值核对分母，不把前十个方向重新归一化。"""
    n = len(ids)
    labels = [line.split() for line in prefix.with_suffix(".rel.id").read_text().splitlines()]
    if labels != [[s,s] for s in ids]:
        raise ValueError("PCA 关系矩阵行序与 03E 不同")
    matrix = np.fromfile(prefix.with_suffix(".rel.bin"), dtype="<f8").reshape(n,n)
    if not np.isfinite(matrix).all() or not np.allclose(matrix,matrix.T,rtol=0,atol=1e-10):
        raise ValueError("PCA 关系矩阵不对称或有非有限值")
    values = np.linalg.eigvalsh(matrix)[::-1]
    residual = np.linalg.norm(matrix@pcs-pcs*eig,axis=0)
    if (not np.allclose(values[:len(eig)],eig,rtol=1e-5,atol=1e-8)
            or np.any(residual>1e-4*np.maximum(1,eig))):
        raise ValueError("PCA 特征值或方向与同次计算的关系矩阵不符")
    # 成对缺失归一化可能造成实质负特征值，此时只描述正谱占比。
    status = "NON_PSD" if values[-1] < -1e-8*max(1,values[0]) else "OK"
    share = values[:len(eig)]/np.maximum(values,0).sum()
    return share,status,values[-1]


def draw(task,pcs,eig,m):
    fig = figure("Principal components",f"{task.owner}    /    {task.n:,} samples    /    {m:,} LD-pruned SNPs")
    axes = fig.subplots(2,2).flat
    groups = np.asarray(task.groups)
    labels = sorted(set(groups))
    palette = ["#056654","#C5752D","#486AA5","#844D79","#70A03E","#CC565F","#579BA1","#9F8B5D"]
    for i,(a,b) in enumerate([(0,1),(0,2),(1,2)]):
        ax = axes[i]
        if b>=len(eig):
            ax.text(.5,.5,f"PC{b+1} unavailable",ha="center",transform=ax.transAxes)
            ax.set_axis_off()
            continue
        for j,group in enumerate(labels):
            keep = groups==group
            color = palette[j%len(palette)] if group or len(labels)==1 else "#8E9995"
            ax.scatter(pcs[keep,a],pcs[keep,b],s=15,color=color,alpha=.75,linewidths=0,
                       label=task.plot_name(group) or ("All" if len(labels)==1 else "Unknown"))
        ax.set_xlabel(f"PC{a+1}")
        ax.set_ylabel(f"PC{b+1}")
        ax.grid(color="#E4ECE8",linewidth=.6)
    if len(labels)<=8 and len(eig)>1:
        axes[0].legend(loc="best",frameon=True,fontsize=8,ncol=2 if len(labels)>4 else 1)
    # 分母不是前几个特征值之和。直接展示特征值，不伪造总变异百分比。
    components = np.arange(1,len(eig)+1)
    axes[3].plot(components,eig,"o-",color="#0F745B",ms=5)
    axes[3].set_xticks(components[::max(1,len(eig)//10)])
    axes[3].set_ylim(bottom=0)
    axes[3].set(xlabel="Component",ylabel="Eigenvalue")
    axes[3].grid(axis="y",color="#E4ECE8",linewidth=.6)
    fig.subplots_adjust(top=.818,bottom=.105,left=.105,right=.965,wspace=.31,hspace=.39)
    save_figure(fig,task.out/"PCA.pdf")


def run(task):
    prefix,m = task.prefix(pruned=True)
    requested = task.cfg["components"]
    count = min(requested,task.n-1,m)
    if count<1:
        raise ValueError("独立材料或剪枝位点不足")
    with TemporaryDirectory(dir=task.out) as tmp:
        task.plink(prefix,["--make-rel","square","bin","--pca",count],Path(tmp),"pcs",env="genotype")
        eig,pcs = read_pcs(Path(tmp)/"pcs",task.ids,count)
        share,status,minimum = spectrum(Path(tmp)/"pcs",task.ids,eig,pcs)
    k = len(eig)
    save(task.out/"pcs.tsv",["Sample_ID",*[f"PC{i+1}" for i in range(k)]],
         ([s,*v] for s,v in zip(task.ids,pcs,strict=True)))
    save(task.out/"eigenvalues.tsv","Component Eigenvalue Variance_Ratio Positive_Eigenvalue_Share Status",
         ([f"PC{i+1}",v,share[i] if status=="OK" else "NA",share[i],status] for i,v in enumerate(eig)))
    draw(task,pcs,eig,m)
    msg = f"genotype PLINK 1.90b4.6。{task.n:,} 份材料，剪枝后 {m:,} 个 SNP。计划最多 {requested} 个主成分，实际交付 {k} 个。"
    if k<requested:
        msg += " 样本数、标记数或有效秩限制了可用主成分数。"
    msg += "\n\n样本顺序与 03E 相同。主成分正交，加入截距后满秩。已知亚群仅用于着色。"
    msg += f"\n\n关系矩阵最小特征值 {minimum:.5g}。"
    if status=="OK":
        msg += " 方差解释率按全部特征值计算，忽略舍入级负值。"
    else:
        msg += " NON_PSD，成对有效位点不同可能使矩阵非半正定。方差解释率记为 NA，另列正特征值占比。"
    task.save(msg,pcs=task.out/"pcs.tsv",eigenvalues=task.out/"eigenvalues.tsv",plot=task.out/"PCA.pdf")


if __name__=="__main__":
    run(stage("05B"))
