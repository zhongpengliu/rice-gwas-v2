"""单节点并行执行原 07H 的 06 命中核验。每份统计文件仅由一个进程读取。
所有核验成功、原始身份回传后，主进程才进入 LD 复核。子进程不写业务表。
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
from robust_sources import verify_hits


def initialize(panel,info,hits):
    global source
    source=panel,info,hits


def verify_file(item):
    trait,step=item
    panel,info,hits=source
    verify_hits(panel,trait,{step:info[step]},hits)
    # stats 再核对同一路径的文件身份。Study.read 已缓存计算过的内容标识。
    path=panel.stats(step,trait,"discovery" if step=="06D" else "")
    task=panel.task
    return path,task.original[path],task.verified[path]


def verify_all(d,info,hits):
    pending=[(t,s) for t in d.traits for s in info if info[s][t]["Status"]=="OK"]
    workers=min(d.task.jobs,len(pending))
    if workers<2:
        for t in d.traits:
            verify_hits(d,t,info,hits)
        return workers,len(pending)
    # 05F 先在主进程校验一次，进程启动时复制只读缓存。避免每个工作进程分别扫描 05F。
    for s in ("06H","06I"):
        if s in info and any(r["Status"]=="OK" for r in info[s].values()):
            d.hd_keys(s)
    count=0
    print(f"07H verification start: {len(pending)} files, {workers} processes",flush=True)
    with ProcessPoolExecutor(workers,mp_context=multiprocessing.get_context("spawn"),
                             initializer=initialize,initargs=(d,info,hits)) as pool:
        tasks={pool.submit(verify_file,item):item for item in pending}
        for future in as_completed(tasks):
            t,s=tasks[future]
            try:
                path,identity,digest=future.result()
            except Exception as error:
                for pending_job in tasks:
                    pending_job.cancel()
                raise RuntimeError(f"07H 原始统计核验失败 {t} {s}: {error}") from error
            # 回传读前的身份和实际校验结果。再次 track 后，Study.save 还会在发布时复查。
            d.task.track(path)
            if d.task.original[path]!=identity or d.task.verified.setdefault(path,digest)!=digest:
                raise ValueError(f"07H 并行核验时输入变化 {path}")
            count+=1
            if count%workers==0 or count==len(tasks):
                print(f"07H verified files: {count}/{len(tasks)}",flush=True)
    if count!=len(pending):
        raise ValueError("07H 正式扫描文件核验未闭合")
    return workers,count
