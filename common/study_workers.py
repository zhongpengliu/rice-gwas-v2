"""单节点按独立输入并行，保留 Study 的文件身份和错误传递。只在 Linux 的单线程入口使用。
父进程按输入次序接收小型结果。工作进程只在本批独立目录工作，不签发 inputs.tsv。
"""
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
import sys


def _start(task, function):
    # Linux fork 只读共享已校验面板和内存映射，避免给每个进程重复复制 BED。
    global state
    state=task,function


def _one(item):
    task,function=state
    before=set(task.original)
    prior=set(task.verified)
    result=function(item)
    tracked={p:task.original[p] for p in task.original.keys()-before}
    verified={p:task.verified[p] for p in task.verified.keys()-prior}
    return result,tracked,verified


def ordered(task,function,items):
    """一个任务一份输入。异常或身份改变时立即中止交付，不能静默跳过性状。"""
    items=list(items)
    n=min(task.jobs,len(items))
    if n<2:
        return list(map(function,items))
    if sys.platform!="linux":
        raise RuntimeError("多进程执行需要集群 Linux 环境，其他环境请使用单进程")
    print(f"{task.out.name} {function.__name__}: {n} workers / {len(items)} inputs",flush=True)
    results=[]
    with ProcessPoolExecutor(n,mp_context=multiprocessing.get_context("fork"),
                             initializer=_start,initargs=(task,function)) as pool:
        for result,tracked,verified in pool.map(_one,items):
            for p,value in tracked.items():
                task.track(p)
                if task.original[p]!=value:
                    raise ValueError(f"并行时输入身份改变 {p}")
            for p,value in verified.items():
                if task.verified.setdefault(p,value)!=value:
                    raise ValueError(f"并行时输入内容改变 {p}")
            results.append(result)
            print(f"{task.out.name} {function.__name__}: {len(results)}/{len(items)}",flush=True)
    return results
