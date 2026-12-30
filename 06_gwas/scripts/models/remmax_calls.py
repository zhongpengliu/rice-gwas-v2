"""06O 只对实测多态的位点做一次离散填补。输入与输出均为按位点排列的 ALT 剂量。"""
import numpy as np


def complete(calls, ids, keys, method, seed):
    if method not in ("frequency", "mode") or calls.shape != (len(keys), len(ids)):
        raise ValueError("分型维度或缺失处理策略错误")
    if not np.isin(calls, [-1, 0, 1, 2]).all():
        raise ValueError("仅支持二倍体 ALT 剂量，-1 表示缺失")
    result = calls.copy()
    order = np.argsort(ids)
    for j in np.flatnonzero((calls < 0).any(axis=1)):
        row = calls[j]
        counts = np.bincount(row[row >= 0], minlength=3)
        if np.count_nonzero(counts) < 2:
            raise ValueError("未先剔除全缺失或单态位点 " + keys[j])
        missing = order[row[order] < 0]
        if method == "frequency":
            # 与 GMAT 一样按实测三种基因型的比例抽样。每个位点单独播种，按 ID 顺序分配。
            rng = np.random.default_rng([seed, *keys[j].encode("utf-8")])
            result[j, missing] = rng.choice(3, size=len(missing), p=counts / counts.sum())
        else:
            result[j, missing] = counts.argmax()  # 众数并列取较小的 ALT 剂量
    return result
