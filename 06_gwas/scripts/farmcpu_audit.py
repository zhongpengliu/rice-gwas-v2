"""06M。只解释原生 FarmCPU 无效行，不参与选点或拟合。"""
import re
import numpy as np

ITERATIONS = "Trait_ID Loop PCs Pseudo_QTNs Selected_Rows Variant_IDs Final_Scan Status"
DETAIL = ("Trait_ID Variant_ID N Loop Status Reason Matched_QTN Rank Columns Residual_SS "
          "Native_Beta Native_SE Native_P")
EXTRA = "Model_Collinear Internal_Floor Unexplained Loop_Audit".split()


def scans(log, pcs, tested):
    """rMVP 1.0.6 的 seqQTN 是筛选后 1 起始的行号。只接受已进入 scanning 的轮次。"""
    blocks = re.split(r"(?m)^\s*Current loop: (\d+) out of maximum of \d+\s*$", log)
    rounds = []
    for number, block in zip(blocks[1::2], blocks[2::2], strict=True):
        lines = [s.strip() for s in block.splitlines() if s.strip()]
        if "scanning..." not in lines:
            # 第二轮可在没有任何可用 QTN 时直接返回首轮结果。
            if (int(number) == 2 and len(rounds) == 1 and len(blocks) == 5
                    and "Top snps have little effect, set seqQTN to NULL!" in lines):
                break
            return []
        label = "number of covariates in current loop is:"
        if (int(number) != len(rounds)+1 or lines.count("seqQTN:") != 1
                or lines.count(label) != 1 or lines.count("scanning...") != 1):
            return []
        i, j = lines.index("seqQTN:"), lines.index(label)
        if not i+1 < j < j+1 < lines.index("scanning...") or not lines[j+1].isdigit():
            return []
        seq = lines[i+1]
        if seq != "NULL" and not re.fullmatch(r"\d+(?:\s+\d+)*", seq):
            return []
        selected = [] if seq == "NULL" else list(map(int, seq.split()))
        if (len(set(selected)) != len(selected) or any(k < 1 or k > tested for k in selected)
                or int(lines[j+1]) != pcs + len(selected)):
            return []
        rounds.append(selected)
    return rounds if log.count("scanning...") == len(rounds) else []


class FarmAudit:
    def __init__(self, trait, log, codes, observed, cov, filled, fit):
        self.trait = trait
        self.observed = observed
        self.pcs = cov.shape[1]-1
        self.filled = filled
        self.invalid = []
        self.counts = dict.fromkeys(EXTRA[:-1], 0)
        self.state = "NOT_RUN"
        self.keys = {}
        if fit != "OK":
            return
        kept = np.flatnonzero(codes == 0)
        self.rounds = scans(log.read_text(errors="replace"), self.pcs, len(kept))
        self.state = "VERIFIED" if self.rounds else "UNVERIFIED"
        if not self.rounds:
            return
        self.reference = {k: int(kept[k-1]) for seq in self.rounds for k in seq}
        self.keys = dict.fromkeys(self.reference.values())
        self.last = [self.reference[k] for k in self.rounds[-1]]
        self.qtn = filled[self.last][:, observed].astype(float)
        self.design = np.column_stack((cov[observed], self.qtn.T))

    def explain(self, index, key, beta, se, p, floor):
        """只在最终设计可还原且不是被选中的 QTN 自身时判共线。"""
        rank = cols = ss = matched = loop = "NA"
        status, reason = "INVALID_STAT", "UNVERIFIED_LOOP"
        if self.state == "VERIFIED":
            loop = len(self.rounds)
            x = self.filled[index, self.observed].astype(float)
            cols = self.design.shape[1]
            coef, _, rank, _ = np.linalg.lstsq(self.design, x, rcond=None)
            residual = x - self.design @ coef
            ss = float(residual @ residual)
            reason = "UNEXPLAINED"
            if index in self.last:
                reason = "SELECTED_QTN"
            elif ss < 1e-8 and rank == cols:
                # rMVP 原生扫描的 B22 阈值。高 LD 本身不足以判定共线。
                status, reason = "MODEL_COLLINEAR", "IN_DESIGN_SPAN"
                for j, dose in zip(self.last, self.qtn, strict=True):
                    if np.array_equal(x, dose) or np.array_equal(x, 2-dose):
                        matched = j
                        reason = "IDENTICAL" if np.array_equal(x, dose) else "COMPLEMENT"
                        break
            elif rank < cols:
                reason = "RANK_DEFICIENT_DESIGN"
        if floor:
            status, reason, matched = "INTERNAL_FLOOR", "ZERO_P", "NA"
        col = {"MODEL_COLLINEAR":"Model_Collinear","INTERNAL_FLOOR":"Internal_Floor"}
        self.counts[col.get(status, "Unexplained")] += 1
        self.invalid.append([self.trait, key, int(self.observed.sum()), loop, status, reason,
                             matched, rank, cols, ss, beta, se, p])
        return status

    def report(self, row):
        if sum(self.counts.values()) != row[11] or None in self.keys.values():
            raise ValueError("FarmCPU 无效分类或 QTN 映射不完整")
        loops = []
        if self.state == "VERIFIED":
            for i, seq in enumerate(self.rounds, 1):
                names = [self.keys[self.reference[k]] for k in seq]
                loops.append([self.trait, i, self.pcs, len(seq), ",".join(map(str,seq)) or "NA",
                              ",".join(names) or "NA", "Yes" if i==len(self.rounds) else "No", self.state])
        else:
            loops.append([self.trait, "NA", self.pcs, "NA", "NA", "NA", "NA", self.state])
        for item in self.invalid:
            if item[6] != "NA":
                item[6] = self.keys[item[6]]
        return row + list(self.counts.values()) + [self.state], loops, self.invalid
