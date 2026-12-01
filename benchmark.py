# -*- coding: utf-8 -*-
"""
TDC 协议基准：按 TDC 官方的 scaffold split（80/10/10）重训并评估所有终点模型。

为什么要单独做这个：
    之前 models.py 的模型是 80/20 骨架切分，指标写在模型文件里，
    但和文献/TDC leaderboard 的数字**协议不同，不能直接比**。
    这里统一到 TDC 的 scaffold split 协议，产出一张可对外引用的表。

协议说明（与 TDC 的 scaffold_split 一致）：
    - 按 Murcko 骨架分组，组按大小降序
    - 依次填入 train 直到 80%，然后 valid 到 90%，剩余为 test
    - 同一骨架只出现在一个 split 里

用法：python benchmark.py
"""
import csv
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score, matthews_corrcoef, average_precision_score

RDLogger.DisableLog("rdApp.*")

BASE = Path(__file__).resolve().parent
TDC = BASE / "data" / "tdc"
OUT = BASE / "output" / "benchmark_tdc.json"

_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
ENDPOINTS = ["dili", "herg", "ames", "cyp3a4", "cyp2d6", "cyp2c9"]


def load(name):
    mols, ys, seen = [], [], set()
    with open(TDC / f"{name}.tab", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            smi = (r.get("Drug") or "").strip().strip('"')
            try:
                y = int(float(r.get("Y")))
            except Exception:
                continue
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            ik = Chem.MolToInchiKey(m)
            if ik in seen:
                continue
            seen.add(ik)
            mols.append(m)
            ys.append(y)
    return mols, np.array(ys, dtype=np.int8)


def scaffold_split(mols, frac_train=0.8, frac_valid=0.1):
    """TDC 的 scaffold_split 实现。"""
    groups = {}
    for i, m in enumerate(mols):
        try:
            s = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
        except Exception:
            s = ""
        groups.setdefault(s, []).append(i)
    items = sorted(groups.items(), key=lambda kv: (len(kv[1]), kv[0]), reverse=True)
    n = len(mols)
    tr, va, te = [], [], []
    for _, idxs in items:
        if len(tr) + len(idxs) <= frac_train * n:
            tr.extend(idxs)
        elif len(va) + len(idxs) <= frac_valid * n:
            va.extend(idxs)
        else:
            te.extend(idxs)
    return np.array(tr), np.array(va), np.array(te)


def evaluate(y, p):
    pred = (p >= 0.5).astype(int)
    tp = int(((y == 1) & (pred == 1)).sum()); fp = int(((y == 0) & (pred == 1)).sum())
    fn = int(((y == 1) & (pred == 0)).sum()); tn = int(((y == 0) & (pred == 0)).sum())
    sens = tp / (tp + fn) if (tp + fn) else 0.0
    spec = tn / (tn + fp) if (tn + fp) else 0.0
    return {"auc": round(float(roc_auc_score(y, p)), 4),
            "pr_auc": round(float(average_precision_score(y, p)), 4),
            "mcc": round(float(matthews_corrcoef(y, pred)), 4),
            "sens": round(sens, 3), "spec": round(spec, 3),
            "tp": tp, "fp": fp, "fn": fn, "tn": tn}


results = {}
print(f"{'终点':<10}{'n':>7}{'正例率':>8}{'模型':>6}{'AUC':>8}{'PR-AUC':>9}{'MCC':>8}")
print("-" * 62)
for ep in ENDPOINTS:
    mols, y = load(ep)
    X = np.stack([_gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    tr, va, te = scaffold_split(mols)
    if len(te) < 30 or len(np.unique(y[te])) < 2:
        print(f"{ep:<10} 跳过（test 太小或无两类）")
        continue
    for mname, clf in (
        ("lr", LogisticRegression(max_iter=3000, C=1.0, class_weight="balanced", solver="liblinear")),
        ("hgb", HistGradientBoostingClassifier(max_iter=300, learning_rate=0.06, max_depth=6,
                                               l2_regularization=1.0, random_state=0)),
    ):
        clf.fit(X[tr], y[tr])
        p = clf.predict_proba(X[te])[:, 1]
        m = evaluate(y[te], p)
        print(f"{ep:<10}{len(y):>7}{y.mean():>8.2f}{mname:>6}"
              f"{m['auc']:>8.3f}{m['pr_auc']:>9.3f}{m['mcc']:>+8.3f}")
        results.setdefault(ep, {})[mname] = {"split": {"train": len(tr), "valid": len(va), "test": len(te)},
                                             "metrics": m}

OUT.write_text(json.dumps({
    "protocol": "TDC scaffold_split 80/10/10（Murcko 骨架，同骨架不跨 split）",
    "features": "Morgan radius=2, 2048 bits",
    "note": ("这些是本仓库实现的 TDC 协议结果，**与 TDC 官方 split 文件不完全相同**"
             "（官方 split 的具体分配由 TDC 包生成）。对外比较时必须说明这一点。"),
    "results": results,
}, ensure_ascii=False, indent=2), encoding="utf-8")

print("\n== 汇总（test 集 AUC）==")
for ep, r in results.items():
    best = max(r, key=lambda k: r[k]["metrics"]["auc"])
    print(f"  {ep:<10} 最佳 {best}  AUC={r[best]['metrics']['auc']:.3f}  "
          f"MCC={r[best]['metrics']['mcc']:+.3f}")
print(f"\n写出 {OUT}")
