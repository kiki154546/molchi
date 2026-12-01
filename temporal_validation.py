# -*- coding: utf-8 -*-
"""
时间切分伪前瞻验证（temporal holdout）

为什么需要它：
    随机切分和骨架切分都假设训练/测试来自同一时期。真实使用时，
    模型是拿过去的药训的，要去预测未来的分子——**分布会随时间漂移**。
    时间切分是计算领域标准的"伪前瞻"：不需要湿实验，但比随机切分严格得多。

做法：
    train = first_approval <= 2014 的分子
    test  = first_approval >= 2015 的分子
    只保留能在本地上市药表里查到批准年份的分子（查不到就丢弃，不猜）。

用法：python temporal_validation.py
输出：output/temporal_validation.json
"""
import csv
import json
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score, matthews_corrcoef, average_precision_score

RDLogger.DisableLog("rdApp.*")
BASE = Path(__file__).resolve().parent
TDC = BASE / "data" / "tdc"
CUT_YEAR = 1990

_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def load_years():
    """本地上市药表：InChIKey → first_approval"""
    out = {}
    p = BASE / "data" / "chembl_all_approved.csv"
    for r in csv.DictReader(open(p, encoding="utf-8-sig")):
        ik = (r.get("inchikey") or "").strip()
        try:
            y = int(float(r.get("first_approval")))
        except Exception:
            continue
        if ik:
            out[ik] = y
    return out


def load_endpoint(name, years):
    mols, ys, yrs, seen = [], [], [], set()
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
            yr = years.get(ik)
            if yr is None:
                continue
            mols.append(m)
            ys.append(y)
            yrs.append(yr)
    return mols, np.array(ys, dtype=np.int8), np.array(yrs)


def metrics(y, p):
    pred = (p >= 0.5).astype(int)
    tp = int(((y == 1) & (pred == 1)).sum()); fp = int(((y == 0) & (pred == 1)).sum())
    fn = int(((y == 1) & (pred == 0)).sum()); tn = int(((y == 0) & (pred == 0)).sum())
    sens = tp / (tp + fn) if (tp + fn) else 0.0
    spec = tn / (tn + fp) if (tn + fp) else 0.0
    return {"auc": round(float(roc_auc_score(y, p)), 4),
            "pr_auc": round(float(average_precision_score(y, p)), 4),
            "mcc": round(float(matthews_corrcoef(y, pred)), 4),
            "sens": round(sens, 3), "spec": round(spec, 3)}


years = load_years()
print(f"本地可查年份的上市药 {len(years)}")

results = {}
print(f"\n{'终点':<10}{'总n':>6}{'train':>7}{'test':>6}{'test正例':>9}{'模型':>6}"
      f"{'AUC':>8}{'MCC':>8}")
print("-" * 64)
for ep in ("dili", "herg", "ames", "cyp3a4", "cyp2d6", "cyp2c9"):
    mols, y, yrs = load_endpoint(ep, years)
    if len(y) < 60:
        print(f"{ep:<10} 可映射分子仅 {len(y)}，跳过")
        continue
    tr = np.where(yrs < CUT_YEAR)[0]
    te = np.where(yrs >= CUT_YEAR)[0]
    if len(te) < 20 or len(np.unique(y[te])) < 2 or len(np.unique(y[tr])) < 2:
        print(f"{ep:<10}{len(y):>6}{len(tr):>7}{len(te):>6}  样本不足，跳过")
        continue
    X = np.stack([_gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    results[ep] = {"n_mapped": int(len(y)), "n_train": int(len(tr)), "n_test": int(len(te)),
                   "test_pos_rate": round(float(y[te].mean()), 3), "models": {}}
    for mname, clf in (
        ("lr", LogisticRegression(max_iter=3000, C=1.0, class_weight="balanced", solver="liblinear")),
        ("hgb", HistGradientBoostingClassifier(max_iter=300, learning_rate=0.06,
                                               max_depth=6, l2_regularization=1.0, random_state=0)),
    ):
        clf.fit(X[tr], y[tr])
        p = clf.predict_proba(X[te])[:, 1]
        m = metrics(y[te], p)
        results[ep]["models"][mname] = m
        print(f"{ep:<10}{len(y):>6}{len(tr):>7}{len(te):>6}{y[te].mean():>9.2f}{mname:>6}"
              f"{m['auc']:>8.3f}{m['mcc']:>+8.3f}")

# 对照：同数据上的随机切分（说明时间切分的代价）
print("\n== 对照：同批分子做随机切分（仅作参照，不是验证结果）==")
rng = np.random.RandomState(0)
for ep, r in results.items():
    mols, y, yrs = load_endpoint(ep, years)
    X = np.stack([_gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    idx = rng.permutation(len(y))
    k = int(0.8 * len(y))
    tr, te = idx[:k], idx[k:]
    if len(np.unique(y[te])) < 2:
        continue
    clf = LogisticRegression(max_iter=3000, C=1.0, class_weight="balanced", solver="liblinear")
    clf.fit(X[tr], y[tr])
    m = metrics(y[te], clf.predict_proba(X[te])[:, 1])
    r["random_split_reference"] = m
    print(f"  {ep:<10} 随机切分 AUC={m['auc']:.3f}  |  时间切分 AUC={r['models']['lr']['auc']:.3f}"
          f"  差 {r['models']['lr']['auc']-m['auc']:+.3f}")

out = BASE / "output" / "temporal_validation.json"
out.write_text(json.dumps({
    "protocol": f"temporal holdout: train first_approval < {CUT_YEAR}, test >= {CUT_YEAR}（切点被迫降到 1990，因标注药几乎全部早于 2010）",
    "note": ("只统计能在本地 ChEMBL 上市药表里查到批准年份的分子；查不到的丢弃，不猜年份。"
             "random_split_reference 仅作参照，用来说明'时间漂移的代价'。"),
    "results": results,
}, ensure_ascii=False, indent=2), encoding="utf-8")
print(f"\n写出 {out}")
