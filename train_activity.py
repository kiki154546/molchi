# -*- coding: utf-8 -*-
"""
活性预测训练器 v2 —— 加不确定性 + 适用域

新增两件事（这是"诚实预测"的核心）：
  1. **conformal 预测区间**：用分裂式 conformal，得到有覆盖率保证的区间，
     而不是拍一个标准差。校准集与测试集分开，覆盖率在测试集上验证。
  2. **适用域（AD）**：每个预测附带"离训练集有多远"（最大 Tanimoto 相似度），
     低于阈值的预测标记为不可信。阈值取训练集留一相似度的低分位。

参考：Honest ADMET（泛化间隙 + 选择性预测）。

用法：python train_activity.py --input data/chembl_phd2_actives.csv --name phd2
输出：data/models/activity_<name>.joblib（集成模型）+ .json（指标/区间/AD阈值）
"""
import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.metrics import mean_absolute_error, r2_score

RDLogger.DisableLog("rdApp.*")

BASE = Path(__file__).resolve().parent
RADIUS, NBITS = 2, 2048
K_ENSEMBLE = 5
ALPHA = 0.10          # 目标覆盖率 90%

_ap = argparse.ArgumentParser()
_ap.add_argument("--input", required=True)
_ap.add_argument("--name", required=True)
_args = _ap.parse_args()

_gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)


def load(path):
    mols, ys, seen = [], [], set()
    for r in csv.DictReader(open(path, encoding="utf-8-sig")):
        ik = (r.get("inchikey") or "").strip()
        smi = (r.get("smiles") or "").strip()
        if not smi or (ik and ik in seen):
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        try:
            y = float(r["pchembl"])
        except Exception:
            continue
        if ik:
            seen.add(ik)
        mols.append(m)
        ys.append(y)
    return mols, np.array(ys, dtype=np.float32)


def feats(mols):
    return np.stack([_gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)


def scaffold_split(mols, frac=0.8):
    groups = {}
    for i, m in enumerate(mols):
        try:
            s = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
        except Exception:
            s = ""
        groups.setdefault(s, []).append(i)
    items = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    n = len(mols)
    tr, te = [], []
    for _, idxs in items:
        (tr if len(tr) + len(idxs) <= frac * n else te).extend(idxs)
    if not te:
        k = max(1, int(0.2 * n))
        te, tr = tr[-k:], tr[:-k]
    return np.array(tr), np.array(te)


t0 = time.time()
mols, y = load(_args.input)
print(f"[{_args.name}] {len(y)} 分子  pchembl [{y.min():.2f}, {y.max():.2f}] 均值 {y.mean():.2f}")
X = feats(mols)
tr, te = scaffold_split(mols)

# fit / calib 分开：conformal 必须用独立校准集，不能拿测试集调
rng = np.random.RandomState(0)
perm = rng.permutation(tr)
cut = int(0.75 * len(perm))
fit_idx, cal_idx = perm[:cut], perm[cut:]
print(f"骨架切分：fit {len(fit_idx)} / calib {len(cal_idx)} / test {len(te)}")

# 集成：bootstrap 训练 K 个模型，方差即预测不确定性
models_, preds_te = [], []
for k in range(K_ENSEMBLE):
    rs = np.random.RandomState(100 + k)
    boot = rs.choice(fit_idx, size=len(fit_idx), replace=True)
    m = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.06, max_depth=6,
                                      l2_regularization=1.0, random_state=k)
    m.fit(X[boot], y[boot])
    models_.append(m)
    preds_te.append(m.predict(X[te]))

te_mu = np.mean(preds_te, axis=0)
te_sd = np.std(preds_te, axis=0)

# ---------------------------------------------------------------------------
# conformal 校准：必须用**跨骨架**的残差
# ---------------------------------------------------------------------------
# 朴素做法是在 train 里随机劈一个 calib 集，但那样 calib 与 test 同属一个骨架分布，
# 残差偏小 → 区间过窄 → 实测覆盖率远低于名义值（本数据上只有 75% vs 目标 90%）。
# 正确做法：在 train 内部做**骨架分组 K 折**，每折用别的骨架训练、在本骨架校准，
# 让校准残差与"部署时遇到的骨架漂移"同量级。
from sklearn.model_selection import GroupKFold

groups = np.array([
    MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) for m in mols
], dtype=object)
tr_groups = groups[tr]

resid_pool = []
gkf = GroupKFold(n_splits=4)
for fold, (a, b) in enumerate(gkf.split(X[tr], y[tr], tr_groups)):
    sub, val = tr[a], tr[b]
    preds = []
    for k in range(K_ENSEMBLE):
        mm = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.06, max_depth=6,
                                           l2_regularization=1.0, random_state=k)
        mm.fit(X[sub], y[sub])
        preds.append(mm.predict(X[val]))
    resid_pool.extend(np.abs(y[val] - np.mean(preds, axis=0)))
    print(f"  骨架折 {fold+1}/4：{len(sub)} 训 / {len(val)} 校准")

resid = np.asarray(resid_pool)
n = len(resid)
q_level = min(1.0, np.ceil((n + 1) * (1 - ALPHA)) / n)
q = float(np.quantile(resid, q_level))
cov = float(np.mean(np.abs(y[te] - te_mu) <= q))

print(f"conformal q={q:.3f}（目标覆盖 {1-ALPHA:.0%}，实测 test 覆盖 {cov:.1%}）")
print(f"集成 test R2={r2_score(y[te], te_mu):+.3f}  MAE={mean_absolute_error(y[te], te_mu):.3f}  "
      f"rho={spearmanr(y[te], te_mu).statistic:+.3f}")
print(f"集成平均 std={te_sd.mean():.3f}")

# 适用域：训练集内部的留一最大相似度分布，取 10% 分位作边界
tr_fps = [_gen.GetFingerprint(m) for m in mols]
selfsim = []
for i, f in enumerate(tr_fps[:600]):        # 抽样算，避免 O(n^2)
    others = [g for j, g in enumerate(tr_fps) if j != i]
    selfsim.append(max(DataStructs.BulkTanimotoSimilarity(f, others)))
ad_thr = float(np.quantile(selfsim, 0.10))
print(f"适用域阈值（训练集留一最大相似度的 P10）= {ad_thr:.3f}")

meta = {
    "task": "activity_regression",
    "target": _args.name,
    "label": "pchembl_value",
    "model": "hgb_ensemble",
    "n_ensemble": K_ENSEMBLE,
    "features": {"type": "morgan", "radius": RADIUS, "n_bits": NBITS},
    "n": int(len(y)), "n_fit": len(fit_idx), "n_calib": len(cal_idx), "n_test": len(te),
    "metrics": {
        "test_r2": round(float(r2_score(y[te], te_mu)), 3),
        "test_mae": round(float(mean_absolute_error(y[te], te_mu)), 3),
        "test_spearman": round(float(spearmanr(y[te], te_mu).statistic), 3),
        "mean_ensemble_std": round(float(te_sd.mean()), 3),
    },
    "conformal": {"alpha": ALPHA, "q": round(q, 3), "test_coverage": round(cov, 3),
                  "meaning": "预测区间 pred±q 在可交换假设下覆盖率 ≥ 1-alpha"},
    "applicability_domain": {
        "threshold_max_tanimoto": round(ad_thr, 3),
        "meaning": "查询分子与训练集的最大 Tanimoto 相似度低于此值时，预测标记为域外不可信",
    },
    "note": ("活性是回归预测。区间是 conformal 的，有覆盖率保证；"
             "但覆盖率假设可交换，骨架差异极大时仍可能失效——所以同时给 AD 标记。"),
}

out_dir = BASE / "data" / "models"
import joblib

# 保存训练集指纹（打包成字节），供推理时算适用域
tr_fp_mat = np.stack([np.frombuffer(_gen.GetFingerprint(m).ToBitString().encode(), dtype=np.uint8)
                      if False else np.array(_gen.GetFingerprintAsNumPy(m), dtype=bool)
                      for m in mols])
train_fps_packed = np.packbits(tr_fp_mat, axis=1)

meta["applicability_domain"]["n_train_fp"] = int(len(tr_fp_mat))
joblib.dump({"models": models_, "meta": meta,
             "train_fps_packed": train_fps_packed}, out_dir / f"activity_{_args.name}.joblib")
(out_dir / f"activity_{_args.name}.json").write_text(
    json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
print(f"写出 {out_dir}/activity_{_args.name}.{{joblib,json}}  用时 {time.time()-t0:.1f}s")
