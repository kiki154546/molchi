# -*- coding: utf-8 -*-
"""
模型层（混合方案的“模型列”）
============================

定位：**规则标签不变，模型分数另起一列，两条腿走路。**

为什么不替换规则：
  项目奠基原则是「系统级透明 > 模型级可解释」。规则标签每条都能手工复核，
  模型分数不能。把它并列出来，让人自己决定信哪一个，而不是悄悄替掉。

为什么不直接用模型：
  模型是对特定数据集（TDC）的统计拟合，域外分子可能崩。规则虽然弱，但行为可预期。

各模型的训练与评估见 output/models_summary.json，骨架切分（Murcko）而非随机切分。
"""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

MODEL_DIR = Path(__file__).resolve().parent / "data" / "models"

_CACHE: dict[str, dict] | None = None
_GENS: dict[tuple[int, int], Any] = {}


def _load() -> dict[str, dict]:
    global _CACHE
    if _CACHE is None:
        _CACHE = {}
        try:
            for p in sorted(MODEL_DIR.glob("*.json.gz")):
                with gzip.open(p, "rt", encoding="utf-8") as f:
                    m = json.load(f)
                _CACHE[m["endpoint"]] = m
        except Exception:
            pass
    return _CACHE


def _gen(radius: int, nbits: int):
    key = (radius, nbits)
    if key not in _GENS:
        _GENS[key] = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
    return _GENS[key]


def _sigmoid(z: float) -> float:
    if z >= 0:
        return 1.0 / (1.0 + math.exp(-z))
    e = math.exp(z)
    return e / (1.0 + e)


def score(mol: Chem.Mol) -> dict[str, Any]:
    """返回各终点的模型分数。模型缺失时返回 available=False，不猜测。"""
    models = _load()
    if not models:
        return {"available": False, "note": "模型文件缺失（data/models/*.json.gz）"}

    out: dict[str, Any] = {}
    for name, m in models.items():
        try:
            r, n = m["features"]["radius"], m["features"]["n_bits"]
            x = _gen(r, n).GetFingerprintAsNumPy(mol).astype(np.float64)
            coef = np.asarray(m["coef"], dtype=np.float64)
            z = float(x @ coef) + float(m["intercept"])
            prob = _sigmoid(z)
            thr = float(m.get("threshold", 0.5))
            out[name] = {
                "prob": round(prob, 3),
                "flag": prob >= thr,
                "threshold": thr,
                "test_auc": m["test_scaffold_split"]["roc_auc"],
                "test_mcc": m["test_scaffold_split"]["mcc"],
                "rule_mcc": m["rule_baseline"]["mcc"],
            }
            ev = m.get("external_validation")
            if ev:
                out[name]["external"] = {
                    "source": ev.get("source"),
                    "n": ev.get("n"),
                    "auc": ev.get("auc"),
                    "mcc": ev.get("mcc"),
                }
        except Exception as e:  # 单模型失败不影响其余
            out[name] = {"error": f"{type(e).__name__}: {e}"}

    return {
        "available": True,
        "endpoints": out,
        "note": (
            "模型分数是统计拟合输出，**不可由描述符复算**。"
            "与规则标签并列，不替代；两者不一致时以实验为准。"
            "评估为 Murcko 骨架切分下的 test 指标，域外分子可能失准。"
        ),
    }


def any_flag(mol: Chem.Mol, endpoints: tuple[str, ...] = ("DILI", "hERG", "Ames")) -> list[str]:
    """返回被模型标记的终点名（prob >= threshold）。"""
    s = score(mol)
    if not s.get("available"):
        return []
    return [k for k, v in s["endpoints"].items() if v.get("flag")]
