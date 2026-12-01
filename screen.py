# -*- coding: utf-8 -*-
"""
前段批量筛选（确定性脚本，无 LLM）
=====================================

为什么要有这个脚本
------------------
Zhao/Hou (npj Drug Discov 2026) 的结论：流程明确、确定性的常规流水线——
大规模 ADMET 计算与阈值过滤——**不该用 agent，用脚本更快更稳**。
agent 只该用在"工具信号高度冲突"的判断上。

所以架构是两段：

    前段（本文件）：SMILES → 标准化 → 标签 → 分途径分档 → 市场定位 → 工艺门槛
                    全量、确定性、可复现、无 LLM、断点续跑
    后段（agent）：只读 shortlist.json 里"信号冲突"的那几十个分子，做评审

用法
----
    python screen.py --input mols.csv --out result.csv
    python screen.py --input mols.csv --out result.csv --limit 500 --top 40
    python screen.py --resume result.csv --input mols.csv --out result.csv

输入：CSV（含 smiles 列）或纯文本（每行一个 SMILES）
输出：result.csv（全量）+ result.shortlist.json（交给 agent 的子集）+
      result.shortlist.md（人可读）
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

import admet as _admet
import profiles as _profiles
import server as _srv


# ---------------------------------------------------------------------------
# 单分子评估
# ---------------------------------------------------------------------------

def evaluate_one(smi: str, calibration: str = "fixed", frame: str = "all",
                 tag_frame: str = "y2010_plus") -> dict:
    """一个分子的全量标签。失败时返回 ok=False，不做任何猜测性修复。"""
    std = _srv._standardize_one(smi)
    if not std.get("ok"):
        return {"input": smi, "ok": False, "error": std.get("error", "标准化失败")}

    mol = Chem.MolFromSmiles(std["smiles"])
    if mol is None:
        return {"input": smi, "ok": False, "error": "标准 SMILES 无法解析"}

    props = _srv._calc_basic(mol)

    # PAINS
    pains_entry = _srv._PAINS.GetFirstMatch(mol)
    pains_flag = pains_entry.GetDescription() if pains_entry else None

    tags: list[str] = []
    if pains_flag:
        tags.append(f"PAINS：{pains_flag}")
    tags.extend(_srv._rule_violations(props))
    tags.extend(_srv._heuristic_tags(props, mol))

    admet_res = _admet.full_admet(mol)
    tags.extend(_admet.admet_tags(mol, admet_res))

    # 分途径（已做相关性去重）
    routes = {}
    for r in _profiles.ROUTE_PROFILES:
        routes[r] = _profiles.evaluate(mol, r, pains_flag=pains_flag, props=props,
                                       calibration=calibration)

    # 市场定位（只取偏离项，避免 CSV 过宽）
    pos = _profiles.percentile_position(mol, props=props, frame=frame)
    off = {k: v["band"] for k, v in pos.get("positions", {}).items()
           if v["band"] in ("<=P10", ">P90")}

    cap = _srv._capability(mol, props)
    tb = _srv._tag_band(len(tags), tag_frame)
    try:
        import models as _models
        ms = _models.score(mol)
        tox = {k: v.get("prob") for k, v in (ms.get("endpoints") or {}).items()}
    except Exception:
        ms, tox = {"available": False}, {}

    tiers = {r: routes[r]["tier"] for r in routes}
    order = {"A": 0, "B": 1, "C": 2, "D": 3}
    best = min(tiers, key=lambda r: (order[tiers[r]], routes[r]["total_penalty"]))

    return {
        "input": smi,
        "ok": True,
        "smiles": std["smiles"],
        "inchikey": std.get("inchikey", ""),
        "changed": std.get("changed", False),
        "props": props,
        "tags": tags,
        "tag_count": len(tags),
        "tag_band": tb["band"],
        "tag_thresholds": tb.get("thresholds"),
        "pains": pains_flag,
        "violations": _srv._rule_violations(props),
        "tiers": tiers,
        "penalties": {r: routes[r]["total_penalty"] for r in routes},
        "penalties_raw": {r: routes[r]["total_penalty_raw"] for r in routes},
        "best_route": best,
        "best_tier": tiers[best],
        "market_outliers": off,
        "capability_level": cap["capability_level"],
        "capability_drivers": [d["dimension"] for d in cap["drivers"]],
        "model": {"DILI": tox.get("DILI"), "hERG": tox.get("hERG"), "Ames": tox.get("Ames")},
        "hepatotox_rule": bool(admet_res["T_toxicity"]["hepatotox"]["has_alert"]),
        "mutagen_rule": bool(admet_res["T_toxicity"]["mutagen"]["has_alert"]),
    }


# ---------------------------------------------------------------------------
# 信号冲突度：决定谁进 agent 评审
# ---------------------------------------------------------------------------

def conflict_signals(rec: dict, disabled: set | None = None) -> list[tuple[str, int]]:
    """工具信号冲突的判据，返回 (说明, 权重)。

    注意：**四条途径分档不同不是冲突，是本系统的产品**。
    真正的冲突是「同一问题上两套工具给出相反倾向」。

    v0.12.0：加权重（原来每条都算 1，导致 conflict_score 全批塌缩成同一个数），
    并加入毒理维度——此前 shortlist 完全没有考虑毒性。
    """
    sig: list[tuple[str, int]] = []

    # 1) PAINS 说"这是假阳性"，分档却说"可以" —— 过滤规则与化学评估打架
    if rec["pains"] and rec["best_tier"] in ("A", "B"):
        sig.append(("PAINS 命中但最佳途径分档 A/B（过滤规则与化学评估相反）", 1))

    # 2) 相对上市药分布显著偏离（≥3 维），但工艺门槛低
    if len(rec["market_outliers"]) >= 3 and rec["capability_level"] == "低":
        sig.append((f"上市药分布偏离 {len(rec['market_outliers'])} 维但工艺门槛低", 1))

    # 3) 分档不错，标签数却超过同代上市药 P85
    if rec["best_tier"] in ("A", "B") and rec.get("tag_band") in ("P85-P90", ">P90"):
        sig.append((f"最佳途径 {rec['best_tier']} 档，但标签 {rec['tag_count']} 条"
                    f"（{rec['tag_band']}）", 1))

    # 4) 判到 D 档却一条标签都没有
    if rec["best_tier"] == "D" and not rec["tags"]:
        sig.append(("四途径全 D 档，但没有任何标签可解释", 2))

    # 5) 相关性去重影响巨大
    gap = max(rec["penalties_raw"][r] - rec["penalties"][r] for r in rec["penalties"])
    if gap >= 5:
        sig.append((f"去重前后罚杆差 {gap}（原计分受同根因重复影响大）", 1))

    # 6) v0.12.0 新增：规则静默、模型却强烈提示 —— 两套系统的能力差本身是冲突
    #    但只在模型对本批**有区分力**时才成立（否则几乎人人都 flag，信号失效）
    disabled = disabled or set()
    tox = rec.get("model") or {}
    dili, ames = tox.get("DILI"), tox.get("Ames")
    if (dili is not None and dili >= 0.85 and not rec.get("hepatotox_rule")
            and "DILI" not in disabled):
        sig.append((f"肝毒规则未命中，但 DILI 模型 {dili:.2f}（规则灵敏度仅 0.169）", 3))
    if (ames is not None and ames >= 0.85 and not rec.get("mutagen_rule")
            and "Ames" not in disabled):
        sig.append((f"致突变规则未命中，但 Ames 模型 {ames:.2f}", 2))

    # 7) v0.12.0：外观最干净 + 模型毒理最高，是最容易被漏掉的一类
    if (rec["best_tier"] == "A" and not rec["tags"]
            and dili is not None and dili >= 0.9 and "DILI" not in disabled):
        sig.append((f"四途径 A 档且零标签，但 DILI 模型 {dili:.2f}——外观最干净反而最可疑", 3))

    return sig


# ---------------------------------------------------------------------------
# 主流程
# ---------------------------------------------------------------------------

def read_inputs(path: Path, limit: int = 0) -> list[str]:
    rows: list[str] = []
    if path.suffix.lower() == ".csv":
        with open(path, encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                s = (r.get("smiles") or "").strip()
                if s:
                    rows.append(s)
    else:
        rows = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    return rows[:limit] if limit else rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--top", type=int, default=40, help="进 agent 评审的分子数")
    ap.add_argument("--resume", action="store_true", help="跳过输出里已有的 InChIKey")
    ap.add_argument("--calibration", default="fixed",
                    choices=["fixed", "all", "y2010_plus", "y2015_plus"],
                    help="分档线：fixed=硬编码 0/2/4；其余=按该年代上市药的分位数")
    ap.add_argument("--frame", default="all",
                    choices=["all", "legacy", "le_1999", "y2000_2009", "y2010_plus", "y2015_plus"],
                    help="市场定位用哪个年代的参考分布")
    ap.add_argument("--tag-frame", default="y2010_plus",
                    choices=["all", "le_1999", "y2000_2009", "y2010_plus", "y2015_plus"],
                    help="标签数分位用哪个年代的参考分布")
    args = ap.parse_args()

    inp = Path(args.input)
    out = Path(args.out)
    rows = read_inputs(inp, args.limit)

    done: set[str] = set()
    if args.resume and out.exists():
        with open(out, encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                if r.get("inchikey"):
                    done.add(r["inchikey"])

    t0 = time.time()
    results: list[dict] = []
    n_fail = 0
    n_dup = 0
    seen: set[str] = set()
    for i, smi in enumerate(rows, 1):
        rec = evaluate_one(smi, calibration=args.calibration, frame=args.frame,
                           tag_frame=args.tag_frame)
        if not rec["ok"]:
            n_fail += 1
            results.append(rec)
            continue
        # 按 InChIKey 去重：同一分子不同写法只算一次，否则会重复计分、
        # 也会让统计口径失真（样本外检验时 252 行里有 34 行是重复的）。
        if rec["inchikey"] in seen:
            n_dup += 1
            continue
        seen.add(rec["inchikey"])
        if rec["inchikey"] in done:
            continue
        results.append(rec)
        if i % 50 == 0:
            print(f"  ... {i}/{len(rows)}  {time.time()-t0:.1f}s", file=sys.stderr)

    ok_recs = [r for r in results if r["ok"]]

    # 写全量 CSV
    fields = ["input", "ok", "error", "smiles", "inchikey", "changed",
              "MW", "LogP", "TPSA", "HBD", "HBA", "RotBonds", "HeavyAtoms",
              "ChiralCenters", "AromaticRings", "SAscore",
              "pains", "violations", "tags", "tag_count", "tag_band",
              "tier_oral", "tier_iv", "tier_cns", "tier_topical",
              "pen_oral", "pen_iv", "pen_cns", "pen_topical",
              "pen_raw_oral", "pen_raw_iv", "pen_raw_cns", "pen_raw_topical",
              "best_route", "best_tier", "market_outliers", "capability_level"]
    with open(out, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in results:
            if not r["ok"]:
                w.writerow({"input": r["input"], "ok": False, "error": r.get("error")})
                continue
            p = r["props"]
            w.writerow({
                **{k: r.get(k, "") for k in ("input", "ok", "smiles", "inchikey", "changed")},
                **{k: p.get(k, "") for k in ("MW", "LogP", "TPSA", "HBD", "HBA",
                                             "RotBonds", "HeavyAtoms", "ChiralCenters",
                                             "AromaticRings", "SAscore")},
                "pains": r["pains"] or "",
                "violations": "|".join(r["violations"]),
                "tags": "|".join(r["tags"]),
                "tag_count": r["tag_count"],
                "tag_band": r["tag_band"],
                **{f"tier_{k}": v for k, v in r["tiers"].items()},
                **{f"pen_{k}": v for k, v in r["penalties"].items()},
                **{f"pen_raw_{k}": v for k, v in r["penalties_raw"].items()},
                "best_route": r["best_route"],
                "best_tier": r["best_tier"],
                "market_outliers": "|".join(r["market_outliers"]),
                "capability_level": r["capability_level"],
            })

    # v0.12.0：批级诊断必须**先**做——模型在整批上饱和时，
    # 依赖它的冲突信号会几乎人人都命中（实测把 28 个冲突放大到 913 个）。
    batch_warn, disabled = [], set()
    for k, th in (("DILI", 0.5), ("hERG", 0.5), ("Ames", 0.5)):
        vals = [r["model"].get(k) for r in ok_recs if (r.get("model") or {}).get(k) is not None]
        if len(vals) < 10:
            continue
        rate = sum(1 for v in vals if v >= th) / len(vals)
        if rate >= 0.8:
            disabled.add(k)
            batch_warn.append(
                f"{k} 模型在本批 {100*rate:.0f}% 的分子上 flag（阈值 {th}）——"
                f"阈值对本批没有区分力，该模型只能给批水平信息，已停用其个体冲突信号")
    for w in batch_warn:
        print(f"  [批级警告] {w}")

    # 冲突度排序 → shortlist
    scored = []
    for r in ok_recs:
        sig = conflict_signals(r, disabled)
        if sig:
            scored.append({"score": sum(w for _, w in sig),
                           "signals": [t for t, _ in sig], "rec": r})
    scored.sort(key=lambda x: (-x["score"], x["rec"]["inchikey"]))
    top = scored[: args.top]

    sl_path = out.with_suffix(".shortlist.json")
    json.dump({
        "n_total": len(ok_recs),
        "n_conflict": len(scored),
        "top_n": len(top),
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "batch_warnings": batch_warn,
        "note": "只把信号冲突的分子交给人/agent 评审；其余由脚本按规则直接给标签。",
        "items": [{
            "smiles": x["rec"]["smiles"],
            "inchikey": x["rec"]["inchikey"],
            "tags": x["rec"]["tags"],
            "tiers": x["rec"]["tiers"],
            "best_route": x["rec"]["best_route"],
            "capability_level": x["rec"]["capability_level"],
            "conflict_score": x["score"],
            "signals": x["signals"],
        } for x in top],
    }, open(sl_path, "w", encoding="utf-8"), ensure_ascii=False, indent=2)

    # 人可读版
    md = [f"# 待评审清单（信号冲突 top {len(top)}）", "",
          f"- 总数：{len(ok_recs)}，失败：{n_fail}",
          f"- 有冲突信号：{len(scored)}，取前 {len(top)}",
          f"- 生成时间：{time.strftime('%Y-%m-%d %H:%M:%S')}", ""]
    if batch_warn:
        md.append("## 批级警告\n")
        for w in batch_warn:
            md.append(f"- {w}")
        md.append("")
    for i, x in enumerate(top, 1):
        r = x["rec"]
        md.append(f"## {i}. `{r['inchikey']}`")
        md.append(f"- 冲突分：{x['score']}")
        md.append(f"- 信号：" + "；".join(x["signals"]))
        md.append(f"- 分档：" + "，".join(f"{k}={v}" for k, v in r["tiers"].items()))
        md.append(f"- 标签：" + ("、".join(r["tags"]) if r["tags"] else "无"))
        md.append(f"- 工艺门槛：{r['capability_level']}")
        md.append("")
    md_path = out.with_suffix(".shortlist.md")
    md_path.write_text("\n".join(md), encoding="utf-8")

    dt = time.time() - t0
    speed = len(rows) / dt if dt else 0
    print(f"\n输入 {len(rows)}  成功 {len(ok_recs)}  失败 {n_fail}  重复 {n_dup}  "
          f"用时 {dt:.1f}s ({speed:.1f} 个/s)")
    print(f"分档线 calibration={args.calibration}   参考系 frame={args.frame}")
    print(f"全量：{out}")
    print(f"冲突分子 {len(scored)} 个，取前 {len(top)} → {sl_path}")
    print(f"人可读：{md_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
