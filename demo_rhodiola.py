# -*- coding: utf-8 -*-
"""
本草 Copilot · 端到端 demo：红景天

这是产品的"第一印象"。它要回答的不是"这个分子好不好"，
而是天然药物研究者真正会问的：

    红景天里有哪些成分？
    这些成分里，哪些有可能做成药？
    它们在我已知的天然产物里处于什么位置？
    谁能口服、谁只能注射、谁根本做不成药？

输出：output/本草_Copilot_红景天_demo.md + demo_rhodiola.csv

用法：python demo_rhodiola.py
"""
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
RDLogger.DisableLog("rdApp.*")

import admet
import npdata
import profiles

IN_CSV = BASE / "output" / "rhodiola_constituents.csv"
OUT_MD = BASE / "output" / "本草_Copilot_红景天_demo.md"
OUT_CSV = BASE / "output" / "demo_rhodiola.csv"

HERB_NAME = "红景天"


def assess_one(row, sp):
    m = Chem.MolFromSmiles(row["smiles"])
    if m is None:
        return None
    p = admet.base_props(m)
    a = admet.full_admet(m)
    routes = {}
    for r in ("oral", "iv", "cns", "topical"):
        ev = profiles.evaluate(m, r, props=p, calibration="y2010_plus")
        routes[r] = {"tier": ev["tier"], "penalty": ev["total_penalty"],
                     "hard": ev["hard_limits"]}
    best = min(routes.items(), key=lambda kv: (kv[1]["penalty"], kv[0]))
    npc = sp.similarity(row["smiles"])
    n_alerts = sum([
        a["T_toxicity"]["herg"]["level"] == "high",
        bool(a["T_toxicity"]["hepatotox"]["has_alert"]),
        bool(a["T_toxicity"]["mutagen"]["has_alert"]),
    ])
    return {
        "name": row["name"],
        "smiles": row["smiles"],
        "cid": row.get("cid"),
        "mw": round(p["MW"], 1),
        "logp": round(p["LogP"], 2),
        "tpsa": round(p["TPSA"], 1),
        "hbd": p["HBD"],
        "rotb": p["RotBonds"],
        "logS": round(a["A_absorption"]["esol"]["logS"], 2),
        "oral_tier": routes["oral"]["tier"],
        "oral_penalty": routes["oral"]["penalty"],
        "iv_tier": routes["iv"]["tier"],
        "best_route": best[0],
        "best_tier": best[1]["tier"],
        "oral_hard": ";".join(routes["oral"]["hard"]),
        "np_sim": npc.get("max_similarity"),
        "np_label": npc.get("max_similarity_label"),
        "np_nearest": (npc.get("nearest") or [{}])[0].get("name"),
        "n_alerts": n_alerts,
    }


def quality_flags(rec: dict, mol: Chem.Mol) -> list[str]:
    """成分清单自动质检。

    天然药物研究者的成分清单多来自文献整理，误收很常见。
    本函数用结构信号做初筛（**不是判真伪**，是提示人工核对）：
      - 与天然产物空间相似度低 -> 可能根本不是天然产物
      - 含反离子/金属 -> 是盐或染料，不是药材成分
      - 分子量过大 -> 天然产物里罕见，可能是聚合物/多肽
    """
    flags = []
    if (rec.get("np_sim") or 0) < 0.4:
        flags.append("天然产物空间相似度低，**可能不是本药材成分**")
    if "." in (rec.get("smiles") or ""):
        flags.append("含反离子（盐/染料形式）")
    if (rec.get("mw") or 0) > 800:
        flags.append("分子量过大，天然产物中罕见")
    return flags


def main():
    t0 = time.time()
    print("== 本草 Copilot · 红景天 demo ==")

    # 1) 中药实体
    herbs = npdata.herb_index().find(HERB_NAME)
    herb = herbs[0] if herbs else {}
    print(f"  中药: {herb.get('chinese_name')} ({herb.get('pinyin')})")

    # 2) 成分
    rows = list(csv.DictReader(open(IN_CSV, encoding="utf-8-sig")))
    print(f"  成分: {len(rows)} 个")

    # 3) 逐个评估
    sp = npdata.np_space()
    print(f"  天然产物空间: {sp.n_with_structure} 个结构")
    recs = []
    for r in rows:
        try:
            rec = assess_one(r, sp)
            if rec:
                mol = Chem.MolFromSmiles(rec["smiles"])
                rec["quality_flags"] = "；".join(quality_flags(rec, mol))
                recs.append(rec)
        except Exception as e:
            print(f"    {r['name']} 失败: {type(e).__name__}: {e}")
    print(f"  评估完成: {len(recs)}/{len(rows)}  用时 {time.time()-t0:.1f}s")

    # 质检标记的分子不进任何下游分析——它们连"是不是本药材成分"都存疑
    clean = [r for r in recs if not r.get("quality_flags")]
    print(f"  质检通过: {len(clean)}/{len(recs)}")

    # 4) 写 CSV
    if recs:
        with open(OUT_CSV, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(recs[0].keys()))
            w.writeheader()
            w.writerows(recs)

    # 5) 写报告
    def tier_icon(t):
        return {"A": "🟢", "B": "🟡", "C": "🟠", "D": "🔴"}.get(t, "⚪")

    oral_ok = [r for r in clean if r["oral_tier"] in ("A", "B") and not r["oral_hard"]]
    oral_blocked = [r for r in clean if r["oral_hard"]]
    known_np = [r for r in clean if (r["np_sim"] or 0) >= 0.7]

    L = []
    L.append(f"# 本草 Copilot 报告 · {herb.get('chinese_name', HERB_NAME)}\n")
    L.append(f"> 生成时间：{time.strftime('%Y-%m-%d %H:%M')}　|　"
             f"工具版本 aidd 0.15.0　|　可复现：`python demo_rhodiola.py`\n")

    L.append("## 一、药材信息\n")
    L.append(f"- **名称**：{herb.get('chinese_name')}（{herb.get('pinyin')}）")
    L.append(f"- **基原**：{herb.get('latin')}")
    L.append(f"- **性味**：{herb.get('properties')}")
    L.append(f"- **归经**：{herb.get('meridians')}")
    L.append(f"- **分类**：{herb.get('class')}")
    L.append(f"- **来源**：SymMap 2.0（学术免费）\n")

    L.append(f"## 二、成分清单质检\n")
    flagged = [r for r in recs if r.get("quality_flags")]
    if flagged:
        L.append(f"**{len(flagged)}/{len(recs)} 个成分被自动标记，建议人工核对：**\n")
        L.append("| 成分 | 标记 | 天然产物相似度 | 证据 |")
        L.append("|---|---|---|---|")
        for r in flagged:
            L.append(f"| {r['name']} | {r['quality_flags']} | {r['np_sim']} | "
                     f"MW {r['mw']}，最近邻 {r['np_nearest']} |")
        L.append("")
        L.append("> 这类误收在文献整理的成分清单里很常见——"
                 "比如实验里作荧光探针的染料被误当成药材成分。"
                 "本检查是**结构层面的提示**，不能判真伪，最终以文献原文为准。\n")
    else:
        L.append("未发现明显异常。\n")

    L.append(f"## 三、成分总览（{len(recs)} 个）\n")
    L.append("| 成分 | MW | LogP | TPSA | logS | 口服档 | 口服硬约束 | 天然产物位置 |")
    L.append("|---|---|---|---|---|---|---|---|")
    for r in sorted(recs, key=lambda x: x["mw"]):
        L.append(f"| {r['name']} | {r['mw']} | {r['logp']} | {r['tpsa']} | {r['logS']} | "
                 f"{tier_icon(r['oral_tier'])} {r['oral_tier']} | "
                 f"{'有：' + r['oral_hard'] if r['oral_hard'] else '无'} | "
                 f"{r['np_label']}（{r['np_sim']}）|")

    L.append("\n## 四、关键发现\n")
    L.append(f"### 1. 口服可行的成分：{len(oral_ok)}/{len(recs)}\n")
    if oral_ok:
        L.append("满足「口服分档 A/B」且**没有绝对约束**的成分：\n")
        for r in sorted(oral_ok, key=lambda x: -x["mw"]):
            L.append(f"- **{r['name']}**：MW {r['mw']}，LogP {r['logp']}，"
                     f"logS {r['logS']}，口服 {r['oral_tier']} 档")
    else:
        L.append("**没有一个成分同时满足口服分档 A/B 和零绝对约束。** "
                 "这不是「活性不好」，而是「这些分子在剂型层面就不适合口服」。\n")

    L.append(f"\n### 2. 被绝对约束挡住的成分：{len(oral_blocked)}/{len(recs)}\n")
    if oral_blocked:
        L.append("这些成分分档可能是 A/B，但**有硬约束**——按规则，硬约束优先于分档：\n")
        for r in oral_blocked:
            L.append(f"- **{r['name']}**（口服 {r['oral_tier']} 档）：{r['oral_hard']}")

    L.append(f"\n### 3. 天然产物空间定位\n")
    L.append(f"在 {sp.n_with_structure} 个已知天然产物中检索：\n")
    L.append(f"- **已知天然产物**（相似度 ≥0.7）：{len(known_np)} 个")
    for r in sorted(known_np, key=lambda x: -(x["np_sim"] or 0))[:5]:
        L.append(f"  - {r['name']} → 最近邻 {r['np_nearest']}（{r['np_sim']}）")
    analog = [r for r in recs if 0.4 <= (r["np_sim"] or 0) < 0.7]
    L.append(f"- **天然产物类似物**（0.4–0.7）：{len(analog)} 个")
    novel = [r for r in recs if (r["np_sim"] or 0) < 0.4]
    L.append(f"- **超出已知空间**（<0.4）：{len(novel)} 个")

    L.append("\n## 五、这份报告不能告诉你什么\n")
    L.append("- **没有活性数据**。本报告只评估「能不能成药」，不回答「有没有效」。"
             "红景天苷的活性需要实验或专门的靶点模型。")
    L.append("- **毒性层很弱**。规则灵敏度实测 0.169（5 个肝毒性撤市药 0/5 命中），"
             "不能用来排除任何分子。")
    L.append("- **天然产物预测天然不可靠**。现有模型训练集以合成药为主，"
             "天然产物骨架在适用域之外。本报告给出的分档是**相对上市药的排位**，"
             "不是绝对结论。")
    L.append("- **成分清单来自文献整理**（19 个），不是 SymMap 全量映射"
             "（SymMap 批量下载不含中药-成分关系表）。完整成分需 TCMSP。")
    L.append("\n---")
    L.append(f"\n*数据来源：SymMap 2.0（中药/天然产物）· ChEMBL（参考分布）· "
             f"TDC（规则验证）｜全部数字可由 `run_all.py` 重算*")

    OUT_MD.write_text("\n".join(L), encoding="utf-8")
    print(f"  报告 -> {OUT_MD}")
    print(f"  数据 -> {OUT_CSV}")
    print(f"  总用时 {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
