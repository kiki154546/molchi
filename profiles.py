"""
给药途径画像 + 多目标评估
=========================

核心问题：**同一个分子，做口服和做注射，标准完全不同。**

一个 logS = -4.5 的分子：
  - 口服：溶解度差，吸收受限，是大问题
  - 注射：只要能配成溶液就行，溶解度要求更苛刻但方向不同
  - 外用：几乎不关心

本模块把"给药途径"作为评估的第一等公民。
不给出跨途径的"通用评分"——那种评分没有意义。

设计对应项目里的两条原则：
1. 标签而非分数（本模块的罚杆只用于分档，粒度很粗：A/B/C/D 四档）
2. 决策后置（输出"适合什么途径"，不是"这个分子好不好"）
"""

from __future__ import annotations

from typing import Any

from rdkit import Chem

import admet as _admet


# ---------------------------------------------------------------------------
# 途径画像定义
# ---------------------------------------------------------------------------
# 每个途径包含：
#   label      中文名
#   focus      这条途径最看重什么（一句话，给使用者看）
#   penalties  扣分项列表：(指标键, 判定函数, 扣几杆, 说明)
#   notes      该途径特有的注意事项

def _pen_logs_below(threshold: float):
    return lambda p, a: a["A_absorption"]["esol"]["logS"] < threshold

def _pen_logs_above(threshold: float):
    return lambda p, a: a["A_absorption"]["esol"]["logS"] > threshold

def _pen_gt(key: str, threshold: float):
    return lambda p, a: p[key] > threshold

def _pen_lt(key: str, threshold: float):
    return lambda p, a: p[key] < threshold

def _pen_between(key: str, lo: float, hi: float):
    return lambda p, a: not (lo <= p[key] <= hi)


ROUTE_PROFILES: dict[str, dict[str, Any]] = {

    # ---------------- 口服 ----------------
    "oral": {
        "label": "口服",
        "focus": "过五关：溶得开、渗得进、不被首过效应吃掉",
        "penalties": [
            ("水溶性",       _pen_logs_below(-4.0), 3, "ESOL logS < -4，吸收会受限"),
            ("极性表面积",   _pen_gt("TPSA", 140),  2, "TPSA > 140，渗透性差"),
            ("分子量",       _pen_gt("MW", 500),    2, "MW > 500"),
            ("亲脂性",       _pen_gt("LogP", 5),    2, "LogP > 5，溶解度与脱靶风险上升"),
            ("氢键供体",     _pen_gt("HBD", 5),     1, "HBD > 5"),
            ("可旋转键",     _pen_gt("RotBonds", 10), 1, "RotBonds > 10"),
            ("可合成性",     lambda p, a: (p.get("SAscore") or 0) > 6, 1, "SAscore > 6"),
            # v0.10.0 新增：渗透性。
            # 起因：红景天苷（TPSA 119.6、HBD 5）零罚杆拿口服 A 档，但同一份 ADMET 里
            # Caco-2 判的是 medium —— 口服画像此前**完全没用渗透性判断**。
            # 只加 medium 这一档：low 必然由 TPSA>140 或 HBD>5 触发，那两项已有罚杆，
            # 再加会重复计分（本文件的相关性去重原则）。
            ("渗透性",       lambda p, a: a["A_absorption"]["caco2"]["level"] == "medium",
             1, "Caco-2 渗透性提示：中等（TPSA 90–140 或 HBD 3–5，被动扩散受限）"),
        ],
        "notes": "口服是最苛刻的途径。任何一项严重超标都会实际影响生物利用度。",
    },

    # ---------------- 静脉注射 ----------------
    "iv": {
        "label": "静脉注射",
        "focus": "配得成溶液、稳定、不溶血——渗透性不重要",
        "penalties": [
            ("水溶性",       _pen_logs_below(-5.0), 3, "logS < -5，注射液配不出来"),
            ("水溶性",       _pen_logs_below(-4.0), 2, "logS < -4，需要增溶手段"),
            # 校准补充：初版只卡 logS，导致棕榈酸（LogP 5.55 的长链脂肪酸）被判 A 档。
            # 真实情况是这类物质常温下是油/蜡状，根本配不成注射液。
            # 规则看不见"它是油"，只能用 LogP 做代理指标。
            ("亲脂性",       _pen_gt("LogP", 6),    2, "LogP > 6，多为油状/蜡状，难配成水溶液"),
            ("亲脂性",       _pen_gt("LogP", 5),    1, "LogP > 5，配制需增溶或乳化"),
            ("分子量",       _pen_gt("MW", 1000),   1, "MW > 1000"),
        ],
        "notes": "注射途径不关心渗透性和 BBB。本规则集无法判断油状/蜡状、溶血性、刺激性，需实验确认。",
    },

    # ---------------- 中枢神经 ----------------
    "cns": {
        "label": "中枢神经",
        "focus": "必须过血脑屏障：小、不太极性、别太多氢键",
        "penalties": [
            ("极性表面积",   _pen_gt("TPSA", 90),   3, "TPSA > 90，难透 BBB"),
            ("分子量",       _pen_gt("MW", 450),    2, "MW > 450，难透 BBB"),
            ("氢键供体",     _pen_gt("HBD", 3),     2, "HBD > 3，难透 BBB"),
            ("亲脂性",       _pen_between("LogP", 1.0, 5.0), 1, "LogP 不在 1–5 区间"),
            ("可旋转键",     _pen_gt("RotBonds", 8), 1, "RotBonds > 8"),
        ],
        "notes": "CNS 药物还有 P-gp 外排问题，本规则集覆盖不了，需专门评估。",
    },

    # ---------------- 外用/透皮 ----------------
    "topical": {
        "label": "外用/透皮",
        "focus": "适度亲脂才能穿过角质层，但不能太油",
        "penalties": [
            ("亲脂性",       _pen_between("LogP", 1.0, 4.0), 2, "LogP 不在 1–4 区间（透皮最佳区间）"),
            ("分子量",       _pen_gt("MW", 500),    1, "MW > 500，透皮困难"),
            ("极性表面积",   _pen_gt("TPSA", 120),  1, "TPSA > 120"),
        ],
        "notes": "外用对外观/稳定性/刺激性要求高，本规则集未覆盖。",
    },
}


# 与途径无关的通用风险项（任何途径都要看）
# v0.11.0：PAINS 已移除。
# 原因：PAINS 是**体外实验干扰**标志（荧光、聚集、共价、螯合），不是 PK/剂型属性。
# 它曾被当 common 罚项 −1 计入每条途径，导致口服分档被化学过滤规则污染
# （三视角评审实测：某分子 oral 罚杆 2 = 渗透性 1 + PAINS 1，剥离后应读 A 档）。
# 原始设计原则本来就写着"PAINS 是标签，不是过滤器"——这里是把实现改回原则。
#
# v0.14.0：按**实测判别力**重排权重，修正证据倒挂。
# 旧权重：hERG 1、肝毒性 2、致突变 2 —— 最弱的规则罚分最高。
#   实测（TDC 真实标注 + 外部队列）：
#     hERG     模型 AUC 0.882 / MCC 0.548，规则 high 档 sens 0.275
#     肝毒性   规则 sens 0.169 / MCC 0.244，5 个肝毒性撤市名药 0/5 命中
#     致突变   规则 sens 0.349 / MCC 0.283
# 谁判别力强谁罚得多：hERG 2，其余各 1。
COMMON_PENALTIES = [
    ("hERG",        lambda p, a, m: a["T_toxicity"]["herg"]["level"] == "high", 2,
     "hERG 三要素齐备（规则 sens 0.275；模型 AUC 0.882，全链最强端点）"),
    ("肝毒性警报",   lambda p, a, m: a["T_toxicity"]["hepatotox"]["has_alert"], 1,
     "肝毒性结构警报（规则 sens 0.169，5 个撤市名药 0/5 命中——弱信号）"),
    ("致突变警报",   lambda p, a, m: a["T_toxicity"]["mutagen"]["has_alert"], 1,
     "致突变结构警报（规则 sens 0.349——弱信号）"),
]


# ---------------------------------------------------------------------------
# 相关性去重（根因合并）
# ---------------------------------------------------------------------------
# 问题：参数之间不独立，同一个缺点会被反复扣分。
# 方法：在 398 个已上市小分子上实测共现率（见 output/calib_corr.json，
#       自建脚本 _calib_corr.py，2026-11-23）：
#
#     P(水溶性 | 亲脂性) = 24/24  = 1.00
#     P(水溶性 | 分子量) = 22/26  = 0.85
#     P(水溶性 | hERG)   = 54/58  = 0.93   ← 跨类别，刻意不合并，见下
#
# 根因：ESOL 溶解度 logS = 0.16 - 0.63*LogP - 0.0062*MW + ...
#       水溶性是 LogP / MW 的**算术回声**，不是独立问题。
#       而它是口服画像里罚杆最重的一项（3 杆），重复计分影响最大。
#
# 处理：把 {水溶性, 亲脂性, 分子量} 合并成一个「溶解-亲脂-尺寸」根因，
#       取其中最大罚杆，而不是相加。
#
# 为什么 hERG 不并进来：hERG 是**安全性终点**，有独立的三要素规则；把它
#       折进亲脂性会掩盖心脏毒性信号。宁可多标一次，不可漏标——这是
#       DiscoVerse「优先召回」的选择。hERG 与水溶性的共现只在标签里注明。
_CORRELATED_GROUPS: list[set[str]] = [
    {"水溶性", "亲脂性", "分子量"},
]


def _root_causes(penalties: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """把相关性高的罚杆项合并成根因，每个根因只计一次（取最大罚杆）。"""
    remaining = list(penalties)
    out: list[dict[str, Any]] = []

    for group in _CORRELATED_GROUPS:
        hit = [p for p in remaining if p["item"] in group]
        if len(hit) >= 2:
            top = max(hit, key=lambda x: x["penalty"])
            out.append({
                "root": top["item"],
                # 同名项（如 iv 画像里 logS<-5 与 logS<-4 两条）会出现多次，报出时去重
                "items": list(dict.fromkeys(p["item"] for p in hit)),
                "penalty": top["penalty"],
                "sum_if_double_counted": sum(p["penalty"] for p in hit),
                "reasons": list(dict.fromkeys(p["reason"] for p in hit)),
                "merged": True,
            })
            remaining = [p for p in remaining if not any(p is h for h in hit)]

    for p in remaining:
        out.append({
            "root": p["item"],
            "items": [p["item"]],
            "penalty": p["penalty"],
            "sum_if_double_counted": p["penalty"],
            "reasons": [p["reason"]],
            "merged": False,
        })
    return out


# ---------------------------------------------------------------------------
# 分档线：固定 vs 按年代校准
# ---------------------------------------------------------------------------
# 固定线（原始设计，凭经验）：0→A, ≤2→B, ≤4→C, >4→D
# 问题是它没有依据，而且不随年代变化。实测 3417 个已上市药：
#     oral    D 档占 18.7%，其中 2010+ 上市药占 33.4%
#     cns     D 档占 36.1%，其中 2010+ 上市药占 55.0%
# 三分之一的现代口服药被判"不适合口服"——这些都是在售的药。
#
# 校准线用已上市药自己的罚杆分布定分位：
#     A ≤ P50, B ≤ P80, C ≤ P95, D > P95
# 这样 "D" 的含义变成「比 95% 的同代上市药还差」，就是"标准杆"的落地。
FIXED_CUTOFFS: dict[str, int] = {"a_max": 0, "b_max": 2, "c_max": 4}

_CUTOFF_PATH = None          # 延迟构造：_Path 在文件后部才导入
_CUTOFFS: dict | None = None


def _cutoff_table(frame: str) -> dict[str, dict] | None:
    """取某年代的分档线表；frame='fixed' 或加载失败时返回 None。"""
    global _CUTOFFS
    if frame in ("fixed", "", None):
        return None
    if _CUTOFFS is None:
        try:
            path = _CUTOFF_PATH or (_Path(__file__).parent / "data" / "tier_cutoffs_era.json")
            _CUTOFFS = _json.loads(path.read_text(encoding="utf-8")).get("frames", {})
        except Exception:
            _CUTOFFS = {}
    return _CUTOFFS.get(frame)


def _tier(total: int, cut: dict[str, int] | None = None) -> tuple[str, str]:
    c = cut or FIXED_CUTOFFS
    if total <= c["a_max"]:
        return "A", "suitable"
    if total <= c["b_max"]:
        return "B", "suitable"
    if total <= c["c_max"]:
        return "C", "borderline"
    return "D", "unsuitable"


# ---------------------------------------------------------------------------
# 评估
# ---------------------------------------------------------------------------

def evaluate(
    mol: Chem.Mol,
    route: str = "oral",
    pains_flag: str | None = None,
    props: dict[str, float] | None = None,
    calibration: str = "fixed",
) -> dict[str, Any]:
    """
    按指定给药途径评估一个分子。

    返回：
        verdict   suitable / borderline / unsuitable
        tier      A / B / C / D（A 最好，D 最差）
        penalties 扣分明细（每项含原因）
        route     使用的途径
        focus     该途径最看重什么

    注意：**tier 只用于分档，不是分子好坏的绝对判断。**
    D 档的分子换个途径可能是 A 档。
    """
    if route not in ROUTE_PROFILES:
        raise ValueError(f"未知给药途径：{route}。可选：{list(ROUTE_PROFILES.keys())}")

    prof = ROUTE_PROFILES[route]
    p = props or _admet.base_props(mol)
    a = _admet.full_admet(mol)
    a["_pains_flag"] = pains_flag

    penalties: list[dict[str, Any]] = []

    # 途径特有项
    for name, fn, cost, reason in prof["penalties"]:
        try:
            if fn(p, a):
                penalties.append({"item": name, "penalty": cost,
                                  "reason": reason, "scope": route})
        except Exception:
            continue

    # 通用风险项
    for name, fn, cost, reason in COMMON_PENALTIES:
        try:
            if fn(p, a, mol):
                penalties.append({"item": name, "penalty": cost,
                                  "reason": reason, "scope": "common"})
        except Exception:
            continue

    roots = _root_causes(penalties)
    total_raw = sum(x["penalty"] for x in penalties)
    total = sum(r["penalty"] for r in roots)

    table = _cutoff_table(calibration)
    cut = (table or {}).get(route) if table else None

    tier, verdict = _tier(total, cut)
    tier_raw, _ = _tier(total_raw, cut)

    # 绝对约束（hard_limits）：与分档线无关的硬门槛。
    # 为什么需要：分档线是按上市药分位定的，是**相对位置**。给某一类分子加罚杆后
    # 重算分位，门槛会同步上移，相对位置不变——针对性修正被校准吸收。
    # 例：红景天苷（葡萄糖苷）加了渗透性罚杆后仍是 A 档，因为 A 门槛也涨了 1。
    # 所以绝对约束必须单独报，不能用分档表达。
    hard: list[str] = []
    esol = a["A_absorption"]["esol"]
    caco = a["A_absorption"]["caco2"]["level"]
    if route == "oral":
        if caco in ("medium", "low"):
            hard.append(f"渗透性受限（Caco-2={caco}）")
        if esol["logS"] < -5:
            hard.append(f"溶解度受限（logS={esol['logS']}）")
        if mol.GetNumHeavyAtoms() > 60:
            hard.append("分子过大，口服吸收挑战")
    elif route == "iv":
        if esol["logS"] < -6:
            hard.append(f"配液困难（logS={esol['logS']}）")

    return {
        "route": route,
        "route_label": prof["label"],
        "focus": prof["focus"],
        "notes": prof["notes"],
        "tier": tier,
        "verdict": verdict,
        "calibration": calibration,
        "cutoff": cut or FIXED_CUTOFFS,
        "total_penalty": total,
        "total_penalty_raw": total_raw,
        "tier_raw": tier_raw,
        "root_causes": roots,
        "hard_limits": hard,
        "hard_limit_note": (
            "tier 是相对同代上市药的分位位置；hard_limits 是不随分位移动的绝对约束。"
            "两者可能打架——打架时以 hard_limits 为准（例如是葡萄糖苷，渗透性受限，"
            "即使 tier 显示 A 也不能认为口服可行）。"
        ),
        "dedup_note": (
            "total_penalty 已做相关性去重（同一根因只计最大罚杆一次）；"
            "total_penalty_raw 是未去重的原始相加值，保留以便对照。"
        ),
        "penalties": penalties,
    }


def compare_routes(
    mol: Chem.Mol,
    pains_flag: str | None = None,
    props: dict[str, float] | None = None,
    calibration: str = "fixed",
) -> dict[str, Any]:  # noqa: D401
    """
    对同一分子跑全部四种给药途径，给出"最适合哪种"的对比。

    这是本模块最有用的输出之一——它直接回答"这分子适合做什么剂型"。
    """
    results = {}
    for r in ROUTE_PROFILES:
        try:
            results[r] = evaluate(mol, r, pains_flag=pains_flag, props=props,
                                  calibration=calibration)
        except Exception as e:
            results[r] = {"error": f"{type(e).__name__}: {e}"}

    # 按 tier 排序（A 最好）
    order = {"A": 0, "B": 1, "C": 2, "D": 3}
    ranked = sorted(
        [(k, v) for k, v in results.items() if "tier" in v],
        key=lambda kv: (order[kv[1]["tier"]], kv[1]["total_penalty"]),
    )

    # best_route 的语义收窄（修正版）：
    # 旧实现无论结果如何都返回一个 best_route——四条途径全是 D 时也不例外
    # （例：伊马替尼四途径全 unsuitable，best_route 仍返回 "cns"）。
    # 那读起来像"推荐做中枢神经剂型"，实际只是"罚杆最少者"，会误导下游。
    # 现在：只有存在非 D 档时才给 best_route，否则显式置 None；
    # 原始最小罚杆途径保留在 least_penalty_route 里，供需要的人自行判读。
    least = ranked[0][0] if ranked else None
    all_unsuitable = bool(ranked) and all(v["tier"] == "D" for _, v in ranked)
    best = None if all_unsuitable else least

    return {
        "best_route": best,
        "best_label": ROUTE_PROFILES[best]["label"] if best else None,
        "calibration": calibration,
        # v0.11.0：跨途径罚杆数**不可比**——每条途径罚的维度不同
        # （oral 罚渗透/溶解度，iv 罚溶解度，cns 罚极性/氢键）。
        # 所以 best_route 只是在"不同尺子的刻度"之间比大小，不能当推荐用。
        "cross_route_penalty_comparable": False,
        "least_penalty_route": least,
        "least_penalty_label": ROUTE_PROFILES[least]["label"] if least else None,
        "all_unsuitable": all_unsuitable,
        "best_route_note": (
            "best_route 为 None 表示所有途径都落在 D 档（unsuitable）。"
            "此时 least_penalty_route 只是罚杆最少的那个，不代表推荐。"
            "**注意**：不同途径罚的维度不同，罚杆数跨途径不可比，"
            "best_route 只能读作'在这些规则下罚杆相对少的途径'，不能读作'推荐剂型'。"
        ),
        "ranking_note": (
            "summary 按 (tier, 罚杆数) 排序，这是呈现顺序，不是推荐顺序。"
            "罚杆数是规则命中项计数，不是评分，不用于跨分子比较。"
        ),
        "disclaimer": (
            "A 档只表示「未触发本规则集的扣分项」，不等于推荐该剂型。"
            "实际剂型选择还要考虑药效学、临床需求、稳定性、生产成本。"
            "规则看不见物理形态（油状/蜡状）、溶血性、刺激性——这些必须实验确认。"
        ),
        "summary": [
            {
                "route": k,
                "label": v["route_label"],
                "tier": v["tier"],
                "verdict": v["verdict"],
                "penalty": v["total_penalty"],
                "top_issues": [r["reasons"][0] for r in v.get("root_causes", v["penalties"])[:3]],
                "hard_limits": v.get("hard_limits", []),
            }
            for k, v in ranked
        ],
        "detail": results,
    }

# ---------------------------------------------------------------------------
# 相对上市药的百分位定位（"标准杆"的数据依据）
# ---------------------------------------------------------------------------
# 参考分布来自 398 个 ChEMBL 已上市小分子（见 data/reference_distribution.json）。
# 要点：上市药的实际中位数远小于 Lipinski 的"及格线"——
#   MW 中位 295（不是 500）、LogP 中位 2.36（不是 5）、RotBonds 中位 4（不是 10）。
# 所以"标准杆"应该参考真实分布，而不是及格线。

import json as _json
from pathlib import Path as _Path

_REF_PATH = _Path(__file__).resolve().parent / "data" / "reference_distribution.json"
_REF: dict[str, dict] | None = None
_ERA_PATH = _REF_PATH.parent / "reference_distribution_era.json"


def _ref(frame: str = "all") -> dict[str, dict]:
    """取某个参考系的分位数表。

    frame:
        legacy      原 398 个样本（有抽样偏差，偏老偏小，仅作对照）
        all         全库 3417 个已上市小分子（默认）
        le_1999     1999 及以前上市
        y2000_2009  2000-2009
        y2010_plus  2010 及以后
        y2015_plus  2015 及以后
    """
    global _REF
    if _REF is None:
        _REF = {"legacy": {}}
        try:
            _REF["legacy"] = _json.loads(_REF_PATH.read_text(encoding="utf-8"))
        except Exception:
            pass
        try:
            era = _json.loads(_ERA_PATH.read_text(encoding="utf-8"))
            _REF.update(era.get("frames", {}))
        except Exception:
            pass
    return _REF.get(frame) or _REF.get("legacy") or {}


# 指标方向：lower=越小越好，higher=越大越好，middle=适中最好
_DIRECTION = {
    "MW": "lower",
    "LogP": "middle",
    "TPSA": "middle",
    "HBD": "lower",
    "HBA": "lower",
    "RotBonds": "lower",
    "logS": "higher",
    "SAscore": "lower",
}

_LABEL = {
    "MW": "分子量", "LogP": "亲脂性(LogP)", "TPSA": "极性表面积",
    "HBD": "氢键供体", "HBA": "氢键受体", "RotBonds": "可旋转键",
    "logS": "溶解度(logS)", "SAscore": "可合成性",
    # 单位消歧（重要）：AromAtoms 是「芳香原子数」，AromaticRings 是「芳环数」，
    # 两者数量级完全不同（伊马替尼：AromAtoms=24 vs AromaticRings=4）。
    # reference_distribution.json 用的是 AromAtoms；若误把 AromaticRings 塞进
    # 分位数表，band 会从 >P90 翻转成 P10-P50，结论直接反掉。
    "AromAtoms": "芳香原子数", "AromaticRatio": "芳香原子占比",
    "AromaticRings": "芳环数", "Rings": "环数", "HeavyAtoms": "重原子数",
    "ChiralCenters": "手性中心数",
}


def _band(r: dict, x: float) -> str:
    """判断 x 落在参考分布的哪个区间。"""
    if x <= r["p10"]:
        return "<=P10"
    if x <= r["p50"]:
        return "P10-P50"
    if x <= r["p90"]:
        return "P50-P90"
    return ">P90"


def percentile_position(
    mol: Chem.Mol,
    props: dict[str, float] | None = None,
    frame: str = "all",
) -> dict[str, Any]:
    """
    把分子放到"已上市药"的分布里，看它处在什么位置。

    这不是判断"好不好"，是回答"它像不像一个上市药"。

    返回每个指标的：
        value   实际值
        band    落在参考分布的哪个区间（<=P10 / P10-P50 / P50-P90 / >P90）
        hint    结合指标方向给出的解读
    """
    ref = _ref(frame)
    if not ref:
        return {"error": "参考分布文件缺失：data/reference_distribution_era.json 或 reference_distribution.json"}

    p = props or _admet.base_props(mol)

    # logS 不在 base_props 里，单独算
    try:
        logs = _admet.esol_solubility(mol, p)["logS"]
    except Exception:
        logs = None

    values = dict(p)
    if logs is not None:
        values["logS"] = logs

    out: dict[str, Any] = {}
    for key, r in ref.items():
        if key not in values or values[key] is None:
            continue
        x = float(values[key])
        band = _band(r, x)
        direction = _DIRECTION.get(key, "middle")

        # 给出方向性解读
        if direction == "lower":
            hint = "偏小（通常有利）" if band in ("<=P10", "P10-P50") else "偏大（需注意）"
        elif direction == "higher":
            hint = "偏高（通常有利）" if band in ("P50-P90", ">P90") else "偏低（需注意）"
        else:  # middle
            hint = "落在常见区间" if band in ("P10-P50", "P50-P90") else "偏离常见区间"

        out[key] = {
            "label": _LABEL.get(key, key),
            "value": round(x, 2),
            "band": band,
            "hint": hint,
            "reference": {"p10": r["p10"], "p50": r["p50"], "p90": r["p90"]},
        }

    # 年代敏感性：同一分子换到 2010+ 参考系，band 会不会变
    recent = _ref("y2010_plus")
    shift: dict[str, dict[str, Any]] = {}
    if recent and frame != "y2010_plus":
        for key, r in ref.items():
            if key not in values or values[key] is None or key not in recent:
                continue
            x = float(values[key])
            b1, b2 = _band(r, x), _band(recent[key], x)
            if b1 != b2:
                shift[key] = {
                    "band": b1, "band_2010_plus": b2,
                    "p90": r["p90"], "p90_2010_plus": recent[key]["p90"],
                }

    n = next(iter(ref.values()), {}).get("n")
    return {
        "reference": f"{n} 个 ChEMBL 已上市小分子（frame={frame}）",
        "frame": frame,
        "n": n,
        "note": "band 表示相对上市药分布的位置，不是好坏判决",
        "positions": out,
        "era_shift": shift,
        "era_note": (
            "era_shift 列出「换到 2010+ 上市药参考系后 band 会变」的指标；"
            "为空表示该分子不受年代影响。已上市药里现代分子更大更油，"
            "用全年代参考系会系统性偏低估计。"
        ),
    }
