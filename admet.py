"""
ADMET 规则引擎（Rules-only，无模型）
=====================================

为什么用规则而不是神经网络模型：
1. 没有 GPU，模型推理慢且要几百 MB 权重
2. 规则可解释、可复算、可质疑——每条都有文献依据
3. 规则输出的是"标签 + 依据"，不是黑箱概率

代价：精度不如专门训练的模型。所有结果都应视为"筛查提示"，不是"预测值"。

纳入的指标（覆盖 A/D/M/E/T 五个维度）：

    吸收 A  ─ ESOL 水溶解度（Delaney 2004）
             ─ 口服吸收综合评估（Lipinski + Veber）
             ─ Caco-2 渗透性提示
    分布 D  ─ 血脑屏障渗透提示（CNS MPO 思路）
             ─ 血浆蛋白结合提示
    代谢 M  ─ CYP450 抑制风险（结构规则）
    排泄 E  ─ 半衰期提示（间接）
    毒性 T  ─ hERG 风险（校准后）
             ─ 肝毒性结构警报
             ─ 致突变结构警报（Ames 类）

所有函数返回 dict，键名统一，值附带判断依据。
"""

from __future__ import annotations

import math
from typing import Any

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors


# ---------------------------------------------------------------------------
# 基础物性（供各规则共用）
# ---------------------------------------------------------------------------

def base_props(mol: Chem.Mol) -> dict[str, float]:
    """计算 ADMET 规则需要的全部基础物性。"""
    heavy = mol.GetNumHeavyAtoms()
    arom_atoms = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    return {
        "MW": float(Descriptors.MolWt(mol)),
        "LogP": float(Crippen.MolLogP(mol)),
        "HBD": float(rdMolDescriptors.CalcNumHBD(mol)),
        "HBA": float(rdMolDescriptors.CalcNumHBA(mol)),
        "TPSA": float(rdMolDescriptors.CalcTPSA(mol)),
        "RotBonds": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "HeavyAtoms": float(heavy),
        "AromAtoms": float(arom_atoms),
        "AromaticRatio": (arom_atoms / heavy) if heavy else 0.0,
    }


# ---------------------------------------------------------------------------
# 1. 吸收（A）
# ---------------------------------------------------------------------------

def esol_solubility(mol: Chem.Mol, props: dict[str, float] | None = None) -> dict[str, Any]:
    """
    ESOL 估算水溶解度（Delaney 2004, J Chem Inf Comput Sci 44:1000-1005）。

    公式：
        logS = 0.16 - 0.63*clogP - 0.0062*MW + 0.066*RB - 0.74*AP
    其中 AP = 芳香原子数 / 重原子数

    单位：log10(mol/L)。判读：
        > -2   易溶
        -4 ~ -2  中等
        < -4   难溶（口服吸收会受限）
    """
    p = props or base_props(mol)
    logs = (0.16
            - 0.63 * p["LogP"]
            - 0.0062 * p["MW"]
            + 0.066 * p["RotBonds"]
            - 0.74 * p["AromaticRatio"])
    if logs >= -2:
        level = "易溶"
    elif logs >= -4:
        level = "中等"
    else:
        level = "难溶"
    return {
        "logS": round(logs, 2),
        "solubility_ug_ml": round(10 ** logs * p["MW"] * 1000, 1),
        "level": level,
        "method": "ESOL (Delaney 2004)",
    }


def oral_absorption(props: dict[str, float]) -> dict[str, Any]:
    """
    口服吸收综合提示（Lipinski 五规则 + Veber 规则 + TPSA）。

    Veber (2002)：RotBonds ≤ 10 且 TPSA ≤ 140 → 大鼠口服生物利用度大概率良好。
    """
    issues = []
    if props["MW"] > 500:
        issues.append("MW>500")
    if props["LogP"] > 5:
        issues.append("LogP>5")
    if props["HBD"] > 5:
        issues.append("HBD>5")
    if props["HBA"] > 10:
        issues.append("HBA>10")
    if props["RotBonds"] > 10:
        issues.append("RotBonds>10（Veber）")
    if props["TPSA"] > 140:
        issues.append("TPSA>140（Veber）")

    if not issues:
        verdict = "good"
    elif len(issues) <= 2:
        verdict = "borderline"
    else:
        verdict = "poor"

    return {
        "verdict": verdict,
        "issues": issues,
        "method": "Lipinski + Veber",
    }


def caco2_permeability(props: dict[str, float]) -> dict[str, Any]:
    """
    Caco-2 渗透性定性提示（经验规则，非模型预测）。

    依据：TPSA < 90 且 HBD ≤ 3 通常渗透性较好；TPSA > 140 通常差。
    """
    tpsa, hbd, mw = props["TPSA"], props["HBD"], props["MW"]
    if tpsa > 140 or hbd > 5:
        level = "low"
    elif tpsa < 90 and hbd <= 3 and mw < 500:
        level = "high"
    else:
        level = "medium"
    return {
        "level": level,
        "basis": f"TPSA={tpsa:.0f}, HBD={hbd:.0f}, MW={mw:.0f}",
        "method": "经验规则（非模型）",
    }


# ---------------------------------------------------------------------------
# 2. 分布（D）
# ---------------------------------------------------------------------------

def bbb_permeability(props: dict[str, float]) -> dict[str, Any]:
    """
    血脑屏障渗透提示（参考 Pfizer CNS MPO 的思路，简化为定性判断）。

    CNS MPO (Wager 2010) 的六个参数里，这里用得到的是：
        TPSA ≤ 90、HBD ≤ 3、MW ≤ 450、LogP 1–3
    """
    tpsa, hbd, mw, logp = props["TPSA"], props["HBD"], props["MW"], props["LogP"]

    if tpsa <= 90 and hbd <= 3 and mw <= 450 and 1 <= logp <= 4:
        level = "likely"
    elif tpsa > 120 or hbd > 5 or mw > 500:
        level = "unlikely"
    else:
        level = "possible"

    return {
        "level": level,
        "basis": f"TPSA={tpsa:.0f}, HBD={hbd:.0f}, MW={mw:.0f}, LogP={logp:.1f}",
        "method": "CNS MPO 思路（Wager 2010）",
    }


def plasma_protein_binding(props: dict[str, float]) -> dict[str, Any]:
    """
    血浆蛋白结合倾向（定性）。

    高结合（>90%）常见于：高亲脂（LogP>4）、含羧酸、多环。
    低结合常见于：低亲脂、高极性。
    """
    logp = props["LogP"]
    if logp > 4.5:
        level = "high"
    elif logp < 1:
        level = "low"
    else:
        level = "medium"
    return {
        "level": level,
        "basis": f"LogP={logp:.1f}",
        "method": "经验规则（非模型）",
    }


# ---------------------------------------------------------------------------
# 3. 代谢（M）
# ---------------------------------------------------------------------------

# CYP 抑制的结构提示。
# v1 用宽泛 SMARTS，在 398 个上市药上 CYP2D6 命中 56.8%、CYP3A4 命中 54.3%——
# 过半上市药都被标记，说明规则没有区分度，等于噪声。
# v2 改为"多条件同时满足"，并把 CYP3A4 降到只在高亲脂时提示。
_BASIC_N_CYP = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N-C=O);!$(N-S=O);!$(N=*)]")
_CARBOXYLIC = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")


def cyp_inhibition(mol: Chem.Mol, props: dict[str, float]) -> dict[str, Any]:
    """
    CYP450 抑制风险提示（v2 校准版）。

    **重要**：这不是 CYP 抑制的定量预测。真正的抑制需要实测 IC50。
    这里只标记"多个结构要素同时具备"的分子，用于提示"值得实测"。

    v2 规则（每条都要求多要素同时满足，以压低假阳性）：
        CYP2D6：碱性氮 + 芳香环 + LogP>2
        CYP2C9：羧酸 + LogP>2
        CYP3A4：仅 LogP>5 时提示（结构 SMARTS 已废弃，区分度太低）
    """
    hits: dict[str, list[str]] = {}

    has_basic_n = mol.HasSubstructMatch(_BASIC_N_CYP)
    has_arom = props["AromaticRatio"] > 0
    logp = props["LogP"]

    if has_basic_n and has_arom and logp > 3:
        hits["CYP2D6"] = ["碱性氮 + 芳香环 + LogP>3"]

    if mol.HasSubstructMatch(_CARBOXYLIC) and logp > 2:
        hits["CYP2C9"] = ["羧酸 + LogP>2"]

    if logp > 5:
        hits["CYP3A4"] = ["高亲脂（LogP>5）"]

    return {
        "risk_isoforms": hits,
        "has_risk": bool(hits),
        "method": "多要素结构提示（v2 校准，非预测，需实测确认）",
        "validation": {
            "dataset": "TDC Veith CYP 抑制（各 12k–13k 化合物）",
            "CYP3A4": {"sens": 0.142, "spec": 0.933, "bal_acc": 0.538, "mcc": 0.124},
            "CYP2D6": {"sens": 0.476, "spec": 0.851, "bal_acc": 0.664, "mcc": 0.316},
            "CYP2C9": {"sens": 0.021, "spec": 0.956, "bal_acc": 0.488, "mcc": -0.058},
            "verdict": "CYP3A4 弱、CYP2D6 中、CYP2C9 无效（MCC 为负）",
            "note": "CYP2C9 规则比随机还差，其阳性信号不应被使用。",
        },
    }


# ---------------------------------------------------------------------------
# 4. 毒性（T）
# ---------------------------------------------------------------------------

# 已知的肝毒性结构警报（参考药物化学中的经典结构警报列表）
_HEPATO_ALERTS = [
    ("芳香硝基",     "[$([NX3](=O)=O),$([NX3+](=O)[O-])]"),
    ("苯胺类",       "[c][NX3;H2,H1][c]"),
    ("肼/酰肼",      "[NX3][NX3]"),
    ("环氧化物",     "[OX2r3]"),
    ("硫代酰胺",     "[CX3](=S)[NX3]"),
    ("醌类",         "O=C1C=CC(=O)C=C1"),
]

# 致突变（Ames 阳性）结构警报。
# v1 含"芳香胺"和"Michael 受体"两条宽泛规则，在 398 个上市药上命中 27.4%——
# 四分之一上市药被标记，区分度不足。v2 删除这两条，只保留强警报。
_AMES_ALERTS = [
    ("芳香硝基",     "[$([NX3](=O)=O),$([NX3+](=O)[O-])]"),
    ("氮芥",         "[NX3](CCCl)CCCl"),
    ("环氧化物",     "[OX2r3]"),
    ("偶氮",         "[NX2]=[NX2]"),
]


def _compile_alerts(alerts: list[tuple[str, str]]) -> list[tuple[str, Chem.Mol]]:
    out = []
    for name, sma in alerts:
        m = Chem.MolFromSmarts(sma)
        if m is not None:
            out.append((name, m))
    return out


_HEPATO_COMPILED = _compile_alerts(_HEPATO_ALERTS)
_AMES_COMPILED = _compile_alerts(_AMES_ALERTS)


def hepatotoxicity_alerts(mol: Chem.Mol) -> dict[str, Any]:
    """肝毒性结构警报（经典毒效团，**未经区分度验证**）。

    验证结果（2026-11-23）：338 个撤市药 vs 3417 个在售药
        撤市 7.7% / 在售 6.3%，p=0.305 —— **无区分度**。
    更硬的证据：5 个因肝毒性撤市的名药全部未命中——
        特罗格列酮、溴芬酸、希美加群、罗美昔布、西他生坦。

    原因：本列表是苯胺/硝基/肼/环氧化物/硫代酰胺/醌等**经典毒效团**，
    而真实世界肝毒性多为代谢性/特异质性（色满环、脒基等不在列表里）。

    **所以：命中不等于有肝毒性，未命中更不等于安全。不得作为排除依据。**
    """
    hits = [name for name, pat in _HEPATO_COMPILED if mol.HasSubstructMatch(pat)]
    return {
        "alerts": hits,
        "has_alert": bool(hits),
        "method": "结构警报（经典毒效团，未经判别力验证）",
        "validation": {
            "dataset": "TDC DILI（475 个药，正例 49.7%）",
            "sens": 0.169, "spec": 0.975, "bal_acc": 0.572, "mcc": 0.244,
            "verdict": "弱信号：只抓到 16.9% 的 DILI 阳性",
            "withdrawn_check": {"withdrawn_rate": 0.077, "approved_rate": 0.063, "p": 0.305},
            "known_misses": ["特罗格列酮", "溴芬酸", "希美加群", "罗美昔布", "西他生坦"],
            "note": "灵敏度太低，不能用于排除；命中只说明含经典毒效团。",
        },
    }


def mutagenicity_alerts(mol: Chem.Mol) -> dict[str, Any]:
    """致突变结构警报（Ames 类）。同样只是提示，不是结论。

    验证结果：撤市 3.6% / 在售 3.1%，p=0.63 —— **无区分度**。
    Ames 阳性毒效团只是一个窄子集，抓不到多数真实致突变机制。
    """
    hits = [name for name, pat in _AMES_COMPILED if mol.HasSubstructMatch(pat)]
    return {
        "alerts": hits,
        "has_alert": bool(hits),
        "method": "结构警报（未验证判别力，需实测）",
        "validation": {
            "dataset": "TDC Ames（7278 个化合物，正例 54.6%）",
            "sens": 0.349, "spec": 0.894, "bal_acc": 0.621, "mcc": 0.283,
            "verdict": "弱信号：只抓到 34.9% 的 Ames 阳性",
            "withdrawn_check": {"withdrawn_rate": 0.036, "approved_rate": 0.031, "p": 0.63},
            "note": "灵敏度低，命中只说明含经典毒效团；未命中不代表安全。",
        },
    }


def herg_risk(mol: Chem.Mol, props: dict[str, float]) -> dict[str, Any]:
    """
    hERG 阻断风险提示（校准版）。

    **v1 规则（LogP>3 且有碱性氮）在 398 个上市药上命中 20.1%，明显过宽。**
    本版收紧为三条同时满足：
        1. LogP > 3.5
        2. 存在碱性氮（三价、非酰胺/磺酰胺/亚胺）
        3. 至少一个芳香环

    依据：hERG 结合通常需要"疏水口袋 + 阳离子中心 + 芳香堆积"三要素
    （参见 Mitcheson 2000, PNAS 97:12329 的结构基础研究）。

    命中只表示"具备三个结构要素，值得实测"，不表示"一定会阻断 hERG"。
    """
    basic_n = mol.GetSubstructMatches(_BASIC_N)
    has_arom = props["AromaticRatio"] > 0

    cond_logp = props["LogP"] > 3.5
    cond_n = len(basic_n) > 0
    cond_arom = has_arom

    n_met = sum([cond_logp, cond_n, cond_arom])
    if n_met == 3:
        level = "high"
    elif n_met == 2:
        level = "medium"
    else:
        level = "low"

    return {
        "level": level,
        "criteria_met": n_met,
        "detail": {
            "LogP>3.5": cond_logp,
            "has_basic_N": cond_n,
            "has_aromatic_ring": cond_arom,
        },
        "method": "三要素规则（Mitcheson 2000 结构基础）",
        "validation": {
            "dataset": "TDC hERG（655 个化合物，正例 68.9%）",
            "threshold_high": {"sens": 0.275, "spec": 0.946, "bal_acc": 0.611, "mcc": 0.253},
            "threshold_medium": {"sens": 0.692, "spec": 0.564, "bal_acc": 0.628, "mcc": 0.243},
            "verdict": "弱信号；medium 档灵敏度尚可但特异度低，high 档反之",
            "withdrawn_check": {"overall_p": 0.681, "le_1999_p": "<0.05"},
            "known_cases": {"特非那定": "high ✓", "阿司咪唑": "high ✓", "西沙必利": "medium ✗"},
            "note": "两档都不能单独作为阻断判断；需实测 IC50。",
        },
    }


# 碱性氮 SMARTS 与 server.py 保持一致
_BASIC_N = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N-C=O);!$(N-S=O);!$(N=*)]")
assert _BASIC_N is not None, "碱性氮 SMARTS 语法错误"


# ---------------------------------------------------------------------------
# 5. 汇总
# ---------------------------------------------------------------------------

def full_admet(mol: Chem.Mol) -> dict[str, Any]:
    """
    跑完整 ADMET 规则集，返回结构化结果。

    注意：所有结果都是**规则命中**，不是**模型预测**。
    判读时请把每个值当成"筛查提示"。
    """
    props = base_props(mol)
    return {
        "_meta": {
            "method": "rules-only",
            "disclaimer": "全部为规则/结构警报输出，非定量预测。实验确认前不可作为结论。",
        },
        "props": {k: round(v, 2) for k, v in props.items()},
        "A_absorption": {
            "esol": esol_solubility(mol, props),
            "oral": oral_absorption(props),
            "caco2": caco2_permeability(props),
        },
        "D_distribution": {
            "bbb": bbb_permeability(props),
            "ppb": plasma_protein_binding(props),
        },
        "M_metabolism": {
            "cyp": cyp_inhibition(mol, props),
        },
        "T_toxicity": {
            "herg": herg_risk(mol, props),
            "hepatotox": hepatotoxicity_alerts(mol),
            "mutagen": mutagenicity_alerts(mol),
        },
    }


def admet_tags(mol: Chem.Mol, result: dict[str, Any] | None = None) -> list[str]:
    """
    从 ADMET 结果生成标签列表（供 assess_molecules 使用）。

    标签措辞刻意保守——用"提示/风险"而不是"阳性/阴性"。
    """
    r = result or full_admet(mol)
    tags: list[str] = []

    # 吸收
    esol = r["A_absorption"]["esol"]
    if esol["level"] == "难溶":
        tags.append(f"水溶性差（ESOL logS={esol['logS']}）")

    oral = r["A_absorption"]["oral"]
    if oral["verdict"] == "poor":
        tags.append("口服吸收风险（违反多项 Lipinski/Veber）")

    caco = r["A_absorption"]["caco2"]
    if caco["level"] == "low":
        tags.append("Caco-2 渗透性提示：低")

    # 分布
    # 注意：血脑屏障是**属性**不是**风险**——能不能进脑，取决于适应症。
    # 所以 BBB 结果只留在结构化数据里（D_distribution.bbb），不转成标签。
    ppb = r["D_distribution"]["ppb"]
    if ppb["level"] == "high":
        tags.append("血浆蛋白结合倾向：高")

    # 代谢
    cyp = r["M_metabolism"]["cyp"]
    if cyp["has_risk"]:
        isos = "、".join(cyp["risk_isoforms"].keys())
        tags.append(f"CYP 抑制结构提示（{isos}，需实测）")

    # 毒性
    # hERG：只有三要素齐备（high）才产标签。
    # 校准发现 medium（2/3）在上市药上命中 47.2%，作为标签没有区分度，
    # 但结构化数据里仍保留该等级，供上层自行判断。
    h = r["T_toxicity"]["herg"]
    if h["level"] == "high":
        tags.append("hERG 风险提示（三要素齐备，需实测）")

    ht = r["T_toxicity"]["hepatotox"]
    if ht["has_alert"]:
        tags.append(f"肝毒性结构警报（{'、'.join(ht['alerts'])}）")

    mu = r["T_toxicity"]["mutagen"]
    if mu["has_alert"]:
        tags.append(f"致突变结构警报（{'、'.join(mu['alerts'])}）")

    return tags
