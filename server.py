"""
AIDD MCP Server — AI 辅助药物发现工具集
=========================================

设计原则（来自 2026-11 五篇文献精读）：
1. LLM 只编排，不算数 —— 本 server 只做确定性计算，所有数字可复现
2. 可追溯 —— 每个结果带工具名、版本、时间戳、输入统计
3. 贴标签而非打分 —— 输出是"这分子有什么特征"，不是"这分子值几分"
4. 分层 —— 第一层硬门槛（廉价、确定），第二层描述（稍贵），第三层留给上层评审

启动方式（stdio）：
    python server.py
"""

from __future__ import annotations

import json
import time
from datetime import datetime
from pathlib import Path
from typing import Any

from mcp.server.mcpserver import MCPServer

import admet as _admet

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.MolStandardize import rdMolStandardize

# SAscore（可合成性）不在 rdkit.Chem 里，而在 Contrib/SA_Score 下，需要手动加路径。
# 数据文件 fpscores.pkl.gz 随 RDKit 一起发行，无需额外下载。
import sys as _sys
import rdkit as _rdkit_pkg

_SA_DIR = Path(_rdkit_pkg.__file__).parent / "Contrib" / "SA_Score"
_sys.path.insert(0, str(_SA_DIR))
try:
    import sascorer as _sascorer
    _HAS_SASCORE = True
except Exception:
    _sascorer = None
    _HAS_SASCORE = False

# RDKit 的默认日志会往 stderr 打大量解析错误，MCP stdio 下要压掉
RDLogger.DisableLog("rdApp.*")

VERSION = "0.15.0"

# 可及性查询的内存缓存：InChIKey -> 查询结果。避免同一分子反复打 EBI。
_AVAIL_CACHE: dict[str, dict[str, Any]] = {}
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "output"

for _d in (DATA_DIR, OUT_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# MCP 工具标注（ToolAnnotations）
# ---------------------------------------------------------------------------
# 为什么要有：宿主（如 DSH）在调用工具前，需要知道它会不会改东西、会不会联网，
# 才能决定是否提醒用户。没有标注时，宿主只能当所有工具都是"可能有副作用"。
#
# 标注原则是**如实**：
#   READ        只计算/查本地数据，不写任何文件
#   WRITE_LOCAL 会写 CSV 到 output/（不改用户其它数据，可重复执行）
#   NET         会访问外部网络（ChEMBL 等），结果可能随外部变化
from mcp.types import ToolAnnotations as _ToolAnnotations

_ANN_READ = _ToolAnnotations(
    read_only_hint=True, destructive_hint=False,
    idempotent_hint=True, open_world_hint=False)
_ANN_WRITE_LOCAL = _ToolAnnotations(
    read_only_hint=False, destructive_hint=False,
    idempotent_hint=True, open_world_hint=False)
_ANN_NET = _ToolAnnotations(
    read_only_hint=True, destructive_hint=False,
    idempotent_hint=False, open_world_hint=True)

mcp = MCPServer("aidd")


# ----------------------------------------------------------------------------
# 内部工具函数
# ----------------------------------------------------------------------------

def _now() -> str:
    return datetime.now().isoformat(timespec="seconds")


def _envelope(tool: str, data: Any, **extra: Any) -> str:
    """统一返回信封。带 tool/version/ts，保证可追溯。"""
    payload = {
        "ok": True,
        "tool": tool,
        "version": VERSION,
        "ts": _now(),
        **extra,
        "data": data,
    }
    return json.dumps(payload, ensure_ascii=False, indent=2)


def _err(tool: str, message: str, **extra: Any) -> str:
    payload = {
        "ok": False,
        "tool": tool,
        "version": VERSION,
        "ts": _now(),
        "error": message,
        **extra,
    }
    return json.dumps(payload, ensure_ascii=False, indent=2)


def _split_smiles(raw: str) -> list[str]:
    """把用户粘贴的文本切成 SMILES 列表。支持换行 / 逗号 / 分号分隔。"""
    if not raw:
        return []
    out: list[str] = []
    for line in raw.replace("\r", "\n").split("\n"):
        for tok in line.replace(";", ",").split(","):
            tok = tok.strip()
            if tok and not tok.startswith("#"):
                out.append(tok)
    return out


def _resolve_path(p: str) -> Path:
    """相对路径先查 data，再查 output；绝对路径必须在两目录之内。"""
    path = Path(p)
    if not path.is_absolute():
        for base in (DATA_DIR, OUT_DIR):
            cand = base / path
            if cand.exists() and cand.is_file():
                return cand.resolve()
        raise FileNotFoundError(f"在 data 和 output 里都找不到：{p}")
    path = path.expanduser().resolve()
    if not any(path == d or d in path.parents for d in (DATA_DIR, OUT_DIR)):
        raise ValueError(f"只能读写 {DATA_DIR} 或 {OUT_DIR} 里的文件：{path}")
    if not path.exists() or not path.is_file():
        raise FileNotFoundError(f"文件不存在：{path}")
    return path


# 标准化的三个器：去盐 / 中和 / 互变异构（互变异构默认关闭，避免改变身份）
_UNCHARGER = rdMolStandardize.Uncharger()
_TAUTOMER = rdMolStandardize.TautomerEnumerator()


def _standardize_one(smi: str, do_tautomer: bool = False) -> dict[str, Any]:
    """
    单分子标准化。返回 dict，含原/新 SMILES、InChIKey、是否改变。
    不做"猜测"——解析失败就是失败，不尝试修复。
    """
    rec: dict[str, Any] = {"input": smi, "ok": False}
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        rec["error"] = "SMILES 解析失败"
        return rec

    try:
        # 1) 去盐：保留最大片段
        #    注意：新版 RDKit 的签名是 FragmentParent(mol, params=None, skipStandardize=False)
        #    不接受 charge / allow_charge 参数（老教程里常见，已经废弃）
        mol = rdMolStandardize.FragmentParent(mol)
        # 2) 中和
        mol = _UNCHARGER.uncharge(mol)
        # 3) 可选互变异构规范化
        if do_tautomer:
            mol = _TAUTOMER.Canonicalize(mol)

        canon = Chem.MolToSmiles(mol, canonical=True)
        inchikey = ""
        try:
            inchikey = Chem.MolToInchiKey(mol)
        except Exception:
            pass

        rec.update({
            "ok": True,
            "smiles": canon,
            "inchikey": inchikey,
            "changed": canon != smi,
        })
    except Exception as e:  # noqa: BLE001
        rec["error"] = f"标准化异常：{type(e).__name__}: {e}"
    return rec


# PAINS 目录是模块级只读对象，建一次即可
def _build_pains_catalog() -> FilterCatalog:
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    return FilterCatalog(params)


_PAINS = _build_pains_catalog()


# 碱性氮 SMARTS：三价氮、非酰胺、非磺酰胺、非亚胺。用于 hERG 风险启发式。
# 注意 SMARTS 括号必须配平——写错会让 MolFromSmarts 返回 None，进而导致匹配崩溃。
_BASIC_N_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(N-C=O);!$(N-S=O);!$(N=*)]")
assert _BASIC_N_SMARTS is not None, "碱性氮 SMARTS 编译失败，请检查语法"


# 类药性硬阈值（Lipinski + Veber 的组合，都是教科书级规则）
DRUGLIKE_RULES = {
    # v0.14.0：标签写明阈值年代。1997 年的 500 与 2010+ 上市药 MW 中位 470 冲突，
    # 只写"超重（MW>500）"会让读者以为 505 的分子比市场主流大很多，其实只高 7%。
    "MW":       {"limit": 500.0, "op": "<=",
                 "label": "超重（MW>500，1997 年阈值；2010+ 上市药中位 470、P90 828）"},
    "LogP":     {"limit": 5.0,   "op": "<=", "label": "高亲脂（LogP>5）"},
    "HBD":      {"limit": 5.0,   "op": "<=", "label": "氢键供体过多（>5）"},
    "HBA":      {"limit": 10.0,  "op": "<=", "label": "氢键受体过多（>10）"},
    "TPSA":     {"limit": 140.0, "op": "<=", "label": "极性表面积偏大（>140）"},
    "RotBonds": {"limit": 10.0,  "op": "<=", "label": "可旋转键过多（>10）"},
}


def _norm_year(v: Any) -> int | None:
    """把 first_approval 统一成 int 或 None。

    两个数据源类型不一致：本地 CSV 读出来是字符串（"1950"），
    ChEMBL 在线接口给整数（2001）。混用会让排序/比较出错——
    字符串比较下 "1950" > 2001 成立，年份会排反。
    """
    if v is None or v == "":
        return None
    try:
        return int(float(str(v).strip()))
    except (TypeError, ValueError):
        return None


def _calc_basic(mol: Chem.Mol) -> dict[str, float]:
    """一次算出常用描述符。全部来自 RDKit 官方实现，可复现。"""
    arom_atoms = float(sum(1 for a in mol.GetAtoms() if a.GetIsAromatic()))
    heavy = float(mol.GetNumHeavyAtoms())
    out = {
        "MW": round(Descriptors.MolWt(mol), 2),
        "LogP": round(Crippen.MolLogP(mol), 2),
        "HBD": float(rdMolDescriptors.CalcNumHBD(mol)),
        "HBA": float(rdMolDescriptors.CalcNumHBA(mol)),
        "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 2),
        "RotBonds": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "Rings": float(rdMolDescriptors.CalcNumRings(mol)),
        "AromaticRings": float(rdMolDescriptors.CalcNumAromaticRings(mol)),
        # 与 admet.base_props 对齐（同义同名字段）：AromAtoms = 芳香原子数，不是环数。
        # 伊马替尼 AromaticRings=4 / AromAtoms=24；reference_distribution.json 用的是
        # AromAtoms（p90=16），两套名字混用会让 position_vs_market 的 band 结论反转。
        "AromAtoms": arom_atoms,
        "AromaticRatio": (arom_atoms / heavy) if heavy else 0.0,
        "HeavyAtoms": heavy,
        "ChiralCenters": float(len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))),
    }
    # 可合成性评分（Ertl & Schuffenhauer 2009）：1=极易合成，10=极难。
    # 经验上 <6 可接受，>6 通常认为合成代价高。
    if _HAS_SASCORE:
        try:
            out["SAscore"] = round(float(_sascorer.calculateScore(mol)), 2)
        except Exception:
            out["SAscore"] = None
    else:
        out["SAscore"] = None
    return out


def _rule_violations(props: dict[str, float]) -> list[str]:
    """按 DRUGLIKE_RULES 检查，返回命中的标签列表。"""
    hits: list[str] = []
    for key, rule in DRUGLIKE_RULES.items():
        val = props.get(key)
        if val is None:
            continue
        if rule["op"] == "<=" and val > rule["limit"]:
            hits.append(rule["label"])
    return hits


def _heuristic_tags(props: dict[str, float], mol: Chem.Mol) -> list[str]:
    """
    启发式标签（经验规则，不是预测模型）。
    每条都写明依据，方便上层引用和质疑。
    """
    tags: list[str] = []

    # 可合成性：SAscore > 6 认为合成代价高（Ertl & Schuffenhauer 2009）
    sa = props.get("SAscore")
    if sa is not None and sa > 6.0:
        tags.append(f"合成困难（SAscore={sa}>6）")

    logp = props.get("LogP", 0.0)
    tpsa = props.get("TPSA", 0.0)
    mw = props.get("MW", 0.0)

    # 注意：溶解度 / hERG / CYP 等判断已统一交给 admet 模块（有校准依据）。
    # 这里只保留 admet 不覆盖的结构性提示，避免同一问题出两个标签。

    # 分子量过大：超出常见口服药范围
    if mw > 700.0:
        tags.append("大分子（MW>700，口服吸收挑战）")

    # 含金属 / 非标准元素
    allowed = {6, 7, 8, 16, 9, 17, 35, 53, 15, 1}
    odd = [a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() not in allowed]
    if odd:
        tags.append(f"含非常规元素（{','.join(sorted(set(odd)))}）")

    # 纯环状、无链：可能是骨架片段而非完整分子
    if props.get("RotBonds", 0) == 0 and props.get("Rings", 0) >= 3:
        tags.append("多环无柔性链（可能是骨架片段）")

    return tags


# ----------------------------------------------------------------------------
# MCP 工具
# ----------------------------------------------------------------------------

@mcp.tool(annotations=_ANN_READ)
def self_check() -> str:
    """
    环境自检。返回 RDKit / Python 版本、可用工具列表、数据目录。

    用途：在任何分析开始前先跑一次，确认工具链正常。
    """
    import platform
    import rdkit

    return _envelope(
        "self_check",
        {
            "python": platform.python_version(),
            "rdkit": rdkit.__version__,
            "platform": platform.platform(),
            "has_sascore": _HAS_SASCORE,
            "has_admet": True,
            "admet_method": "rules + model（混合）：规则标签可复算，模型分数为统计拟合",
            "data_dir": str(DATA_DIR),
            "output_dir": str(OUT_DIR),
            "tools": [
                "self_check",
                "standardize_molecules",
                "filter_pains",
                "check_druglike",
                "calc_descriptors",
                "predict_admet",
                "assess_molecules",
                "check_availability",
                "position_vs_market",
                "assess_for_route",
                "assess_capability",
                "predict_activity",
                "lookup_herb",
                "natural_product_context",
            ],
        },
    )


@mcp.tool(annotations=_ANN_READ)
def standardize_molecules(
    smiles: str = "",
    input_file: str = "",
    do_tautomer: bool = False,
    write_output: bool = False,
) -> str:
    """
    分子标准化：解析 → 去盐（保留最大片段）→ 中和电荷 → 规范 SMILES → 算 InChIKey。

    参数：
        smiles        : 粘贴的 SMILES 文本（换行 / 逗号 / 分号分隔）
        input_file    : 或指定 CSV 文件（需含 smiles 列，相对路径在 data/output 下找）
        do_tautomer   : 是否做互变异构规范化（默认 False，避免改变分子身份）
        write_output  : 是否把结果写成 CSV 到 output 目录

    返回：每个分子的标准化结果 + 失败原因。**不做猜测性修复**——解析失败就是失败。
    """
    tool = "standardize_molecules"
    try:
        if input_file:
            path = _resolve_path(input_file)
            import csv
            rows: list[str] = []
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                if "smiles" not in (reader.fieldnames or []):
                    return _err(tool, f"CSV 缺少 smiles 列，实际列：{reader.fieldnames}")
                for row in reader:
                    if row.get("smiles"):
                        rows.append(row["smiles"].strip())
        else:
            rows = _split_smiles(smiles)

        if not rows:
            return _err(tool, "没有可处理的 SMILES（smiles 和 input_file 至少给一个）")

        results = [_standardize_one(s, do_tautomer=do_tautomer) for s in rows]

        # 按 InChIKey 去重（保留首次出现）
        seen: dict[str, dict[str, Any]] = {}
        dup: list[str] = []
        for r in results:
            if not r.get("ok"):
                continue
            key = r.get("inchikey") or r["smiles"]
            if key in seen:
                dup.append(r["input"])
            else:
                seen[key] = r

        out_data = {
            "n_input": len(rows),
            "n_parsed": sum(1 for r in results if r.get("ok")),
            "n_failed": sum(1 for r in results if not r.get("ok")),
            "n_unique": len(seen),
            "n_duplicates": len(dup),
            "results": results,
        }

        if write_output:
            import csv
            out_path = OUT_DIR / f"standardized_{datetime.now():%Y%m%d_%H%M%S}.csv"
            with open(out_path, "w", encoding="utf-8-sig", newline="") as f:
                w = csv.writer(f)
                w.writerow(["input_smiles", "ok", "smiles", "inchikey", "changed", "error"])
                for r in results:
                    w.writerow([
                        r.get("input", ""),
                        r.get("ok", False),
                        r.get("smiles", ""),
                        r.get("inchikey", ""),
                        r.get("changed", ""),
                        r.get("error", ""),
                    ])
            out_data["written_to"] = str(out_path)

        return _envelope(tool, out_data)
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_READ)
def filter_pains(smiles: str = "", input_file: str = "") -> str:
    """
    PAINS 过滤（Pan-Assay Interference Compounds）。

    为什么必须做：PAINS 是"在任何实验里都显示活性"的假阳性分子
    （荧光干扰、蛋白聚集、共价反应等）。不过滤，后续结果基本不可信。

    返回：每个分子的 PAINS 命中情况（命中名称 + 编号）。
    注意：PAINS 只覆盖一类假阳性来源，不代表没命中的分子就干净。
    """
    tool = "filter_pains"
    try:
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        n_hit = 0
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            entry = _PAINS.GetFirstMatch(mol)
            if entry is not None:
                n_hit += 1
                out.append({
                    "input": smi,
                    "ok": True,
                    "pains": True,
                    "flag": entry.GetDescription(),
                })
            else:
                out.append({"input": smi, "ok": True, "pains": False, "flag": None})

        return _envelope(tool, {
            "n_input": len(rows),
            "n_pains_hit": n_hit,
            "n_clean": len(rows) - n_hit,
            "results": out,
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_READ)
def check_druglike(smiles: str = "", input_file: str = "") -> str:
    """
    类药性硬阈值检查（Lipinski 五规则 + Veber 规则的组合）。

    规则（全部来自教科书，可查证）：
        MW ≤ 500 | LogP ≤ 5 | HBD ≤ 5 | HBA ≤ 10 | TPSA ≤ 140 | RotBonds ≤ 10

    返回：每个分子是否通过、违反了哪几条。
    **注意：这是"硬门槛"，不是评分。通过不代表是好药，不通过也不代表一定不行**
    （很多成功药物违反规则，比如抗生素、天然产物）。
    """
    tool = "check_druglike"
    try:
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        n_pass = 0
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            props = _calc_basic(mol)
            viol = _rule_violations(props)
            if not viol:
                n_pass += 1
            out.append({
                "input": smi,
                "ok": True,
                "pass": len(viol) == 0,
                "violations": viol,
                "props": props,
            })

        return _envelope(tool, {
            "n_input": len(rows),
            "n_pass": n_pass,
            "n_fail": len(rows) - n_pass,
            "rules": {k: v["limit"] for k, v in DRUGLIKE_RULES.items()},
            "results": out,
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_WRITE_LOCAL)
def calc_descriptors(smiles: str = "", input_file: str = "", write_output: bool = False) -> str:
    """
    计算基础描述符（全部来自 RDKit 官方实现）。

    返回字段：MW / LogP / HBD / HBA / TPSA / RotBonds / Rings / AromaticRings
              / HeavyAtoms / ChiralCenters

    write_output=True 时写 CSV 到 output 目录。
    """
    tool = "calc_descriptors"
    try:
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            out.append({"input": smi, "ok": True, "props": _calc_basic(mol)})

        data: dict[str, Any] = {"n_input": len(rows), "results": out}

        if write_output:
            import csv
            ok_rows = [r for r in out if r.get("ok")]
            if ok_rows:
                cols = ["input"] + list(ok_rows[0]["props"].keys())
                out_path = OUT_DIR / f"descriptors_{datetime.now():%Y%m%d_%H%M%S}.csv"
                with open(out_path, "w", encoding="utf-8-sig", newline="") as f:
                    w = csv.writer(f)
                    w.writerow(cols)
                    for r in ok_rows:
                        w.writerow([r["input"]] + [r["props"][c] for c in cols[1:]])
                data["written_to"] = str(out_path)

        return _envelope(tool, data)
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_READ)
def predict_admet(smiles: str = "", input_file: str = "", full: bool = False) -> str:
    """
    完整 ADMET 规则评估，覆盖吸收 / 分布 / 代谢 / 毒性四个维度。

    **重要：这不是预测模型，是规则引擎。** 所有输出都是"结构特征命中"，
    不是"定量预测值"。真正的 ADMET 参数必须实验测定。

    包含的指标：

      吸收 A ─ ESOL 水溶解度（Delaney 2004，纯公式）
              ─ 口服吸收综合评估（Lipinski + Veber）
              ─ Caco-2 渗透性定性提示
      分布 D ─ 血脑屏障渗透提示（CNS MPO 思路，Wager 2010）
              ─ 血浆蛋白结合倾向
      代谢 M ─ CYP3A4 / 2D6 / 2C9 抑制结构提示
      毒性 T ─ hERG 三要素风险（Mitcheson 2000 结构基础）
              ─ 肝毒性结构警报
              ─ 致突变（Ames 类）结构警报

    参数：
        full : True 时返回完整 nested 结构；False 返回精简摘要

    校准说明：以上规则在 398 个 ChEMBL 已上市小分子上做过命中率校准，
    过宽的规则（CYP3A4 SMARTS、芳香胺警报等）已废弃或收紧。
    """
    tool = "predict_admet"
    try:
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            res = _admet.full_admet(mol)
            rec: dict[str, Any] = {"input": smi, "ok": True}
            try:
                import models as _models
                rec["model_scores"] = _models.score(mol)
            except Exception as e:  # 模型层失败不影响规则层
                rec["model_scores"] = {"available": False, "error": f"{type(e).__name__}: {e}"}
            if full:
                rec["admet"] = res
            else:
                # 精简视图：只给判读需要的关键字段
                rec["summary"] = {
                    "esol_logS": res["A_absorption"]["esol"]["logS"],
                    "esol_level": res["A_absorption"]["esol"]["level"],
                    "oral": res["A_absorption"]["oral"]["verdict"],
                    "oral_issues": res["A_absorption"]["oral"]["issues"],
                    "caco2": res["A_absorption"]["caco2"]["level"],
                    "bbb": res["D_distribution"]["bbb"]["level"],
                    "ppb": res["D_distribution"]["ppb"]["level"],
                    "cyp": list(res["M_metabolism"]["cyp"]["risk_isoforms"].keys()),
                    "herg": res["T_toxicity"]["herg"]["level"],
                    "hepatotox": res["T_toxicity"]["hepatotox"]["alerts"],
                    "mutagen": res["T_toxicity"]["mutagen"]["alerts"],
                }
                rec["tags"] = _admet.admet_tags(mol, res)
            out.append(rec)

        return _envelope(tool, {
            "n_input": len(rows),
            "method": "rules + model（混合）：规则标签可复算，模型分数为统计拟合",
            "disclaimer": "所有结果需实验确认，不可作为定量结论",
            "results": out,
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_NET)
def check_availability(
    smiles: str = "",
    input_file: str = "",
    use_online: bool = True,
) -> str:
    """
    查询分子的**可及性**——能不能买到、买不到要做什么。

    这是"从计算到实验"之间最真实的一道墙：算出来的分子如果买不到、也合不出，
    就只是纸面上的东西。

    查询策略（按顺序）：
        1. 先查本地库（398 个已上市小分子，零延迟）
        2. 再查 ChEMBL 在线库（按 InChIKey 精确匹配）

    分级结果：
        approved     已上市 —— 可直接获得，附商品名与上市年份
        clinical     临床阶段 —— 研究试剂可能有，需查供应商
        preclinical  临床前 —— 有文献记录，但商业化程度低
        unknown      未收录 —— 可能需定制合成，请参考 SAscore

    **注意**：ChEMBL 收录 ≠ 能买到。它只告诉你"这个分子被研究过"。
    真正的采购要走 Enamine / MolPort / Sigma 等渠道（本项目未接入）。

    参数：
        use_online : False 时只查本地库（快，但覆盖有限）

    批量注意：在线查询每次约 0.3–0.5 秒，100 个分子约需 40 秒。
    """
    tool = "check_availability"
    t0 = time.time()
    try:
        import requests

        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        # 本地库：InChIKey -> 记录
        local: dict[str, dict] = {}
        local_csv = DATA_DIR / "chembl_approved_drugs.csv"
        if local_csv.exists():
            import csv
            with open(local_csv, "r", encoding="utf-8-sig", newline="") as f:
                for r in csv.DictReader(f):
                    if r.get("inchikey"):
                        local[r["inchikey"]] = {
                            "chembl_id": r.get("chembl_id", ""),
                            "first_approval": _norm_year(r.get("first_approval")),
                            "source": "local_csv",
                        }

        CACHE = _AVAIL_CACHE
        BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"

        def _lookup_online(ikey: str) -> dict | None:
            resp = requests.get(
                BASE,
                params={"molecule_structures__standard_inchi_key__exact": ikey, "limit": 1},
                timeout=20,
            )
            if resp.status_code != 200:
                return None
            mols = (resp.json() or {}).get("molecules", [])
            if not mols:
                return None
            mo = mols[0]
            return {
                "chembl_id": mo.get("molecule_chembl_id", ""),
                "pref_name": mo.get("pref_name") or "",
                "max_phase": mo.get("max_phase"),
                "first_approval": _norm_year(mo.get("first_approval")),
                "source": "chembl_online",
            }

        out = []
        online_calls = 0
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue

            ikey = ""
            try:
                ikey = Chem.MolToInchiKey(mol)
            except Exception:
                pass

            props = _calc_basic(mol)
            sa = props.get("SAscore")

            rec: dict[str, Any] = {
                "input": smi,
                "ok": True,
                "inchikey": ikey,
                "sascore": sa,
            }

            # 1) 本地
            hit = local.get(ikey) if ikey else None
            if hit:
                rec.update({
                    "status": "approved",
                    "evidence": "本地库（ChEMBL 已上市小分子）",
                    "chembl_id": hit["chembl_id"],
                    "first_approval": _norm_year(hit["first_approval"]),
                    "advice": "已上市药物，可直接获得（原研或仿制）",
                })
                out.append(rec)
                continue

            # 2) 缓存
            if ikey and ikey in CACHE:
                rec.update(CACHE[ikey])
                out.append(rec)
                continue

            # 3) 在线
            if use_online and ikey:
                try:
                    online_calls += 1
                    data = _lookup_online(ikey)
                    time.sleep(0.15)   # 礼貌限速（EBI 网络延迟本身就有 3-4s，这不是瓶颈）
                except Exception as e:  # noqa: BLE001
                    data = None
                    rec["online_error"] = f"{type(e).__name__}: {e}"

                if data:
                    phase = data.get("max_phase") or 0
                    try:
                        phase = float(phase)
                    except Exception:
                        phase = 0.0

                    # 修正：ChEMBL 里不少老药（如磺胺）max_phase 为空，但 first_approval 有值。
                    # 只看 phase 会把它们误判成"临床前"。有批准年份就算已上市。
                    first_appr = data.get("first_approval")

                    if phase >= 4 or first_appr:
                        status, advice = "approved", "已上市药物，可直接获得"
                    elif phase >= 1:
                        status, advice = "clinical", f"临床阶段（Phase {phase:.0f}），研究试剂可能有"
                    else:
                        status, advice = "preclinical", "有文献记录，商业化程度低，需查试剂商"

                    payload = {
                        "status": status,
                        "evidence": "ChEMBL 在线库",
                        "chembl_id": data.get("chembl_id", ""),
                        "pref_name": data.get("pref_name", ""),
                        "max_phase": data.get("max_phase"),
                        "first_approval": _norm_year(data.get("first_approval")),
                        "advice": advice,
                    }
                    CACHE[ikey] = payload
                    rec.update(payload)
                else:
                    rec.update({
                        "status": "unknown",
                        "evidence": "ChEMBL 未收录",
                        "advice": "未见记录，可能需定制合成或自行采购；参考 SAscore 评估合成难度",
                    })
                    CACHE[ikey] = {"status": rec["status"], "evidence": rec["evidence"], "advice": rec["advice"]}
            else:
                rec.update({
                    "status": "unknown",
                    "evidence": "未查在线库（use_online=False）",
                    "advice": "仅本地无记录，不代表买不到",
                })

            out.append(rec)

        counts: dict[str, int] = {}
        for r in out:
            if r.get("ok"):
                counts[r.get("status", "?")] = counts.get(r.get("status", "?"), 0) + 1

        return _envelope(tool, {
            "n_input": len(rows),
            "n_online_queries": online_calls,
            "elapsed_sec": round(time.time() - t0, 2),
            "status_counts": counts,
            "disclaimer": "ChEMBL 收录 ≠ 能买到。真正的采购需走 Enamine/MolPort/Sigma 等渠道。",
            "results": out,
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_READ)
def position_vs_market(smiles: str = "", input_file: str = "", frame: str = "all") -> str:
    """
    把分子放到「已上市药」的真实分布里，看它处在什么位置。

    **这回答的不是"好不好"，是"像不像一个上市药"。**

    参考分布来自 398 个 ChEMBL 已上市小分子。关键数字：
        分子量中位数 295（不是 Lipinski 的 500）
        LogP  中位数 2.36（不是 5）
        可旋转键中位数 4（不是 10）

    **典型上市药比"及格线"小得多。** 所以定位时看的是相对上市药的位置，不是是否及格。

    返回每个指标的 value / band / hint：
        band: <=P10 / P10-P50 / P50-P90 / >P90
        hint: 结合该指标方向给出的解读

    **注意：落在 >P90 不等于"不行"**——紫杉醇几乎所有指标都 >P90，但它上市了。
    band 是描述，不是判决。

    参数 frame 决定参考系：
        "all"        3417 个已上市小分子（默认）
        "y2010_plus" 2010 年后上市的 698 个（现代分子建议用这个）
        "y2015_plus" 2015 年后上市的 503 个
        "le_1999"    1999 及以前（老药对照）
        "legacy"     原 398 个样本（有抽样偏差，仅作对照）
    返回里的 era_shift 会列出「换到 2010+ 参考系后 band 会变」的指标。
    """
    tool = "position_vs_market"
    try:
        import profiles as _profiles

        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            pos = _profiles.percentile_position(mol, frame=frame)
            out.append({"input": smi, "ok": True, **pos})

        return _envelope(tool, {
            "n_input": len(rows),
            "reference": f"已上市小分子参考系（frame={frame}）",
            "results": out,
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


# ---------------------------------------------------------------------------
# 标签数的参考分布（把「标签数」从绝对阈值改成相对分位）
# ---------------------------------------------------------------------------
# 实测 3417 个已上市药：标签数均值 2.89，P50=2 P75=4 P85=6 P90=7。
# 但分年代差异很大：≤1999 的均值 2.48（P85=5），2010+ 的均值 4.05（P85=8）。
# 所以「标签 ≥5 条算多」这个绝对阈值，对老药是 P85，对现代药只是 P70。
# 现在统一成相对分位：「比同代上市药中 X% 的分子标签更多」。

_TAGREF_CACHE: dict | None = None


def _tag_ref() -> dict:
    global _TAGREF_CACHE
    if _TAGREF_CACHE is None:
        try:
            import json as _j
            p = DATA_DIR / "tag_count_era.json"
            _TAGREF_CACHE = _j.loads(p.read_text(encoding="utf-8")).get("frames", {})
        except Exception:
            _TAGREF_CACHE = {}
    return _TAGREF_CACHE


def _tag_band(count: int, frame: str = "y2010_plus") -> dict[str, Any]:
    """把标签数换算成「相对同代上市药的分位」。"""
    ref = _tag_ref()
    f = ref.get(frame) or ref.get("all") or {}
    if not f:
        return {"count": count, "frame": frame, "band": None,
                "note": "参考分布文件缺失（data/tag_count_era.json）"}
    if count <= f["p50"]:
        band = "<=P50"
    elif count <= f["p75"]:
        band = "P50-P75"
    elif count <= f["p85"]:
        band = "P75-P85"
    elif count <= f["p90"]:
        band = "P85-P90"
    else:
        band = ">P90"
    return {
        "count": count,
        "frame": frame,
        "band": band,
        "thresholds": {k: f[k] for k in ("p50", "p75", "p85", "p90")},
        "n": f["n"],
        "note": "band 表示比同代上市药中多少比例的分子标签更多，不是好坏判断。",
    }


# ---------------------------------------------------------------------------
# 活性预测（靶点特异的回归模型）
# ---------------------------------------------------------------------------
# 这是从"评药"到"找药"的关键一维：没有活性，评审只回答"像不像药"，
# 不回答"值不值得做"。模型由 train_activity.py 训练，骨架切分评估。
_ACT_CACHE: dict[str, Any] = {}


def _load_activity(target: str):
    if target in _ACT_CACHE:
        return _ACT_CACHE[target]
    import joblib
    import json as _j
    mp = DATA_DIR / "models" / f"activity_{target}.joblib"
    jp = DATA_DIR / "models" / f"activity_{target}.json"
    if not mp.exists() or not jp.exists():
        _ACT_CACHE[target] = None
        return None
    blob = joblib.load(mp)
    meta = _j.loads(jp.read_text(encoding="utf-8"))
    # v0.13.0：模型格式改为集成 + conformal，兼容旧的单模型
    models_ = blob["models"] if isinstance(blob, dict) and "models" in blob else [blob]
    fps_ = blob.get("train_fps_packed") if isinstance(blob, dict) else None
    _ACT_CACHE[target] = (models_, meta, fps_)
    return _ACT_CACHE[target]


@mcp.tool(annotations=_ANN_READ)
def predict_activity(smiles: str = "", input_file: str = "", target: str = "phd2") -> str:
    """
    靶点特异的**活性预测**（回归，不是分类）。

    **这是与 ADMET 评审正交的另一半**：ADMET 回答"能不能成药"，活性回答"值不值得做"。
    两者必须一起看——实测发现活性越强、口服罚杆越多（Spearman ρ=+0.34, p<1e-34），
    单看任一维都会选错。

    模型来自 train_activity.py，训练于 ChEMBL 该靶点的 pchembl 实测值，
    评估用 **Murcko 骨架切分**（随机切分会因同骨架泄漏而虚高）。

    返回：`pred_pchembl` + 该模型的骨架切分指标（R2 / MAE / Spearman）+ 基线对照。
    **必须把指标一起报**，不给指标的预测值没有意义。

    注意：这是**对该靶点化学空间的插值**，不是通用活性预测；
    骨架远离训练集时误差会放大，系统不做适用域检测。
    """
    tool = "predict_activity"
    try:
        loaded = _load_activity(target)
        if loaded is None:
            return _err(tool, f"没有 {target} 的活性模型（data/models/activity_{target}.joblib）。"
                              f"先用 train_activity.py 训练。")
        model, meta, fps_packed = loaded
        import numpy as np
        from rdkit.Chem import rdFingerprintGenerator
        gen = rdFingerprintGenerator.GetMorganGenerator(
            radius=meta["features"]["radius"], fpSize=meta["features"]["n_bits"])
        ens = model if isinstance(model, list) else [model]
        q = (meta.get("conformal") or {}).get("q")
        ad_thr = (meta.get("applicability_domain") or {}).get("threshold_max_tanimoto")
        train_bits = None
        if fps_packed is not None:
            train_bits = np.unpackbits(np.asarray(fps_packed), axis=1).astype(np.uint8)

        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]
        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            fp = gen.GetFingerprintAsNumPy(mol)
            x = fp.astype(np.float32).reshape(1, -1)
            ps = np.array([float(mm.predict(x)[0]) for mm in ens])
            mu, sd = float(ps.mean()), float(ps.std())

            ad_sim, in_domain = None, None
            if train_bits is not None and ad_thr is not None:
                qb = fp.astype(np.uint8).reshape(1, -1)
                inter = (train_bits & qb).sum(axis=1)
                union = (train_bits | qb).sum(axis=1)
                ad_sim = float((inter / np.maximum(union, 1)).max())
                in_domain = ad_sim >= float(ad_thr)

            rec = {"input": smi, "ok": True, "pred_pchembl": round(mu, 2),
                   "ensemble_std": round(sd, 3), "smiles": Chem.MolToSmiles(mol)}
            if q is not None:
                rec["interval"] = [round(mu - q, 2), round(mu + q, 2)]
                rec["interval_level"] = 1 - meta["conformal"]["alpha"]
            if ad_sim is not None:
                rec["max_sim_to_train"] = round(ad_sim, 3)
                rec["in_applicability_domain"] = bool(in_domain)
                rec["reliability"] = ("域外：预测不可信，请勿据此排序" if not in_domain
                                      else ("域内但集成分歧大，谨慎" if sd > 0.3 else "域内"))
            out.append(rec)

        return _envelope(tool, {
            "n_input": len(rows),
            "target": target,
            "model": "hgb_ensemble",
            "metrics": meta["metrics"],
            "conformal": meta.get("conformal"),
            "applicability_domain": meta.get("applicability_domain"),
            "n_train": meta.get("n_fit") or meta.get("n_train") or meta.get("n"),
            "results": out,
            "note": ("活性是回归预测。interval 为 conformal 区间，但**在骨架切分下实测覆盖率"
                     "低于名义值**（目标 90%，实测 85.4%），因为可交换假设被骨架漂移破坏；"
                     "in_applicability_domain=false 时预测不可信。"),
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


# ---------------------------------------------------------------------------
# 天然产物层（面向中医药/天然药物研究）
# ---------------------------------------------------------------------------
# 这层是本系统与"通用 AIDD 工具"的区别所在：
#   合成药研究者关心"我的分子像不像药"；
#   天然药物研究者先要知道"这味药里有什么"，再问"这些成分能不能成药"。
# 数据来自 SymMap 2.0（703 味中药、9919 个有结构的成分，学术免费）。

@mcp.tool(annotations=_ANN_READ)
def lookup_herb(name: str = "") -> str:
    """
    按名称查中药（SymMap 2.0，703 味）。

    支持中文名、拼音、拉丁名、英文名。返回性味、归经、分类、药用部位，
    以及到 TCMSP / HERB / TCMID 的交叉引用 ID。

    **用途**：天然药物研究的第一步——把"一味药"变成可检索的实体。
    注意：本工具**不给成分清单**。SymMap 的批量下载不含"中药-成分"关系表，
    需要成分清单请先注册 TCMSP（免费），或提供文献中的成分列表。
    """
    tool = "lookup_herb"
    try:
        import npdata
        hits = npdata.herb_index().find(name)
        return _envelope(tool, {
            "query": name,
            "n_hits": len(hits),
            "herbs": hits,
            "note": ("本工具只做实体查询。中药→成分的映射需要 TCMSP（需注册），"
                     "或由使用者提供成分列表。" if hits else "未找到，请检查名称或改用拼音/拉丁名。"),
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_READ)
def natural_product_context(smiles: str = "", input_file: str = "") -> str:
    """
    把分子放到**天然产物化学空间**里定位（9919 个已知天然产物结构）。

    回答的是合成药数据库回答不了的问题：
      「这个成分是已知天然产物、已知物的类似物、还是全新的？」

    这很重要，因为天然产物的成药性预测**天然不可靠**——
    模型训练集多是合成药，天然产物骨架在域外。知道自己"在已知空间的哪个位置"，
    比得到一个虚假精确的预测值有用。

    返回：最大 Tanimoto 相似度 + 三档标签 + 最近邻 3 个已知天然产物。
    """
    tool = "natural_product_context"
    try:
        import npdata
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                rows = [r["smiles"].strip() for r in csv.DictReader(f) if r.get("smiles")]
        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        sp = npdata.np_space()
        out = []
        for smi in rows:
            r = sp.similarity(smi)
            out.append({"input": smi, **r})
        return _envelope(tool, {
            "n_input": len(rows),
            "space_size": sp.n_with_structure,
            "space_source": "SymMap 2.0（成分经 PubChem CID 解析结构）",
            "thresholds": {"已知天然产物": ">=0.7", "类似物": "0.4-0.7", "超出已知空间": "<0.4"},
            "results": out,
            "note": ("相似度高不等于该分子就是天然产物（可能只是同骨架），"
                     "相似度低也不等于没研究过（可能未被收录）。这是**检索结果**，不是结论。"),
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


# ---------------------------------------------------------------------------
# 模型层（与规则标签并列，不替代）
# ---------------------------------------------------------------------------

def _model_layer(mol: Chem.Mol) -> dict[str, Any]:
    """模型分数。失败时返回 available=False，绝不猜测。

    定位见 models.py：规则标签不变，模型分数另起一列，让人自己决定信哪个。
    """
    try:
        import models as _models
        return _models.score(mol)
    except Exception as e:  # 模型层失败不影响规则层
        return {"available": False, "error": f"{type(e).__name__}: {e}"}


# ---------------------------------------------------------------------------
# 企业能力 / 工艺门槛（把"企业规模差异"变成可计算维度）
# ---------------------------------------------------------------------------
# 依据：同一批分子，跨国药企与中小本地厂的可行集不同。系统不做"谁做得了"的
# 裁决，只把**工艺门槛**拆成可复核的维度，判断权交给企业。

_CAP_UNKNOWNS = [
    "原料采购价格与供应稳定性",
    "专利状态与 FTO（自由实施）风险",
    "GMP 产能与设备条件",
    "注册路径与监管通道（孤儿药/优先审评等）",
    "竞品格局与市场准入",
]


def _capability(mol: Chem.Mol, props: dict[str, float]) -> dict[str, Any]:
    """把「工艺门槛」拆成四个可计算维度，取最严者为综合等级。"""
    import admet as _a

    sa = props.get("SAscore")
    chiral = props.get("ChiralCenters") or 0.0
    rotb = props.get("RotBonds") or 0.0
    mw = props.get("MW") or 0.0
    try:
        # 用未取整的 base_props 算 ESOL，与 admet.full_admet 保持同一口径。
        # 曾经误用 _calc_basic（已四舍五入），导致同一分子在两处 logS 差 0.01。
        logs = _a.esol_solubility(mol, _a.base_props(mol))["logS"]
    except Exception:
        logs = None

    dims: list[dict[str, Any]] = []

    # 1) 合成难度
    if sa is None:
        dims.append({"dimension": "合成难度", "level": "未知", "value": None,
                     "reason": "SAscore 不可用（rdkit Contrib 未加载）"})
    else:
        lvl = "高" if sa > 6 else ("中" if sa >= 4.5 else "低")
        dims.append({"dimension": "合成难度", "level": lvl, "value": sa,
                     "reason": f"SAscore={sa}（>6 通常合成代价高）"})

    # 2) 手性成本
    lvl = "高" if chiral >= 3 else ("中" if chiral >= 1 else "低")
    dims.append({"dimension": "手性成本", "level": lvl, "value": chiral,
                 "reason": f"手性中心 {int(chiral)} 个（≥3 需拆分或不对称合成）"})

    # 3) 制剂难度
    if logs is None:
        dims.append({"dimension": "制剂难度", "level": "未知", "value": None,
                     "reason": "logS 计算失败"})
    else:
        lvl = "高" if logs < -5 else ("中" if logs < -4 else "低")
        dims.append({"dimension": "制剂难度", "level": lvl, "value": logs,
                     "reason": f"ESOL logS={logs}（<-5 必须增溶，<-4 吸收受限）"})

    # 4) 放大难度
    hi = (rotb > 10) or (mw > 600)
    mid = (rotb > 8) or (mw > 500)
    lvl = "高" if hi else ("中" if mid else "低")
    dims.append({"dimension": "放大难度", "level": lvl,
                 "value": {"RotBonds": rotb, "MW": round(mw, 1)},
                 "reason": f"RotBonds={rotb:.0f}, MW={mw:.1f}（长流程/大分子的收率与纯化成本高）"})

    rank = {"高": 3, "中": 2, "低": 1, "未知": 0}
    level = max((d["level"] for d in dims), key=lambda x: rank[x])
    drivers = [d for d in dims if d["level"] == level]

    return {
        "capability_level": level,
        "drivers": drivers,
        "dimensions": dims,
        "unknowns": _CAP_UNKNOWNS,
        "note": (
            "capability_level 只表示「按本规则集算出的工艺门槛」，"
            "不是「这家企业做不了」。同一分子，大厂与小厂的结论可以不同。"
        ),
    }


@mcp.tool(annotations=_ANN_READ)
def assess_capability(smiles: str = "", input_file: str = "") -> str:
    """
    企业能力 / 工艺门槛评估。

    **回答的是"造它有多难"，不是"你能不能造"。**

    四个可计算维度：
        合成难度  SAscore（>6 高）
        手性成本  手性中心数（≥3 高）
        制剂难度  ESOL logS（<-5 高，必须增溶）
        放大难度  RotBonds / MW（长流程、大分子收率与纯化成本高）

    取最严的一档作为 capability_level（低/中/高），并列出 drivers。

    **明确不知道的**（这些必须由企业自己填）：原料价格、专利/FTO、GMP 产能、
    注册通道、竞品格局。工具只在返回里列出这些问题，不假装能回答。

    用途：同一批分子，大厂看的是"值不值得"，中小厂看的是"做不做得动"。
    把这个差异从口头讨论变成一列标签。
    """
    tool = "assess_capability"
    try:
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            props = _calc_basic(mol)
            out.append({"input": smi, "ok": True, "props": props, **_capability(mol, props)})

        return _envelope(tool, {
            "n_input": len(rows),
            "results": out,
            "note": "工艺门槛 ≠ 企业能力。本工具不知道价格、专利、产能、注册通道。",
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_READ)
def assess_for_route(
    smiles: str = "",
    input_file: str = "",
    route: str = "oral",
    compare_all: bool = False,
    calibration: str = "fixed",
) -> str:
    """
    按**给药途径**评估分子，或对比四种途径。

    **核心问题：同一个分子，做口服和做注射，标准完全不同。**

    一个 logS = -4.5 的分子：
        口服 → 溶解度差，吸收受限（大问题）
        注射 → 需增溶，但可通过成盐解决
        外用 → 几乎不关心

    参数：
        route         : oral / iv / cns / topical
        compare_all   : True 时忽略 route，对四种途径全部评估并按适合度排序
        calibration   : 分档线用哪套
                        "fixed"      硬编码 0/2/4（原始设计，不随年代变）
                        "all"        P50/P80/P95 of 3417 个已上市药
                        "y2010_plus" 2010+ 上市药的分位线（推荐用于现代分子）
                        "y2015_plus" 2015+ 上市药的分位线
                        校准后 "D" 的含义是「比 95% 的同代上市药还差」。

    **为什么需要 calibration**：实测固定分档线下，
        口服画像有 18.7% 的已上市药落 D 档，2010+ 上市药更是 33.4%；
        中枢神经画像 2010+ 上市药有 55.0% 落 D 档。
    这些都是在售的药。用年代分位线后，口服 D 比例降到 4.2%。
    """
    tool = "assess_for_route"
    try:
        import profiles as _profiles

        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        out = []
        for smi in rows:
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                out.append({"input": smi, "ok": False, "error": "SMILES 解析失败"})
                continue
            pains_entry = _PAINS.GetFirstMatch(mol)
            pains_flag = pains_entry.GetDescription() if pains_entry else None

            if compare_all:
                res = _profiles.compare_routes(mol, pains_flag=pains_flag, calibration=calibration)
                out.append({"input": smi, "ok": True, **res})
            else:
                res = _profiles.evaluate(mol, route=route, pains_flag=pains_flag,
                                         calibration=calibration)
                out.append({"input": smi, "ok": True, **res})

        return _envelope(tool, {
            "n_input": len(rows),
            "routes": list(_profiles.ROUTE_PROFILES.keys()),
            "results": out,
        })
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


@mcp.tool(annotations=_ANN_WRITE_LOCAL)
def assess_molecules(
    smiles: str = "",
    input_file: str = "",
    write_output: bool = True,
    include_admet: bool = True,
    tag_frame: str = "y2010_plus",
) -> str:
    """
    综合评估：标准化 → PAINS → 类药性 → 描述符 → 贴标签。

    **这是第三层工具的入口。它输出的是"标签"，不是"分数"。**

    为什么是标签而不是分数：
    - 分数隐含权重，等于替下游做决定
    - 标签是"这分子有什么特征"，判断权留给使用者
    - 同一个分子，做注射剂和做口服药，需要的标签完全不同

    每条标签都写明依据（阈值/规则），方便质疑和追溯。不产生任何"综合评分"。

    write_output=True 时写完整 CSV 到 output 目录。
    """
    tool = "assess_molecules"
    t0 = time.time()
    try:
        rows = _split_smiles(smiles)
        if input_file and not rows:
            path = _resolve_path(input_file)
            import csv
            with open(path, "r", encoding="utf-8-sig", newline="") as f:
                reader = csv.DictReader(f)
                rows = [r["smiles"].strip() for r in reader if r.get("smiles")]

        if not rows:
            return _err(tool, "没有可处理的 SMILES")

        results = []
        for smi in rows:
            rec: dict[str, Any] = {"input": smi, "ok": False, "tags": []}

            std = _standardize_one(smi)
            if not std.get("ok"):
                rec["error"] = std.get("error", "标准化失败")
                results.append(rec)
                continue

            mol = Chem.MolFromSmiles(std["smiles"])
            if mol is None:
                rec["error"] = "标准化后仍无法解析"
                results.append(rec)
                continue

            props = _calc_basic(mol)
            viol = _rule_violations(props)
            pains_entry = _PAINS.GetFirstMatch(mol)
            pains_flag = pains_entry.GetDescription() if pains_entry else None

            tags: list[str] = []
            if pains_flag:
                tags.append(f"PAINS：{pains_flag}")
            tags.extend(viol)
            tags.extend(_heuristic_tags(props, mol))

            admet_res = None
            if include_admet:
                admet_res = _admet.full_admet(mol)
                tags.extend(_admet.admet_tags(mol, admet_res))

            rec.update({
                "ok": True,
                "smiles": std["smiles"],
                "inchikey": std.get("inchikey", ""),
                "props": props,
                "pains": pains_flag,
                "druglike_violations": viol,
                "tags": tags,
                "tag_count": len(tags),
                # tag_band 的分位基准（data/tag_count_era.json）是**含 ADMET 标签**的管线。
                # include_admet=False 时 tags 少了 ADMET 这几类，口径不一致，分位会是假的，
                # 所以此时不给 band，只报条数。
                "tag_band": (_tag_band(len(tags), tag_frame) if include_admet else {
                    "count": len(tags), "frame": tag_frame, "band": None,
                    "note": "include_admet=False 时标签不含 ADMET 类，"
                            "与参考分布口径不一致，故不给分位。需要分位请用 include_admet=True。",
                }),
                "model_scores": _model_layer(mol),
                "admet": admet_res,
            })
            results.append(rec)

        ok_results = [r for r in results if r.get("ok")]
        data: dict[str, Any] = {
            "n_input": len(rows),
            "n_ok": len(ok_results),
            "n_failed": len(rows) - len(ok_results),
            "elapsed_sec": round(time.time() - t0, 3),
            "tag_reference": {
                "frame": tag_frame,
                "note": (
                    "标签数已换算为相对同代上市药的分位（tag_band）。"
                    "绝对阈值不可跨年代比较：≤1999 上市药标签均值 2.48，"
                    "2010+ 是 4.05，同一个数字在两代药里含义不同。"
                ),
                "thresholds": (_tag_ref().get(tag_frame) or _tag_ref().get("all") or {}),
            },
            "tag_definition": {
                "source": "RDKit 描述符 + Lipinski/Veber 阈值 + 启发式规则 + SMARTS 结构警报",
                "note": (
                    "标签不是预测模型的输出，是规则命中的结果。"
                    "其中描述符类标签（阈值类、ESOL 溶解度类、SAscore 类）可由 props 复算；"
                    "结构警报类标签（PAINS、CYP 抑制、hERG 三要素、肝毒性/致突变警报）"
                    "依赖 SMARTS 子结构匹配，props 里看不到，需查 admet 明细或原始 SMILES 才能复核。"
                ),
            },
            "results": results,
        }

        if write_output and ok_results:
            import csv
            out_path = OUT_DIR / f"assessed_{datetime.now():%Y%m%d_%H%M%S}.csv"
            prop_keys = list(ok_results[0]["props"].keys())
            with open(out_path, "w", encoding="utf-8-sig", newline="") as f:
                w = csv.writer(f)
                w.writerow(["input", "smiles", "inchikey"]
                           + prop_keys
                           + ["pains", "violations", "tags"])
                for r in ok_results:
                    w.writerow(
                        [r["input"], r["smiles"], r["inchikey"]]
                        + [r["props"][k] for k in prop_keys]
                        + [r.get("pains") or "",
                           "|".join(r.get("druglike_violations") or []),
                           "|".join(r.get("tags") or [])]
                    )
            data["written_to"] = str(out_path)

        return _envelope(tool, data)
    except Exception as e:  # noqa: BLE001
        return _err(tool, f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    # stdio 传输：DSH / Cherry Studio 都通过这个入口启动
    mcp.run(transport="stdio")
