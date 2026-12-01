# -*- coding: utf-8 -*-
"""
一键自检：验证环境和数据是否正常。

设计原则：**全新克隆（没有数据）也必须能跑通**。
数据缺失时标 SKIP 而不是 FAIL——否则安装脚本会误报失败。

用法：
    python run_all.py

退出码：0 = 没有 FAIL（SKIP 不算失败）；1 = 有 FAIL
"""
import csv
import json
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent

checks: list[dict] = []


def check(name, got, expect, tol=0.0, note="", skip=False):
    """expect 为 None 表示只记录不算失败；skip=True 表示数据缺失跳过。"""
    if skip:
        checks.append({"name": name, "got": None, "expect": expect, "ok": True,
                       "skipped": True, "note": note})
        print(f"  [SKIP] {name}  {note}")
        return True
    ok = True
    if expect is not None:
        ok = abs(got - expect) <= tol if isinstance(expect, (int, float)) else got == expect
    checks.append({"name": name, "got": got, "expect": expect, "ok": ok,
                   "skipped": False, "note": note})
    flag = "OK  " if ok else "FAIL"
    print(f"  [{flag}] {name}: {got}"
          + (f"  (期望 {expect}±{tol})" if expect is not None else "")
          + (f"  {note}" if note and expect is None else ""))
    return ok


print("本草 Copilot 自检")
print(f"仓库: {BASE}\n")

# ---------------------------------------------------------------- 1. 上市药数据
print("== 1. 上市药数据池 ==")
has_chembl = (BASE / "data" / "chembl_all_approved.csv").exists()
if has_chembl:
    ap = BASE / "data" / "chembl_all_approved.csv"
    check("上市药行数", len(list(csv.DictReader(open(ap, encoding="utf-8-sig")))), 3417, 0)
    wd = BASE / "data" / "chembl_withdrawn.csv"
    if wd.exists():
        check("撤市药行数", len(list(csv.DictReader(open(wd, encoding="utf-8-sig")))), 338, 0)
    for tgt, exp in (("phd2", 1269), ("phd1", 360), ("phd3", 127)):
        p = BASE / "data" / f"chembl_{tgt}_actives.csv"
        if p.exists():
            check(f"{tgt} 活性分子", len(list(csv.DictReader(open(p, encoding="utf-8-sig")))), exp, 0)
        else:
            check(f"{tgt} 活性分子", None, None, skip=True, note="可选，未下载")
else:
    check("上市药数据池", None, None, skip=True,
          note="未下载（用于分档校准；不影响核心功能）")

# ---------------------------------------------------------------- 2. 参考分布
print("\n== 2. 参考分布与分档线 ==")
ref = BASE / "data" / "reference_distribution_era.json"
cut = BASE / "data" / "tier_cutoffs_era.json"
if ref.exists() and cut.exists():
    d = json.loads(ref.read_text(encoding="utf-8"))["frames"]
    check("参考分布年代帧", sorted(d.keys()),
          ["all", "le_1999", "y2000_2009", "y2010_plus", "y2015_plus"])
    if "y2010_plus" in d:
        check("2010+ MW P50", round(d["y2010_plus"]["MW"]["p50"], 1), 470.2, 0.2)
        check("2010+ LogP P50", round(d["y2010_plus"]["LogP"]["p50"], 2), 3.16, 0.01)
    c = json.loads(cut.read_text(encoding="utf-8"))["frames"]
    check("分档线年代帧", sorted(c.keys()), ["all", "le_1999", "y2010_plus", "y2015_plus"])
else:
    check("参考分布", None, None, skip=True, note="未下载（用内置默认值）")

# ---------------------------------------------------------------- 3. 模型
print("\n== 3. 模型层 ==")
mdir = BASE / "data" / "models"
if mdir.exists() and any(mdir.glob("*.json*")):
    import gzip
    for name in ("dili", "herg", "ames", "cyp3a4", "cyp2d6", "cyp2c9"):
        p = mdir / f"{name}.json.gz"
        if p.exists():
            m = json.loads(gzip.open(p, "rt", encoding="utf-8").read())
            check(f"{name} 模型 MCC", m["test_scaffold_split"]["mcc"], None,
                  note="仅记录")
    ap = mdir / "activity_phd2.json"
    if ap.exists():
        m = json.loads(ap.read_text(encoding="utf-8"))
        check("活性模型 test R2", m["metrics"]["test_r2"], 0.554, 0.01)
        check("conformal 覆盖率", m["conformal"]["test_coverage"], 0.854, 0.01,
              note="名义 90%，实测低于名义值")
else:
    check("模型层", None, None, skip=True, note="未训练（需要先跑训练脚本）")

# ---------------------------------------------------------------- 4. 天然产物
print("\n== 4. 天然产物数据层 ==")
cache = BASE / "data" / "symmap" / "smit_structures.csv"
herb_files = list((BASE / "data" / "symmap").glob("SymMap v2.0, SMHB*.xlsx")) \
    if (BASE / "data" / "symmap").exists() else []
if cache.exists() and herb_files:
    try:
        import npdata
        sp = npdata.np_space()
        check("天然产物结构数", sp.n_with_structure, 9919, 0)
        h = npdata.herb_index()
        check("中药实体数", len(h.df), 703, 0)
        r = sp.similarity("OCC(O)CCOc1ccc(cc1)CCO")
        check("红景天苷最近邻相似度", r["max_similarity"], 0.471, 0.002,
              note="应为 P-Methoxyphenethyl Alcohol")
    except Exception as e:
        check("天然产物数据层", False, True, note=f"{type(e).__name__}: {e}")
else:
    check("天然产物数据层", None, None, skip=True,
          note="未下载，跑 python fetch_np_data.py && python resolve_np_structures.py")

# ---------------------------------------------------------------- 5. 撤回项回归测试
print("\n== 5. 已撤回的结论必须仍是 0 ==")
nd = BASE / "output" / "novel_designs.csv"
if nd.exists():
    rows = list(csv.DictReader(open(nd, encoding="utf-8-sig")))
    surv = sum(1 for r in rows if str(r.get("pass_gates")).lower() == "true")
    ad = [float(r["ad_sim"]) for r in rows if r.get("ad_sim")]
    check("过全部闸门的生成分子", surv, 0, 0,
          "若 >0 说明闸门或数据变了，需重新核对结论")
    if ad:
        check("生成分子最大 AD 相似度 < 0.681", round(max(ad), 3), None)
else:
    check("撤回项回归", None, None, skip=True, note="无生成数据，跳过")

# ---------------------------------------------------------------- 汇总
n_fail = sum(1 for c in checks if not c["ok"])
n_skip = sum(1 for c in checks if c.get("skipped"))
n_ok = len(checks) - n_fail - n_skip
print(f"\n== 汇总：{len(checks)} 项  →  通过 {n_ok} / 跳过 {n_skip} / 失败 {n_fail} ==")
if n_skip:
    print("跳过项需要下载数据后才会检查，不影响核心功能。")
if n_fail:
    print("有失败项，请把上面的输出发到 issue。")
sys.exit(1 if n_fail else 0)
