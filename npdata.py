# -*- coding: utf-8 -*-
"""
天然产物数据层（本草 Copilot 的数据核心）

数据来源与许可：
  SymMap 2.0 —— 中药 703 味、成分 27,690 个（含结构/分子式/分子量/PubChem CID）
               症状 2,285、疾病、基因靶点。学术免费，http://www.symmap.org
  实测 2026-11-24：SymMap 可批量下载（21MB，26 文件），是本项目**唯一**稳定可用的
  天然产物全量数据源。

其他源的可达性（实测）：
  TCMSP   需登录           -> 需用户注册后才能拿到"中药-成分-靶点"关系
  COCONUT 0.01MB/s 太慢     -> 只能走 REST API 按需查询
  NPASS   批量下载停滞       -> 只能逐条查
  ETCM/HERB/TCMID 无下载或超时

因此本模块的核心价值不是"全量数据"，而是**天然产物化学空间**：
    给定一个分子，判断它离已有的 27,690 个天然产物有多远。
这是合成药数据库（ChEMBL/ZINC）给不了的。
"""
from __future__ import annotations

import functools
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

BASE = Path(__file__).resolve().parent
SYMMAP_DIR = BASE / "data" / "symmap"
_FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def _pick(pattern: str) -> Path:
    hits = sorted(SYMMAP_DIR.glob(pattern))
    if not hits:
        raise FileNotFoundError(f"缺少 SymMap 文件 {pattern}，先跑 fetch_np_data.py")
    return hits[-1]


class NaturalProductSpace:
    """天然产物化学空间：SymMap 成分（结构由 PubChem CID 批量解析）。"""

    def __init__(self) -> None:
        cache = SYMMAP_DIR / "smit_structures.csv"
        if not cache.exists():
            raise FileNotFoundError(
                "缺少 data/symmap/smit_structures.csv\n"
                "先跑：python fetch_np_data.py && python resolve_np_structures.py")
        df = pd.read_csv(cache)
        self.df = df
        self.mols: list[Chem.Mol] = []
        self.fps = []
        self.rows = []
        for _, r in df.iterrows():
            smi = r.get("smiles")
            if not isinstance(smi, str) or not smi.strip():
                continue
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            self.mols.append(m)
            self.fps.append(_FP.GetFingerprint(m))
            self.rows.append({
                "mol_id": r.get("mol_id"),
                "name": r.get("name"),
                "smiles": Chem.MolToSmiles(m),
                "pubchem_cid": r.get("pubchem_cid"),
            })
        self.n_total = len(df)
        self.n_with_structure = len(self.rows)

    def similarity(self, smiles: str) -> dict:
        """查询分子与本空间的最大 Tanimoto 相似度。"""
        m = Chem.MolFromSmiles(smiles)
        if m is None or not self.fps:
            return {"ok": False, "error": "无法解析或空间为空"}
        fp = _FP.GetFingerprint(m)
        sims = DataStructs.BulkTanimotoSimilarity(fp, self.fps)
        arr = np.asarray(sims)
        idx = int(arr.argmax())
        top = np.argsort(arr)[-3:][::-1]
        return {
            "ok": True,
            "max_similarity": round(float(arr[idx]), 3),
            "max_similarity_label": (
                "已知天然产物" if arr[idx] >= 0.7 else
                "天然产物类似物" if arr[idx] >= 0.4 else
                "超出已知天然产物空间"),
            "nearest": [{"name": self.rows[i]["name"],
                         "similarity": round(float(arr[i]), 3)} for i in top],
        }

    def find(self, name: str) -> list[dict]:
        q = (name or "").strip().lower()
        if not q:
            return []
        out = []
        for r in self.rows:
            nm = str(r.get("name") or "").lower()
            if q in nm:
                out.append(r)
        return out[:20]


class HerbIndex:
    """中药实体：703 味，含性味归经与外部库交叉引用。"""

    def __init__(self) -> None:
        df = pd.read_excel(_pick("SymMap v2.0, SMHB file.xlsx"))
        self.df = df

    def find(self, name: str) -> list[dict]:
        q = (name or "").strip()
        if not q:
            return []

        def _clean(v):
            """pandas 的 NaN 会让 JSON 非法（NaN 不是合法 JSON 字面量），统一转 None。"""
            if v is None:
                return None
            try:
                if isinstance(v, float) and v != v:
                    return None
            except Exception:
                pass
            return v

        out = []
        for _, r in self.df.iterrows():
            hay = " ".join(str(r.get(c) or "") for c in
                           ("Chinese_name", "Pinyin_name", "Latin_name", "English_name", "Alias"))
            if q in hay:
                out.append({
                    "herb_id": _clean(r.get("Herb_id")),
                    "chinese_name": _clean(r.get("Chinese_name")),
                    "pinyin": _clean(r.get("Pinyin_name")),
                    "latin": _clean(r.get("Latin_name")),
                    "properties": _clean(r.get("Properties_English")),
                    "meridians": _clean(r.get("Meridians_English")),
                    "class": _clean(r.get("Class_English")),
                    "tcmsp_id": _clean(r.get("TCMSP_id")),
                    "herbdb_id": _clean(r.get("HERBDB_ID")),
                })
        return out[:20]


@functools.lru_cache(maxsize=1)
def np_space() -> NaturalProductSpace:
    return NaturalProductSpace()


@functools.lru_cache(maxsize=1)
def herb_index() -> HerbIndex:
    return HerbIndex()


if __name__ == "__main__":
    print("== 天然产物化学空间 ==")
    sp = np_space()
    print(f"  记录 {sp.n_total}，有结构 {sp.n_with_structure}（{100*sp.n_with_structure/sp.n_total:.1f}%）")
    print("\n== 中药索引 ==")
    h = herb_index()
    print(f"  中药 {len(h.df)} 味")
    for kw in ("红景天", "Rhodiola", "人参"):
        hits = h.find(kw)
        print(f"  查 '{kw}': {len(hits)} 命中", [x["chinese_name"] for x in hits[:3]])
    print("\n== 测试：已知天然产物的空间位置 ==")
    tests = {
        "红景天苷（salidroside）": "OCC(O)CCOc1ccc(cc1)CCO",
        "阿司匹林（合成药）": "CC(=O)Oc1ccccc1C(=O)O",
    }
    for name, smi in tests.items():
        r = sp.similarity(smi)
        print(f"  {name}: max_sim={r.get('max_similarity')} -> {r.get('max_similarity_label')}")
        print(f"     最近: {[n['name'] + ':' + str(n['similarity']) for n in r.get('nearest', [])]}")
