# -*- coding: utf-8 -*-
"""
用 PubChem CID 批量解析 SymMap 成分结构。

为什么需要：SymMap 的 SMIT 表有 27,690 个成分，但 `Molecule_structure` 列**全空**（实测 v1/v2 都是 0%）。
好消息是 v2 有 42% 带 PubChem_CID（11,632 个），而 PubChem 的 **cid 端点支持逗号批量**
（与 name 端点不同——name 端点连合法组合都返回 404，这个坑踩过）。

输出：data/symmap/smit_structures.csv
"""
import time
from pathlib import Path

import pandas as pd
import requests

BASE = Path(__file__).resolve().parent
SYMMAP = BASE / "data" / "symmap"
OUT = SYMMAP / "smit_structures.csv"
UA = {"User-Agent": "aidd/1.0"}
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids}/property/{props}/JSON"
BATCH = 100

if __name__ == "__main__":
    smit = pd.read_excel(sorted(SYMMAP.glob("SymMap v2.0, SMIT file.xlsx"))[-1])
    smit["PubChem_CID"] = pd.to_numeric(smit["PubChem_CID"], errors="coerce")
    sub = smit[smit["PubChem_CID"].notna()].copy()
    sub["PubChem_CID"] = sub["PubChem_CID"].astype(int)
    cids = sorted(set(sub["PubChem_CID"].tolist()))
    print(f"成分 {len(smit)}，有 CID {len(sub)}，唯一 CID {len(cids)}")

    done = {}
    if OUT.exists():
        prev = pd.read_csv(OUT)
        done = {int(r["pubchem_cid"]): r["smiles"] for _, r in prev.iterrows()
                if isinstance(r.get("smiles"), str)}
        print(f"已有缓存 {len(done)}")
    todo = [c for c in cids if c not in done]
    print(f"待解析 {len(todo)}")

    t0 = time.time()
    for i in range(0, len(todo), BATCH):
        chunk = todo[i:i + BATCH]
        url = PUBCHEM.format(cids=",".join(map(str, chunk)),
                             props="CanonicalSMILES,InChIKey")
        for attempt in (1, 2, 3):
            try:
                r = requests.get(url, timeout=60, headers=UA)
                if r.status_code == 200:
                    for p in r.json().get("PropertyTable", {}).get("Properties", []):
                        cid = p.get("CID")
                        smi = p.get("CanonicalSMILES") or p.get("ConnectivitySMILES")
                        if cid and smi:
                            done[int(cid)] = smi
                    break
                if r.status_code == 404:
                    break
                time.sleep(2)
            except Exception:
                time.sleep(2)
        if (i // BATCH) % 10 == 0:
            print(f"  {min(i+BATCH, len(todo))}/{len(todo)}  累计 {len(done)}  "
                  f"{time.time()-t0:.0f}s")
        time.sleep(0.2)

    rows = []
    for _, r in sub.iterrows():
        cid = int(r["PubChem_CID"])
        smi = done.get(cid)
        if smi:
            rows.append({"mol_id": r["Mol_id"], "name": r["Molecule_name"],
                         "pubchem_cid": cid, "smiles": smi})
    out = pd.DataFrame(rows).drop_duplicates(subset=["mol_id"])
    out.to_csv(OUT, index=False, encoding="utf-8-sig")
    print(f"\n解析成功 {len(out)}/{len(sub)} 个成分 ({100*len(out)/max(len(sub),1):.1f}%)")
    print(f"写出 {OUT}  用时 {time.time()-t0:.0f}s")
