# -*- coding: utf-8 -*-
"""
下载天然产物基础数据。

实测结论（2026-11-24）：
  SymMap  —— ~1 MB/s，26 个小文件，**可用**。中药-成分-靶点-症状映射。
  COCONUT —— 0.01 MB/s，199MB 要 5 小时，**批量下载不可行**；但有 REST API，按需查询。
  NPASS   —— 65MB 结构文件下载停滞，**批量不可行**；有网页搜索。
  TCMSP   —— 需要登录，**不可用**。
  ETCM    —— 首页无可下载链接。

因此产品的数据架构必须是「小核心数据 + 按需查询」，而不是全量下载。
本脚本只负责核心数据层（SymMap 全套）。

输出：data/symmap/*.xlsx
"""
import time
from pathlib import Path

import requests

BASE = Path(__file__).resolve().parent
OUT = BASE / "data" / "symmap"
UA = {"User-Agent": "Mozilla/5.0 aidd/1.0"}
PAGE = "http://www.symmap.org/download/"


def get_links() -> list[str]:
    import re
    r = requests.get(PAGE, timeout=30, headers=UA)
    links = sorted(set(re.findall(r'href="(/static/download/[^"]+\.xlsx)"', r.text, re.I)))
    return links


def download(rel: str) -> bool:
    name = requests.utils.unquote(rel.split("/")[-1])
    dest = OUT / name
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  跳过（已存在 {dest.stat().st_size/1e6:.2f} MB）: {name}")
        return True
    for attempt in (1, 2, 3):
        try:
            t0 = time.time()
            r = requests.get("http://www.symmap.org" + rel, timeout=120, headers=UA)
            if r.status_code != 200 or len(r.content) < 1000:
                print(f"  HTTP {r.status_code} len={len(r.content)} 重试 {attempt}")
                time.sleep(2)
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(r.content)
            print(f"  OK {dest.stat().st_size/1e6:.2f} MB {time.time()-t0:.1f}s: {name}")
            return True
        except Exception as e:
            print(f"  {type(e).__name__} 重试 {attempt}")
            time.sleep(2)
    return False


if __name__ == "__main__":
    links = get_links()
    print(f"SymMap 可下载文件 {len(links)} 个")
    ok = sum(download(l) for l in links)
    print(f"\n成功 {ok}/{len(links)}")
    total = sum(f.stat().st_size for f in OUT.glob("*.xlsx")) if OUT.exists() else 0
    print(f"总大小 {total/1e6:.1f} MB -> {OUT}")
