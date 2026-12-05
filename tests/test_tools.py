# -*- coding: utf-8 -*-
"""
工具冒烟测试：通过真实 MCP stdio 连接，逐个调用 14 个工具。

为什么用 MCP 客户端而不是直接 import：
    直接 import 测的是 Python 函数，测不到协议层（工具名、参数 schema、
    annotations 是否正确暴露）。用 MCP 客户端连一遍，测的才是宿主实际看到的东西。

运行：
    python tests/test_tools.py

依赖：mcp（已随项目安装）。不需要 pytest。
"""
import asyncio
import json
import sys
from pathlib import Path

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

SERVER = Path(__file__).resolve().parent.parent / "server.py"

# 每个工具的最小可用调用。值是需要传的参数。
CASES = {
    "self_check": {},
    "standardize_molecules": {"smiles": "CCO"},
    "filter_pains": {"smiles": "CCO"},
    "check_druglike": {"smiles": "CCO"},
    "calc_descriptors": {"smiles": "CCO"},
    "predict_admet": {"smiles": "CCO"},
    # 联网工具默认走离线，避免测试依赖外网
    "check_availability": {"smiles": "CCO", "use_online": False},
    "position_vs_market": {"smiles": "CCO"},
    "predict_activity": {"smiles": "CCO"},
    "lookup_herb": {"name": "红景天"},
    "natural_product_context": {"smiles": "CCO"},
    "assess_capability": {"smiles": "CCO"},
    "assess_for_route": {"smiles": "CCO"},
    "assess_molecules": {"smiles": "CCO", "write_output": False},
}

# 数据缺失不算失败，算跳过
SKIP_MARKERS = ("FileNotFound", "缺少", "没有", "未下载")

results = []


def record(name, status, detail=""):
    results.append((name, status, detail))


async def main():
    params = StdioServerParameters(
        command=sys.executable, args=[str(SERVER)], cwd=str(SERVER.parent))
    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()

            # 1. 工具清单
            listing = await session.list_tools()
            names = [t.name for t in listing.tools]
            record("tools/list", "PASS", f"{len(names)} 个工具")

            # 2. 每个工具都必须有完整的 annotations
            no_ann = [t.name for t in listing.tools if t.annotations is None]
            if no_ann:
                record("annotations", "FAIL", f"缺标注: {no_ann}")
            else:
                incomplete = []
                for t in listing.tools:
                    a = t.annotations
                    if None in (a.read_only_hint, a.destructive_hint,
                                a.idempotent_hint, a.open_world_hint):
                        incomplete.append(t.name)
                if incomplete:
                    record("annotations", "FAIL", f"标注不全: {incomplete}")
                else:
                    record("annotations", "PASS",
                           f"{len(names)} 个工具四项标注齐全")

            # 3. 逐个调用
            for name, args in CASES.items():
                if name not in names:
                    record(name, "FAIL", "工具未注册")
                    continue
                try:
                    res = await session.call_tool(name, args)
                    text = ""
                    for c in (res.content or []):
                        if getattr(c, "type", "") == "text":
                            text += c.text
                    data = json.loads(text)
                    if data.get("ok"):
                        record(name, "PASS")
                    else:
                        err = str(data.get("error", ""))[:60]
                        if any(m in err for m in SKIP_MARKERS):
                            record(name, "SKIP", err)
                        else:
                            record(name, "FAIL", err)
                except Exception as e:
                    record(name, "FAIL", f"{type(e).__name__}: {str(e)[:60]}")

            # 4. 工具数量
            if len(names) == 14:
                record("tool count", "PASS", "14")
            else:
                record("tool count", "FAIL", f"期望 14，实际 {len(names)}")


def main_sync():
    try:
        asyncio.run(main())
    except Exception as e:
        print(f"无法连接服务器: {type(e).__name__}: {e}")
        sys.exit(1)

    width = max(len(n) for n, _, _ in results) + 2
    n_fail = n_skip = 0
    for name, status, detail in results:
        print(f"{name:<{width}}{status:<6}{detail}")
        if status == "FAIL":
            n_fail += 1
        elif status == "SKIP":
            n_skip += 1
    print()
    if n_fail:
        print(f"失败 {n_fail} 项，跳过 {n_skip} 项")
        sys.exit(1)
    print(f"全部通过（跳过 {n_skip} 项，通常是数据未下载）")
    sys.exit(0)


if __name__ == "__main__":
    main_sync()
