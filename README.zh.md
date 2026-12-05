# Molchi · 分子麻薯 🍡

**每个分子都是一颗麻薯——外面都圆滚滚的，里面结构完全不同。
Molchi 咬开看看里面是什么馅。**

一个跑在 [DeepSeek Harness](https://github.com/deepseek-ai) 里的 AI 药物发现智能体：
把一批分子变成可审计的评估报告，并且明确告诉你它哪里不可信。

[English](README.md) · [安装](bundle/README.zh.md) · [详细文档](docs/DETAIL.md) · [示例报告](examples/report_demo.md)

![Molchi 工作流程](docs/workflow.svg)

---

## 这是什么

一个**通用分子评估 agent**，原生跑在 DeepSeek Harness 里。
你用自然语言提问，它通过 MCP 编排 14 个真实计算工具来回答，
**每一个数字都能追溯到一次工具调用**。

```
「帮我评估这 20 个候选分子能不能口服」
        ↓
身份核验 → ADMET → 分途径分档 → 绝对硬约束
        ↓
一份带证据链、带局限声明的报告
```

它**不生成分子、不做对接、不预测疗效**。

## 为什么还要做一个

绝大多数 AI 制药工作，是在 benchmark 上刷预测精度然后停下。
真正卡住落地的是另外三件事：

1. **不可信的数字被静默返回。** 模型报 logP = 4.2，没人知道它已经在外推。
2. **所有人都在引用、但没人验证的规则。** 1997 年的 Lipinski 阈值还在套 2026 年的分子。
   我们拿 3,417 个已上市药、分四个批准年代实测了这些阈值，并重新校准。
3. **分数替人做决定。** 一个综合分把权衡关系藏起来了。我们输出**标签**，不输出判决。

这个项目的立场是相反的：**用真实数据校准、如实报告不确定性、拒绝替用户做决定。**

### 具体长什么样

每一条结构警报都附带实测判别力。打不过就降级：

| 规则 | 灵敏度 | 特异度 | MCC |
|---|---|---|---|
| 肝毒性警报 | 0.169 | 0.975 | 0.244 |
| hERG 三要素 | 0.275 | — | — |
| 致突变警报 | 0.349 | 0.894 | 0.283 |
| CYP2C9 | 0.021 | — | **−0.058** |

肝毒性规则漏掉 **5/5** 著名的肝毒性撤市药
（曲格列酮、溴芬酸、希美加群、罗美昔布、西他生坦）。
工具把这个数字印在警报旁边，技能层禁止用警报排除分子。

### 两个方法学发现

- **随机切分会把 ADMET 的 AUC 虚高 0.08–0.23。** 同一批模型做时间切分：
  DILI 0.840 vs 随机 0.988；CYP3A4 0.714 vs 0.943。
- **TDC 的 DILI 标注药来自 1980 年代。** 批准年份中位 1980，最晚 2009，≥2010 的一个都没有。
  任何用 TDC 训出来的「现代」模型，本质是 1980 年代化学空间的模型——包括我们的。

## 能力

| 能力 | 工具 |
|---|---|
| 身份核验、规范 SMILES、InChIKey | `standardize_molecules` |
| 描述符、类药性、PAINS | `calc_descriptors`、`check_druglike`、`filter_pains` |
| ADMET 规则引擎（带验证数字） | `predict_admet`、`assess_molecules` |
| 四途径分档 + **绝对硬约束** | `assess_for_route` |
| 工艺门槛（合成/手性/制剂/放大） | `assess_capability` |
| 相对同代上市药的市场定位 | `position_vs_market` |
| 靶点活性回归（带 conformal 区间 + 适用域） | `predict_activity` |
| 可得性查询 | `check_availability` |
| **垂直：中药查询** | `lookup_herb` |
| **垂直：天然产物空间定位** | `natural_product_context` |

**12 个通用工具 + 2 个垂直扩展。** 垂直层存在的理由：天然产物正是「数据不可靠」成为常态的地方，
而这恰恰是通用工具被设计出来要扛住的场景。见 [垂直扩展](#垂直扩展)。

## 快速开始

```bash
git clone <repo-url> D:/molchi
cd D:/molchi
powershell -ExecutionPolicy Bypass -File bundle/install.ps1
dsh plugin install D:/molchi/bundle
dsh plugin enable dsh-molchi
```

重启 DSH，说：「帮我评估这几个分子：CCO, c1ccccc1」。

手动安装与排错见 [bundle/README.zh.md](bundle/README.zh.md)。

## 它不能做什么

看任何输出之前先读这段。

- **没有活性数据。** 评的是「能不能成药」，不是「有没有效」。
- **毒性层很弱** —— 见上表。绝不能用警报排除分子。
- **适用域外的预测会被标记，而不是静默返回** —— 但被标记的预测依然不可信。
- **不做对接、不做生成、没有湿实验闭环。**
- **DILI 模型是 1980 年代的药训的。** 它在现代化学空间上饱和是**被记录下来的**，不是被修好的。

## 设计原则

1. **每个数字可追溯** —— 来自工具调用，不来自模型记忆
2. **输出标签不输出判决** —— 说「口服 A 档，被渗透性硬约束挡住」，不说「好药」
3. **说清不知道什么** —— 每份报告自带局限
4. **可复现** —— `python run_all.py` 验证环境与已发布数字

## 垂直扩展

两个天然产物工具是**可选的垂直层**，不是核心：

- `lookup_herb` —— SymMap 2.0 的 703 味中药
- `natural_product_context` —— 与 9,919 个天然产物比对 + 成分清单质检

为什么选天然产物？因为这个领域暴露了合成药 benchmark 掩盖掉的失效模式：
文献整理的成分清单不可靠、骨架远离模型适用域、标注活性数据几乎不存在。
**能在这里活下来的工具，在别处更值得信任。**

质检是真的在干活——demo 里它抓出了被误列为红景天成分的
**罗丹明（Rhodamine B，合成荧光染料）**，用了两个独立信号（天然产物相似度低 + 含反离子）。

这是实际生成的报告：

![报告预览](docs/report_preview.png)

## 架构

```
DSH (DeepSeek Harness)
 └── bundle: dsh-molchi                ← 一条命令安装
      ├── cordis.patch.yml  → 挂载官方 MCP 客户端
      └── skills/           → 通用 + 垂直的行为指南
                                    │
                    MCP server (server.py, 14 工具)
                                    │
        ┌────────────┬──────────────┼──────────────┐
     admet.py    profiles.py    models.py      npdata.py
     规则引擎     途径分档       统计模型       垂直数据
```

## 数据来源

| 数据 | 来源 | 许可 |
|---|---|---|
| 上市药参考分布 | [ChEMBL](https://www.ebi.ac.uk/chembl/) | CC BY-SA 3.0 |
| 规则验证标注 | [TDC](https://tdcommons.ai/) | MIT |
| 结构解析 | [PubChem](https://pubchem.ncbi.nlm.nih.gov/) | 公共领域 |
| 中药、天然产物 *（垂直）* | [SymMap 2.0](http://www.symmap.org) | 学术免费 |

**第三方数据不在本仓库重新分发。** 用 `python fetch_np_data.py` 自行下载。

## 状态

早期但诚实。评估管线可用且经过真实数据校准；DSH 插件能装，14 个工具都能注册。
缺的是：真实用户、湿实验验证、对接、生成。

[![M8ven Score](https://m8ven.ai/badge/mcp/kiki154546-molchi-74wn7z?v=3d43852d5602959a487b67d0a7a74b52)](https://m8ven.ai/mcp/kiki154546-molchi-74wn7z?s=readme)

## 许可

代码 MIT。数据版权归各数据源，见 [LICENSE](LICENSE)。
