# Molchi · 分子麻薯 🍡

> 生成时间：2026-11-24 00:31　|　工具版本 aidd 0.15.0　|　可复现：`python demo_rhodiola.py`

## 一、药材信息

- **名称**：红景天（Hongjingtian）
- **基原**：Rhodiolae Crenulatae Radix Et Rhizoma
- **性味**：Sweet,Bitter,Calm
- **归经**：Lung,Heart
- **分类**：Tonifying And Replenishing Medicinal
- **来源**：SymMap 2.0（学术免费）

## 二、成分清单质检

**1/19 个成分被自动标记，建议人工核对：**

| 成分 | 标记 | 天然产物相似度 | 证据 |
|---|---|---|---|
| rhodamine | 天然产物空间相似度低，**可能不是本药材成分**；含反离子（盐/染料形式） | 0.253 | MW 479.0，最近邻 7-Acetoxy-2-Methylisoflavone |

> 这类误收在文献整理的成分清单里很常见——比如实验里作荧光探针的染料被误当成药材成分。本检查是**结构层面的提示**，不能判真伪，最终以文献原文为准。

## 三、成分总览（19 个）

| 成分 | MW | LogP | TPSA | logS | 口服档 | 口服硬约束 | 天然产物位置 |
|---|---|---|---|---|---|---|---|
| tyrosol | 138.2 | 0.93 | 40.5 | -1.59 | 🟢 A | 无 | 已知天然产物（1.0）|
| hydroxytyrosol | 154.2 | 0.63 | 60.7 | -1.47 | 🟢 A | 无 | 已知天然产物（1.0）|
| p-coumaric acid | 164.2 | 1.49 | 57.5 | -2.03 | 🟢 A | 无 | 已知天然产物（1.0）|
| gallic acid | 170.1 | 0.5 | 98.0 | -1.51 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| caffeic acid | 180.2 | 1.2 | 77.8 | -1.92 | 🟢 A | 无 | 已知天然产物（1.0）|
| crenulatin | 248.3 | -1.23 | 99.4 | -0.34 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| kaempferol | 286.2 | 2.28 | 111.1 | -3.55 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| catechin | 290.3 | 1.55 | 110.4 | -2.97 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| salidroside | 300.3 | -1.25 | 119.6 | -0.8 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| quercetin | 302.2 | 1.99 | 131.4 | -3.44 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| herbacetin | 302.2 | 1.99 | 131.4 | -3.44 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| gossypetin | 318.2 | 1.69 | 151.6 | -3.33 | 🟡 B | 有：渗透性受限（Caco-2=low） | 已知天然产物（1.0）|
| rosiridin | 332.4 | -0.53 | 119.6 | -1.1 | 🟢 A | 有：渗透性受限（Caco-2=medium） | 已知天然产物（1.0）|
| rosavin | 428.4 | -2.02 | 158.3 | -0.91 | 🟡 B | 有：渗透性受限（Caco-2=low） | 天然产物类似物（0.673）|
| rosarin | 428.4 | -2.02 | 158.3 | -0.84 | 🟡 B | 有：渗透性受限（Caco-2=low） | 已知天然产物（0.902）|
| rhodionin | 448.4 | 0.49 | 190.3 | -3.1 | 🟡 B | 有：渗透性受限（Caco-2=low） | 已知天然产物（0.707）|
| rhodamine | 479.0 | 2.56 | 56.7 | -4.4 | 🟡 B | 无 | 超出已知天然产物空间（0.253）|
| rhodiolin | 480.4 | 3.16 | 159.0 | -5.01 | 🟠 C | 有：渗透性受限（Caco-2=low）;溶解度受限（logS=-5.01） | 天然产物类似物（0.529）|
| rhodiosin | 610.5 | -1.69 | 269.4 | -2.44 | 🟠 C | 有：渗透性受限（Caco-2=low） | 天然产物类似物（0.691）|

## 四、关键发现

### 1. 口服可行的成分：4/19

满足「口服分档 A/B」且**没有绝对约束**的成分：

- **caffeic acid**：MW 180.2，LogP 1.2，logS -1.92，口服 A 档
- **p-coumaric acid**：MW 164.2，LogP 1.49，logS -2.03，口服 A 档
- **hydroxytyrosol**：MW 154.2，LogP 0.63，logS -1.47，口服 A 档
- **tyrosol**：MW 138.2，LogP 0.93，logS -1.59，口服 A 档

### 2. 被绝对约束挡住的成分：14/19

这些成分分档可能是 A/B，但**有硬约束**——按规则，硬约束优先于分档：

- **salidroside**（口服 A 档）：渗透性受限（Caco-2=medium）
- **crenulatin**（口服 A 档）：渗透性受限（Caco-2=medium）
- **rosavin**（口服 B 档）：渗透性受限（Caco-2=low）
- **rosarin**（口服 B 档）：渗透性受限（Caco-2=low）
- **rosiridin**（口服 A 档）：渗透性受限（Caco-2=medium）
- **rhodiosin**（口服 C 档）：渗透性受限（Caco-2=low）
- **rhodionin**（口服 B 档）：渗透性受限（Caco-2=low）
- **gallic acid**（口服 A 档）：渗透性受限（Caco-2=medium）
- **kaempferol**（口服 A 档）：渗透性受限（Caco-2=medium）
- **quercetin**（口服 A 档）：渗透性受限（Caco-2=medium）
- **herbacetin**（口服 A 档）：渗透性受限（Caco-2=medium）
- **gossypetin**（口服 B 档）：渗透性受限（Caco-2=low）
- **catechin**（口服 A 档）：渗透性受限（Caco-2=medium）
- **rhodiolin**（口服 C 档）：渗透性受限（Caco-2=low）;溶解度受限（logS=-5.01）

### 3. 天然产物空间定位

在 9919 个已知天然产物中检索：

- **已知天然产物**（相似度 ≥0.7）：15 个
  - salidroside → 最近邻 Rhodioloside（1.0）
  - crenulatin → 最近邻 Crenulatin（1.0）
  - rosiridin → 最近邻 Rosiridin（1.0）
  - tyrosol → 最近邻 Tyrosol（1.0）
  - hydroxytyrosol → 最近邻 Hydroxytyrosol（1.0）
- **天然产物类似物**（0.4–0.7）：3 个
- **超出已知空间**（<0.4）：1 个

## 五、这份报告不能告诉你什么

- **没有活性数据**。本报告只评估「能不能成药」，不回答「有没有效」。红景天苷的活性需要实验或专门的靶点模型。
- **毒性层很弱**。规则灵敏度实测 0.169（5 个肝毒性撤市药 0/5 命中），不能用来排除任何分子。
- **天然产物预测天然不可靠**。现有模型训练集以合成药为主，天然产物骨架在适用域之外。本报告给出的分档是**相对上市药的排位**，不是绝对结论。
- **成分清单来自文献整理**（19 个），不是 SymMap 全量映射（SymMap 批量下载不含中药-成分关系表）。完整成分需 TCMSP。

---

*数据来源：SymMap 2.0（中药/天然产物）· ChEMBL（参考分布）· TDC（规则验证）｜全部数字可由 `run_all.py` 重算*