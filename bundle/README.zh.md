# Molchi — DSH 插件

> AI 药物发现智能体，跑在 DeepSeek Harness 里。
> 装上就能用的一句话：**「帮我评估这几个分子能不能做成药。」**

项目主页见 [../README.zh.md](../README.zh.md)。

---

## 安装

### 一条命令（推荐）

```powershell
powershell -ExecutionPolicy Bypass -File bundle\install.ps1
```

脚本会依次做：探测 Python → 装依赖 → 下载数据 → 解析结构 →
写好配置（自动填本机 Python 路径）→ 安装技能 → 跑自检。

然后只剩两步（脚本不能替你做）：

```bash
dsh plugin install D:\molchi\bundle
dsh plugin enable dsh-molchi
```

重启 DSH，说「帮我评估这几个分子：CCO, c1ccccc1」即可。

> 如果数据下载失败（网络问题），天然产物查询会不可用，但其余 12 个通用工具正常。

### 手动安装

<details>
<summary>展开</summary>

```bash
pip install rdkit numpy scipy scikit-learn joblib pandas openpyxl requests mcp
cd D:\molchi
python fetch_np_data.py           # 21 MB（仅垂直扩展需要）
python resolve_np_structures.py   # 约 3 分钟
python run_all.py                 # 自检
dsh plugin install D:\molchi\bundle
dsh plugin enable dsh-molchi
xcopy /E /I "D:\molchi\bundle\skills" "%USERPROFILE%\.dsh\skills"
```

</details>

## 它提供什么

**12 个通用工具 + 2 个垂直扩展。**

| 你说 | 它做什么 |
|---|---|
| 「评估这批分子」 | 身份核验 → 描述符 → ADMET → 四途径分档 → 绝对硬约束 |
| 「能不能口服」 | 口服分档 + `hard_limits`（硬约束优先于分档） |
| 「造它难不难」 | 工艺门槛四维：合成/手性/制剂/放大 |
| 「在上市药里算什么水平」 | 按批准年代匹配的分位定位 |
| 「这味药是什么」* | 中药实体：基原、性味、归经（垂直） |
| 「这些成分靠不靠谱」* | 天然产物空间定位 + 成分质检（垂直） |

\* 垂直扩展，需要先下载 SymMap 数据。

## 它不能做什么

- **不给活性数据** —— 评的是「能不能成药」，不是「有没有效」
- **毒性层很弱** —— 结构警报灵敏度 0.169，5 个肝毒性撤市药 0/5 命中，**不能用来排除**
- **不拟合天然产物** —— 模型训练集以合成药为主，天然产物骨架在适用域外
- **不做对接、不做生成**

## 两个技能

安装后 DSH 里会有两个技能：

- `molchi` —— 通用分子评审（四条铁律 + 七步流程）
- `natural-products` —— 中药/天然产物垂直补充

## 常见问题

**装完提示 `serverName "aidd" is already in use`**

你已经手动配置过叫 `aidd` 的 MCP 连接。二选一：
- 删掉手动连接（设置 → MCP 连接器），让插件接管
- 或改 `cordis.patch.yml` 里的 `serverName`（工具会变成 `mcp__<新名字>__*`）

**插件装了但工具没出现**

1. 确认 `python server.py` 能单独跑（会等 stdin，Ctrl+C 退出）
2. 检查 `cordis.patch.yml` 里的 `command` 路径
3. 插件设置页看报错

**`lookup_herb` 返回未找到**

先跑 `python fetch_np_data.py`。没有数据就没有中药索引。

## 许可

代码 MIT。数据版权归各数据源，见 [LICENSE](LICENSE)。
