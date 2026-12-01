# Molchi — DSH plugin

> An AI drug discovery agent for DeepSeek Harness.
> One sentence to get started: **"Assess these molecules for developability."**

Project home: [../README.md](../README.md)

---

## Install

### One command (recommended)

```powershell
powershell -ExecutionPolicy Bypass -File bundle\install.ps1
```

The script detects Python, installs dependencies, downloads data, resolves structures,
writes the config (with your local Python path), installs the skills, and runs self-checks.

Then two steps it cannot do for you:

```bash
dsh plugin install D:/molchi/bundle
dsh plugin enable dsh-molchi
```

Restart DSH and ask: *"assess these molecules: CCO, c1ccccc1"*.

> If the data download fails (network), the natural-product vertical is unavailable but the
> 12 general tools still work.

### Manual install

<details>
<summary>Expand</summary>

```bash
pip install rdkit numpy scipy scikit-learn joblib pandas openpyxl requests mcp
cd D:/molchi
python fetch_np_data.py           # 21 MB (vertical only)
python resolve_np_structures.py   # ~3 min
python run_all.py                 # self-check
dsh plugin install D:/molchi/bundle
dsh plugin enable dsh-molchi
xcopy /E /I "D:\molchi\bundle\skills" "%USERPROFILE%\.dsh\skills"
```

</details>

## What it provides

**12 general tools + 2 vertical extensions.**

| You say | It does |
|---|---|
| "assess these molecules" | identity → descriptors → ADMET → four-route tiers → hard constraints |
| "can any of these be oral?" | oral tiering + `hard_limits` (hard constraints outrank tiers) |
| "how hard is it to make?" | synthesis / chirality / formulation / scale-up |
| "where does this sit vs marketed drugs?" | era-matched percentile positioning |
| "what is this herb?" * | herb entity: Latin name, properties, meridians (vertical) |
| "are these constituents reliable?" * | natural product space positioning + quality screening (vertical) |

\* Vertical extension; requires the SymMap data download.

## What it cannot do

- **No activity data** — assesses developability, not efficacy
- **Weak toxicity layer** — alert sensitivity 0.169, missed 5/5 hepatotoxic withdrawals;
  **never use alerts to exclude**
- **Not fitted to natural products** — training sets are synthetic-drug dominated;
  natural product scaffolds sit outside the applicability domain
- **No docking, no generation**

## Two skills

After install, DSH has two skills:

- `molchi` — general molecular assessment (four iron rules + seven-step flow)
- `natural-products` — TCM / natural product vertical supplement

## Troubleshooting

**`serverName "aidd" is already in use`**

You already have an MCP connection named `aidd`. Either delete it
(Settings → MCP connectors) and let the plugin own it, or change `serverName`
in `cordis.patch.yml` (tools become `mcp__<name>__*`).

**Plugin installed but no tools appear**

1. Check `python server.py` starts on its own (waits on stdin; Ctrl+C to exit)
2. Verify `command` in `cordis.patch.yml`
3. Check the plugin settings page for errors

**`lookup_herb` returns nothing**

Run `python fetch_np_data.py` first — no data means no herb index.

## License

Code MIT. Data belongs to its sources — see [LICENSE](LICENSE).
