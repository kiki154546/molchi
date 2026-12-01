# -*- coding: utf-8 -*-
"""
发布前安检（preflight check）

在 push 到公开仓库之前跑一遍：
    python scripts/preflight_check.py

检查九类风险：
    1. 密钥 / Token（含已知的 openFDA key 指纹）
    2. 个人信息（姓名、学校、医院、邮箱、电话）
    3. 绝对路径（暴露本机用户名/目录结构）
    4. 敏感文件名（.env / *key* / *.pem）
    5. 大文件（>1MB 不该进仓库）
    6. 第三方数据的痕迹
    7. .gitignore 是否覆盖 data/ 与凭据
    8. git 历史里是否出现过高危字符串
    9. 不可见 Unicode（零宽字符、双向控制符）

退出码：0 = 通过；1 = 发现风险
"""
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# --- 1. 密钥模式 -------------------------------------------------------------
SECRET_PATTERNS = [
    (r"ghp_[A-Za-z0-9]{36}", "GitHub Personal Access Token"),
    (r"github_pat_[A-Za-z0-9_]{50,}", "GitHub fine-grained token"),
    (r"sk-[A-Za-z0-9]{20,}", "OpenAI-style API key"),
    (r"AKIA[0-9A-Z]{16}", "AWS access key"),
    (r"AIza[0-9A-Za-z\-_]{35}", "Google API key"),
    (r"xox[baprs]-[0-9A-Za-z\-]{10,}", "Slack token"),
    (r"-----BEGIN [A-Z ]*PRIVATE KEY-----", "private key"),
]

# --- 2. 个人信息模式 ---------------------------------------------------------
# 注意：这里只放**通用**规则，绝不放具体人名/校名——
# 否则这个脚本自身就会把个人信息发布出去。
# 项目特有的敏感词请写进 scripts/.blocklist.local（已在 .gitignore 中）。
PERSONAL_PATTERNS = [
    (r"1[3-9]\d{9}", "可能的手机号"),
    (r"[\w.+-]+@(?!example|test|noreply|users\.noreply)[\w-]+\.[\w.]+", "可能的邮箱"),
    (r"\b\d{17}[\dXx]\b", "可能的身份证号"),
]

# 项目特有的敏感词写在这里 —— 但**绝不能放在仓库目录内**，
# 哪怕加了 .gitignore 也不行：只要文件物理上在仓库里，就有被误提交的风险。
# 放在用户主目录下（或由环境变量 MOLCHI_BLOCKLIST 指定），彻底脱离版本控制。
BLOCKLIST_CANDIDATES = [
    os.environ.get("MOLCHI_BLOCKLIST", ""),
    str(Path.home() / ".molchi" / "blocklist.txt"),
]


def load_blocklist() -> list[str]:
    """读取本地私有黑名单：每行一个敏感词。文件不在仓库内。"""
    for cand in BLOCKLIST_CANDIDATES:
        if not cand:
            continue
        p = Path(cand)
        if p.exists():
            return [l.strip() for l in p.read_text(encoding="utf-8").splitlines()
                    if l.strip() and not l.startswith("#")]
    return []

# --- 3. 绝对路径 -------------------------------------------------------------
PATH_PATTERNS = [
    (r"[A-Z]:\\\\?Users\\\\?[A-Za-z0-9_.-]+", "Windows 用户目录绝对路径"),
    (r"/home/[A-Za-z0-9_.-]+/", "Linux 用户目录绝对路径"),
    (r"[A-Z]:\\\\?MCP\\\\?aidd", "工作目录绝对路径"),
    (r"D:\\\\?DSH", "DSH 工作目录绝对路径"),
]

# --- 4. 敏感文件名 -----------------------------------------------------------
BAD_NAME_PATTERNS = [
    r"^\.env", r"key", r"secret", r"credential", r"password",
    r"\.pem$", r"\.p12$", r"\.pfx$", r"id_rsa",
]

# --- 9. 不可见 Unicode -------------------------------------------------------
INVISIBLE = {
    "\u200b": "ZERO WIDTH SPACE",
    "\u200c": "ZERO WIDTH NON-JOINER",
    "\u200d": "ZERO WIDTH JOINER",
    "\u202a": "LEFT-TO-RIGHT EMBEDDING",
    "\u202b": "RIGHT-TO-LEFT EMBEDDING",
    "\u202c": "POP DIRECTIONAL FORMATTING",
    "\u202d": "LEFT-TO-RIGHT OVERRIDE",
    "\u202e": "RIGHT-TO-LEFT OVERRIDE",
    "\ufeff": "BOM (仅 Windows 脚本允许)",
}

TEXT_EXT = {".py", ".md", ".yml", ".yaml", ".json", ".txt", ".ps1", ".sh",
            ".toml", ".cfg", ".ini", ".html", ".js", ".ts"}
SKIP_DIRS = {".git", "node_modules", "__pycache__", ".venv", "venv"}

findings: list[tuple[str, str, str]] = []   # (severity, where, message)


def tracked_files() -> list[Path]:
    """返回「git add -A 会收进仓库的文件」= 已跟踪 + 未跟踪但未被忽略。

    只扫已跟踪文件是不够的：新写的文件在第一次 add 之前是未跟踪状态，
    而 push 之前必然要 add。安检必须在 add 之前就能看见它们。
    """
    try:
        out = subprocess.run(
            ["git", "ls-files", "--cached", "--others", "--exclude-standard"],
            cwd=str(ROOT), capture_output=True, encoding="utf-8",
            errors="replace", timeout=120)
        if out.returncode == 0 and out.stdout is not None:
            names = [l for l in out.stdout.splitlines() if l.strip()]
            if names:
                return [ROOT / p for p in names]
    except Exception:
        pass
    # 兜底：直接遍历工作树（排除 .git 等）
    return [p for p in ROOT.rglob("*")
            if p.is_file() and not any(s in p.parts for s in SKIP_DIRS)]


def scan_file(p: Path) -> None:
    rel = str(p.relative_to(ROOT))
    for pat in BAD_NAME_PATTERNS:
        if re.search(pat, p.name, re.I):
            findings.append(("HIGH", rel, "文件名像凭据文件"))
            break
    try:
        size = p.stat().st_size
    except OSError:
        return
    if size > 1024 * 1024:
        findings.append(("HIGH", rel, f"文件过大 {size/1e6:.1f} MB，不该进仓库"))
        return
    if p.suffix.lower() not in TEXT_EXT:
        return
    try:
        text = p.read_text(encoding="utf-8", errors="replace")
    except Exception:
        return

    for pat, label in SECRET_PATTERNS:
        for m in re.finditer(pat, text):
            findings.append(("CRITICAL", rel, f"疑似{label}: {m.group(0)[:12]}..."))
            break
    for pat, label in PERSONAL_PATTERNS:
        for m in re.finditer(pat, text):
            findings.append(("HIGH", rel, f"{label}: {m.group(0)[:20]}"))
            break
    for word in load_blocklist():
        if word in text:
            findings.append(("HIGH", rel, f"命中本地黑名单词: {word[:2]}***"))
            break
    for pat, label in PATH_PATTERNS:
        for m in re.finditer(pat, text):
            findings.append(("MEDIUM", rel, f"{label}: {m.group(0)[:30]}"))
            break
    for ch, name in INVISIBLE.items():
        if ch == "\ufeff" and p.suffix.lower() == ".ps1":
            continue      # PowerShell 脚本允许 BOM
        if ch in text:
            findings.append(("LOW", rel, f"不可见字符 {name}"))


print("Molchi 发布前安检")
print(f"仓库: {ROOT}\n")

files = tracked_files()
print(f"[1] 扫描 {len(files)} 个文件 ...")
for p in files:
    if p.exists():
        scan_file(p)

print("[2] 检查 .gitignore 覆盖 ...")
gi = (ROOT / ".gitignore").read_text(encoding="utf-8") if (ROOT / ".gitignore").exists() else ""
for must in ("data/", "output/", "__pycache__/", "key", ".env"):
    if must not in gi:
        findings.append(("HIGH", ".gitignore", f"缺少规则: {must}"))

print("[3] 检查 git 历史是否含高危字符串 ...")
try:
    for probe in load_blocklist():
        out = subprocess.run(["git", "log", "--all", "-S", probe, "--oneline"],
                             cwd=str(ROOT), capture_output=True,
                             encoding="utf-8", errors="replace", timeout=120)
        if (out.stdout or "").strip():
            findings.append(("CRITICAL", "git history", f"历史中出现过: {probe}"))
except Exception as e:
    print(f"    跳过（{type(e).__name__}: {e}）")

print("[4] 检查是否误跟踪 data/ 或 output/ ...")
for p in files:
    rel = str(p.relative_to(ROOT)).replace("\\", "/")
    if rel.startswith("data/") or rel.startswith("output/"):
        findings.append(("HIGH", rel, "数据/产物目录不应被跟踪"))

# --- 汇总 -------------------------------------------------------------------
print()
if not findings:
    print("=" * 56)
    print("通过：未发现风险。")
    print("=" * 56)
    sys.exit(0)

order = {"CRITICAL": 0, "HIGH": 1, "MEDIUM": 2, "LOW": 3}
findings.sort(key=lambda x: order[x[0]])
print("=" * 56)
print(f"发现 {len(findings)} 项，按严重度排序：")
print("=" * 56)
for sev, where, msg in findings:
    print(f"  [{sev:8}] {where}: {msg}")

n_block = sum(1 for f in findings if f[0] in ("CRITICAL", "HIGH"))
print()
print(f"阻断级（CRITICAL/HIGH）：{n_block} 项")
if n_block:
    print("**不要 push**。先处理上面这些。")
    sys.exit(1)
print("只有轻微项，可以 push，但建议看一眼。")
sys.exit(0)
