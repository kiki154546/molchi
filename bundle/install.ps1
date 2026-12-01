# Molchi - one-command installer (Windows PowerShell)
#
# Why this script is ASCII-only: Windows PowerShell 5.1 reads a UTF-8 file
# WITHOUT a BOM as ANSI, which corrupts non-ASCII characters and breaks the
# parser. Keeping the script pure ASCII makes it immune to encoding damage no
# matter which editor is used. User-facing docs are in Chinese; this log is not.
#
# Usage:
#   powershell -ExecutionPolicy Bypass -File install.ps1
#
# Options:
#   -SkipData        skip the data download (if data/ already exists)
#   -Python <path>   use a specific Python interpreter

param(
    [switch]$SkipData,
    [string]$Python = ""
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $MyInvocation.MyCommand.Path
$Repo = Split-Path -Parent $Root          # bundle's parent = repo root
$DshHome = if ($env:DSH_HOME) { $env:DSH_HOME } else { Join-Path $env:USERPROFILE ".dsh" }

function Step($n, $msg) { Write-Host "`n[$n] $msg" -ForegroundColor Cyan }
function Ok($msg)   { Write-Host "    OK  $msg" -ForegroundColor Green }
function Warn($msg) { Write-Host "    !   $msg" -ForegroundColor Yellow }
function Fail($msg) { Write-Host "    X   $msg" -ForegroundColor Red; exit 1 }

Write-Host "Molchi installer" -ForegroundColor White
Write-Host "repo: $Repo"
Write-Host "DSH : $DshHome"

# ---------------------------------------------------------------- 1. Python
Step 1 "Locating Python"
if (-not $Python) {
    $cands = @()
    foreach ($c in @("python", "python3", "py")) {
        $cmd = Get-Command $c -ErrorAction SilentlyContinue
        if ($cmd) { $cands += $cmd.Source }
    }
    $cands += Get-ChildItem "$env:LOCALAPPDATA\Programs\Python\Python*\python.exe" -ErrorAction SilentlyContinue |
              ForEach-Object { $_.FullName }
    $cands += Get-ChildItem "$env:LOCALAPPDATA\Python\pythoncore-*\python.exe" -ErrorAction SilentlyContinue |
              ForEach-Object { $_.FullName }
    foreach ($c in $cands) {
        try {
            $v = & $c -c "import sys;print('%d.%d'%sys.version_info[:2])" 2>$null
            if ($v -and [version]$v -ge [version]"3.11") { $Python = $c; break }
        } catch { }
    }
}
if (-not $Python) { Fail "Python 3.11+ not found. Install it from https://www.python.org/downloads/" }
$ver = & $Python -c "import sys;print('%d.%d.%d'%sys.version_info[:3])"
Ok "$Python  (Python $ver)"

# ---------------------------------------------------------------- 2. Deps
Step 2 "Checking Python dependencies"
# One Python call for all modules: under $ErrorActionPreference=Stop, a per-module
# import turns stderr into a terminating error.
$check = @"
import importlib.util
mods = ['rdkit','numpy','scipy','sklearn','joblib','pandas','openpyxl','requests','mcp']
print(','.join(m for m in mods if importlib.util.find_spec(m) is None))
"@
$missing = (& $Python -c $check) -split ',' | Where-Object { $_ }
if ($missing.Count -gt 0) {
    Warn ("missing: " + ($missing -join ", "))
    $pkgs = $missing | ForEach-Object { if ($_ -eq "sklearn") { "scikit-learn" } else { $_ } }
    & $Python -m pip install --quiet @pkgs
    if ($LASTEXITCODE -ne 0) { Fail "pip install failed. Run manually: $Python -m pip install $($pkgs -join ' ')" }
    Ok "installed $($pkgs.Count) package(s)"
} else {
    Ok "all present"
}

# ---------------------------------------------------------------- 3. Data
if (-not $SkipData) {
    Step 3 "Downloading data (about 21 MB)"
    Push-Location $Repo
    try {
        & $Python fetch_np_data.py
        if ($LASTEXITCODE -ne 0) { Warn "data download failed; herb lookup will be unavailable (other tools work)" }
        else { Ok "SymMap data ready" }

        $cache = Join-Path $Repo "data\symmap\smit_structures.csv"
        if (-not (Test-Path $cache)) {
            Write-Host "    resolving structures (about 3 min, needs PubChem)..."
            & $Python resolve_np_structures.py
            if ($LASTEXITCODE -ne 0) { Warn "structure resolution failed; natural-product space will be unavailable" }
            else { Ok "structures resolved" }
        } else { Ok "structure cache found, skipping" }
    } finally { Pop-Location }
} else {
    Step 3 "Skipping data download"
}

# ---------------------------------------------------------------- 4. Config
Step 4 "Writing DSH plugin config"
$patch = Join-Path $Root "cordis.patch.yml"
if (-not (Test-Path $patch)) { Fail "cordis.patch.yml not found" }

# Escape a raw Windows path exactly once for a YAML double-quoted scalar:
# one literal backslash must appear as two characters in the file.
$pyEsc = $Python.Replace('\', '\\')
$repoEsc = $Repo.Replace('\', '\\')
$content = Get-Content $patch -Raw -Encoding UTF8
$content = [regex]::Replace($content, '(?m)^(\s*command:).*$', "`$1 `"$pyEsc`"")
$content = [regex]::Replace($content, '(?m)^(\s*-\s*")[^"]*server\.py(")', "`$1$repoEsc\\server.py`$2")
$content = [regex]::Replace($content, '(?m)^(\s*cwd:).*$', "`$1 `"$repoEsc`"")
[IO.File]::WriteAllText($patch, $content, (New-Object Text.UTF8Encoding $false))
Ok "command / args / cwd point to this machine"

# ---------------------------------------------------------------- 5. Skills
Step 5 "Installing skills"
$skillsRoot = Join-Path $Root "skills"
if (Test-Path $skillsRoot) {
    New-Item -ItemType Directory -Force -Path (Join-Path $DshHome "skills") | Out-Null
    Get-ChildItem $skillsRoot -Directory | ForEach-Object {
        $dst = Join-Path $DshHome ("skills\" + $_.Name)
        Copy-Item -Recurse -Force $_.FullName $dst
        Ok $_.Name
    }
} else { Warn "skills directory not found" }

# ---------------------------------------------------------------- 6. Self-check
Step 6 "Self-check"
Push-Location $Repo
try {
    & $Python run_all.py
    if ($LASTEXITCODE -eq 0) { Ok "all checks passed" }
    else { Warn "self-check reported failures; paste the output above into an issue" }
} finally { Pop-Location }

# ---------------------------------------------------------------- Done
Write-Host "`nDone." -ForegroundColor Green
Write-Host @"

Two steps the script cannot do for you:

  1. Install the plugin:
       dsh plugin install "$Root"
       dsh plugin enable dsh-molchi

  2. Restart DSH, then ask:
       assess these molecules: CCO, c1ccccc1

If you see "serverName aidd is already in use", you already have an MCP
connection named aidd -- delete it, or change serverName in cordis.patch.yml.
"@
