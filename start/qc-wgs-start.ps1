# qc-wgs Start for Windows: double-click qc-wgs-start.bat (or run this file in PowerShell).
# Asks for the input file; drag the file into the window (the path is inserted) or type the path.
# Checks for a new release, runs qc-wgs
# with a progress display and shows the result.
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
try { [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12 } catch {}

$Repo = 'pjlabsdev/qc-wgs'
$Here = Split-Path -Parent $MyInvocation.MyCommand.Path

# language: QC_WGS_LANG=de|en wins, otherwise German on a German system, otherwise English
if ($env:QC_WGS_LANG -like 'de*') { $DE = $true }
elseif ($env:QC_WGS_LANG -like 'en*') { $DE = $false }
else { $DE = (Get-Culture).TwoLetterISOLanguageName -eq 'de' }
function T([string]$de, [string]$en) { if ($DE) { $de } else { $en } }

# ── display (PJ Labs: gold accent) ───────────────────────────────────────────
$W = 64
function Line([string]$left, [string]$right, [string]$color = 'DarkYellow') {
  $gap = [Math]::Max(1, $W - 2 - $left.Length - $right.Length)
  Write-Host ('  ' + $left) -NoNewline -ForegroundColor $color
  Write-Host ((' ' * $gap) + $right) -ForegroundColor DarkGray
}
function Divider { Write-Host ('  ' + ([string][char]0x2500) * ($W - 2)) -ForegroundColor DarkGray }
function Ok([string]$label, [string]$detail, [string]$time) {
  $l = if ($detail) { "$label  $detail" } else { $label }
  $gap = [Math]::Max(1, $W - 6 - $l.Length - $time.Length)
  Write-Host '    ' -NoNewline; Write-Host ([char]0x2713) -NoNewline -ForegroundColor Green
  Write-Host " $label" -NoNewline
  if ($detail) { Write-Host "  $detail" -NoNewline -ForegroundColor DarkGray }
  Write-Host ((' ' * $gap) + $time) -ForegroundColor DarkGray
}
function Fail([string]$label, [string]$detail) {
  Write-Host '    ' -NoNewline; Write-Host ([char]0x2717 + " $label  $detail") -ForegroundColor Red
}
function Secs($t0) { '{0:N1}s' -f ((Get-Date) - $t0).TotalSeconds }
function Finish([int]$code = 0) {
  Write-Host ''
  Read-Host (T '  Enter zum Schließen' '  Press Enter to close') | Out-Null
  exit $code
}
function Ask([string]$de, [string]$en) {
  Write-Host ''
  Write-Host ('  ' + (T $de $en))
  Write-Host '  > ' -NoNewline -ForegroundColor DarkYellow
  return [Console]::ReadLine()
}
function CleanPath([string]$p) {
  if ($null -eq $p) { return '' }
  $p = $p.Trim()
  if ($p.Length -ge 2 -and (($p.StartsWith('"') -and $p.EndsWith('"')) -or ($p.StartsWith("'") -and $p.EndsWith("'")))) { $p = $p.Substring(1, $p.Length - 2) }
  if ($p.StartsWith('& ')) { $p = CleanPath $p.Substring(2) }
  return $p
}
function AskPath([string]$de, [string]$en, [switch]$AllowEmpty) {
  while ($true) {
    $p = CleanPath (Ask $de $en)
    if ($p -eq '' -and $AllowEmpty) { return '' }
    if ($p -ne '' -and (Test-Path -LiteralPath $p -PathType Leaf)) { return (Resolve-Path -LiteralPath $p).Path }
    Write-Host ('  ' + (T 'Datei nicht gefunden:' 'File not found:') + " $p") -ForegroundColor Red
  }
}
# runs a program with a spinner; returns its exit code (output goes to $WorkLog)
$Frames = @([char]0x280B, [char]0x2819, [char]0x2839, [char]0x2838, [char]0x283C, [char]0x2834, [char]0x2826, [char]0x2827, [char]0x2807, [char]0x280F)
function Quote([string]$a) { if ($a -match '[\s"]') { '"' + ($a -replace '"', '\"') + '"' } else { $a } }
function Step([string]$label, [string]$exe, [string[]]$argv, [string]$log) {
  $p = Start-Process -FilePath $exe -ArgumentList (($argv | ForEach-Object { Quote $_ }) -join ' ') -NoNewWindow -PassThru -RedirectStandardOutput $log -RedirectStandardError "$log.err"
  $i = 0
  while (-not $p.HasExited) {
    Write-Host ("`r    " + $Frames[$i % 10] + " $label   ") -NoNewline -ForegroundColor DarkYellow
    Start-Sleep -Milliseconds 100; $i++
  }
  $p.WaitForExit()
  Write-Host ("`r" + (' ' * ($W + 4)) + "`r") -NoNewline
  if (Test-Path "$log.err") { Get-Content "$log.err" | Add-Content $log; Remove-Item "$log.err" -ErrorAction SilentlyContinue }
  return $p.ExitCode
}
function Download([string]$url, [string]$target) {
  try { Invoke-WebRequest -Uri $url -OutFile $target -UseBasicParsing; return $true } catch { return $false }
}

Clear-Host
$Host.UI.RawUI.WindowTitle = 'qc-wgs'
Write-Host ''
Line 'qc-wgs' (Get-Date -Format 'dd.MM.yyyy  HH:mm')
Write-Host ('  ' + (T 'Qualität einer Probe · nur für Forschung (RUO)' 'Quality of a sample · research use only (RUO)')) -ForegroundColor DarkGray
Divider

# qc-wgs.exe: next to this file or in the repository build
$Bin = Join-Path $Here 'qc-wgs.exe'
$built = Join-Path (Split-Path -Parent $Here) 'target\release\qc-wgs.exe'
if (-not (Test-Path $Bin) -and (Test-Path $built)) { $Bin = $built }
if (-not (Test-Path $Bin)) {
  # no program (for example the "Source code" ZIP of a release): offer the ready Windows package
  Write-Host ''
  Write-Host ('  ' + (T 'Das Programm qc-wgs.exe wurde neben dieser Datei nicht gefunden.' 'The qc-wgs.exe program was not found next to this file.')) -ForegroundColor Red
  Write-Host ('  ' + (T 'Das fertige Programm kann von GitHub geladen werden (qc-wgs-windows-x86_64.zip, etwa 2 MB).' 'The ready program can be downloaded from GitHub (qc-wgs-windows-x86_64.zip, about 2 MB).')) -ForegroundColor DarkGray
  $yn = Ask 'Jetzt herunterladen? [J/n]' 'Download it now? [Y/n]'
  $got = $false
  if ($yn -notmatch '^[nN]') {
    $tmp = Join-Path $env:TEMP ('qc-wgs-fetch-' + [Guid]::NewGuid().ToString('N'))
    New-Item -ItemType Directory -Path $tmp | Out-Null
    $zip = Join-Path $tmp 'qc-wgs-windows-x86_64.zip'
    $t0 = Get-Date
    Write-Host ''
    if (Download "https://github.com/$Repo/releases/latest/download/qc-wgs-windows-x86_64.zip" $zip) {
      Ok 'Download' 'qc-wgs-windows-x86_64.zip' (Secs $t0)
      try {
        Expand-Archive -LiteralPath $zip -DestinationPath (Join-Path $tmp 'x') -Force
        $exe = Get-ChildItem -Path (Join-Path $tmp 'x') -Recurse -Filter 'qc-wgs.exe' | Select-Object -First 1
        if ($exe) { Copy-Item -LiteralPath $exe.FullName -Destination $Bin -Force; $got = $true }
      } catch { }
    }
    Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
  }
  if (-not $got) {
    Write-Host ('  ' + (T "Das fertige Paket: https://github.com/$Repo/releases/latest (nicht das Quelltext-ZIP). Aus dem Quelltext: cargo build --release" "Ready packages: https://github.com/$Repo/releases/latest (not the source code ZIP). From source: cargo build --release")) -ForegroundColor DarkGray
    Finish 1
  }
  Unblock-File -LiteralPath $Bin -ErrorAction SilentlyContinue
  Ok (T 'Programm' 'Program') ((& $Bin --version) -join ' ') ''
}
Unblock-File -LiteralPath $Bin -ErrorAction SilentlyContinue
$WorkLog = Join-Path $env:TEMP ('qc-wgs-start-' + [Guid]::NewGuid().ToString('N') + '.log')

# ── update: on every start ask GitHub for the latest release and offer it (QC_WGS_NO_UPDATE=1 skips) ──
function VerNum([string]$v) {
  $v = ($v -replace '^v', '') -replace '[-+].*$', ''
  $p = $v.Split('.') + @('0', '0', '0')
  return [int64]$p[0] * 100000000 + [int64]$p[1] * 10000 + [int64]$p[2]
}
function Newer([string]$latest, [string]$cur) {
  $a = VerNum $latest; $b = VerNum $cur
  if ($a -gt $b) { return $true }
  return ($a -eq $b -and $cur.Contains('-') -and -not $latest.Contains('-'))
}
if ($env:QC_WGS_NO_UPDATE -ne '1') {
  try {
    $cur = ((& $Bin --version) -split '\s+')[1]
    $rel = Invoke-RestMethod -Uri "https://api.github.com/repos/$Repo/releases/latest" -TimeoutSec 5 -Headers @{ Accept = 'application/vnd.github+json' }
    $latest = ($rel.tag_name -replace '^v', '')
    if ($latest -and $cur -and (Newer $latest $cur)) {
      Write-Host ''
      Line (T 'Neue Version verfügbar' 'New version available') "$cur -> $latest"
      $yn = Ask 'Jetzt aktualisieren? [j/N]' 'Update now? [y/N]'
      if ($yn -match '^[jJyY]') {
        $tmp = Join-Path $env:TEMP ('qc-wgs-update-' + [Guid]::NewGuid().ToString('N'))
        New-Item -ItemType Directory -Path $tmp | Out-Null
        $zip = Join-Path $tmp 'qc-wgs-windows-x86_64.zip'
        $t0 = Get-Date
        Write-Host ''
        if (Download "https://github.com/$Repo/releases/download/v$latest/qc-wgs-windows-x86_64.zip" $zip) {
          Ok 'Download' 'qc-wgs-windows-x86_64.zip' (Secs $t0)
          $t0 = Get-Date
          Expand-Archive -LiteralPath $zip -DestinationPath (Join-Path $tmp 'x') -Force
          $exe = Get-ChildItem -Path (Join-Path $tmp 'x') -Recurse -Filter 'qc-wgs.exe' | Select-Object -First 1
          if ($exe) {
            # everything of the package replaces its copy here; ref\ and other files stay
            Get-ChildItem -LiteralPath $exe.DirectoryName | Copy-Item -Destination $Here -Recurse -Force
            Get-ChildItem -LiteralPath $Here -Recurse | Unblock-File -ErrorAction SilentlyContinue
            Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
            Ok 'Update' $latest (Secs $t0)
            Write-Host ('  ' + (T 'Startet neu …' 'Restarting …')) -ForegroundColor DarkGray
            Start-Sleep -Seconds 1
            $env:QC_WGS_NO_UPDATE = '1'
            $a = @('-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', (Join-Path $Here 'qc-wgs-start.ps1'))
            & powershell.exe @a
            exit $LASTEXITCODE
          } else { Fail 'Update' (T 'Programm fehlt im Paket' 'program missing in the package') }
        } else { Fail 'Download' 'qc-wgs-windows-x86_64.zip' }
        Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
      }
    }
  } catch { }
}

# ── input ─────────────────────────────────────────────────────────────────────
function Stop([string]$msg) { Write-Host "  $msg" -ForegroundColor Red; Finish 1 }
$In = AskPath 'BAM, CRAM oder FASTQ (R1) hier hineinziehen oder Pfad eingeben, dann Enter:' 'Drop a BAM, CRAM or FASTQ (R1) here or enter its path, then press Enter:'
$lower = $In.ToLowerInvariant()
$extra = @(); $In2 = ''
$isFq = $lower -match '\.(fq|fastq)(\.gz)?$'
if ($lower.EndsWith('.bam')) {
  $kind = '--bam'
  if (-not ((Test-Path -LiteralPath "$In.bai") -or (Test-Path -LiteralPath ([IO.Path]::ChangeExtension($In, '.bai'))) -or (Test-Path -LiteralPath "$In.csi"))) {
    Write-Host ('  ' + (T 'Ohne Index (.bai) neben der BAM dauert es länger.' 'Without an index (.bai) next to the BAM it takes longer.')) -ForegroundColor DarkGray
  }
} elseif ($lower.EndsWith('.cram')) {
  $kind = '--cram'
  $ref = AskPath 'Referenzgenom (FASTA) der CRAM hineinziehen; nur Enter, wenn die CRAM keine braucht:' 'Drop the reference genome (FASTA) of the CRAM; just press Enter if the CRAM needs none:' -AllowEmpty
  if ($ref -ne '') { $extra = @('--ref', $ref) }
} elseif ($isFq) {
  $kind = '--fastq'
  # R2 by its name (R1 -> R2, _1 -> _2), else asked
  foreach ($c in @(($In -replace '_R1([_.])', '_R2$1'), ($In -replace '_1(\.f(ast)?q)', '_2$1'), ($In -replace '\.R1\.', '.R2.'))) {
    if ($c -ne $In -and (Test-Path -LiteralPath $c -PathType Leaf)) { $In2 = $c; break }
  }
  if ($In2 -eq '') { $In2 = AskPath 'Zweite FASTQ-Datei (R2) hineinziehen; nur Enter, wenn es keine gibt:' 'Drop the second FASTQ file (R2); just press Enter if there is none:' -AllowEmpty }
  if ($In2 -ne '') {
    $extra = @('--fastq2', $In2)
    Write-Host ('  R2: ' + [IO.Path]::GetFileName($In2)) -ForegroundColor DarkGray
  }
} else {
  Stop (T 'Unbekanntes Format. Erlaubt sind BAM, CRAM oder FASTQ.' 'Unknown format. Allowed are BAM, CRAM or FASTQ.')
}

$S = [IO.Path]::GetFileName($In)
foreach ($x in @('.fastq.gz', '.fq.gz', '.fastq', '.fq', '.bam', '.cram')) { if ($S.ToLowerInvariant().EndsWith($x)) { $S = $S.Substring(0, $S.Length - $x.Length); break } }
if ($isFq) { $S = $S -replace '_S\d+_L\d{3}_R1_001$', '' -replace '_L\d{3}_R1_001$', '' -replace '_R1_001$', '' -replace '([._])[Rr]?1$', '' }
$S = $S -replace '[^A-Za-z0-9._-]', '_'   # spaces or quotes in a file name break nothing
if ($S -eq '') { $S = 'sample' }
$Downloads = Join-Path $env:USERPROFILE 'Downloads'
$Out = Join-Path $Downloads "qc-wgs-$S"; $n = 2
while (Test-Path (Join-Path $Out "$S.json")) { $Out = Join-Path $Downloads "qc-wgs-$S-$n"; $n++ }
$Threads = [Environment]::ProcessorCount

Write-Host ''
Divider
Line (T 'Probe' 'Sample') $S 'Gray'
Line (T 'Eingabe' 'Input') ([IO.Path]::GetFileName($In)) 'Gray'
Line (T 'Ausgabe' 'Output') $Out 'Gray'
Line 'Threads' "$Threads" 'Gray'
Divider
Ask 'Start mit Enter (oder Strg-C zum Abbrechen)' 'Press Enter to start (or Ctrl-C to cancel)' | Out-Null
New-Item -ItemType Directory -Path $Out -Force | Out-Null
$Log = Join-Path $Out "$S.out.txt"; $Err = Join-Path $Out "$S.err.txt"
$Prefix = Join-Path $Out $S
$Host.UI.RawUI.WindowTitle = "qc-wgs · $S"
if ($DE) { $env:QC_WGS_LANG = 'de' } else { $env:QC_WGS_LANG = 'en' }   # language of the result page PREFIX.html

$argv = @('qc', $kind, $In) + $extra + @('--out', $Prefix, '--threads', "$Threads")

Write-Host ''
$start = Get-Date
$p = Start-Process -FilePath $Bin -ArgumentList (($argv | ForEach-Object { Quote $_ }) -join ' ') -NoNewWindow -PassThru -RedirectStandardOutput $Log -RedirectStandardError $Err
$i = 0; $phase = 1; $t0 = $start
$RunLog = "$Prefix.log.jsonl"
$lCount = T 'Reads zählen' 'Counting reads'; $lEval = T 'Auswerten' 'Evaluating'
# the run log is open in the program, so it is read with shared access
function RunLogText {
  if (-not (Test-Path -LiteralPath $RunLog)) { return '' }
  try {
    $f = [IO.File]::Open($RunLog, 'Open', 'Read', 'ReadWrite'); $r = New-Object IO.StreamReader($f)
    $x = $r.ReadToEnd(); $r.Close(); return $x
  } catch { return '' }
}
# moves on through the phases the run log has reached; also called after the end
function Advance {
  $txt = RunLogText
  if ($script:phase -eq 1 -and $txt -match '"kind":"end"[^\n]*"step":"count"') {
    Write-Host ("`r" + (' ' * ($W + 4)) + "`r") -NoNewline
    Ok $lCount '' (Secs $script:t0); $script:phase = 2; $script:t0 = Get-Date
  }
  if ($script:phase -eq 2 -and $txt -match '"kind":"end"[^\n]*"step":"evaluate"') {
    Ok $lEval '' (Secs $script:t0); $script:phase = 3; $script:t0 = Get-Date
  }
  return $txt
}
while (-not $p.HasExited) {
  $txt = Advance
  $label = switch ($phase) { 1 { $lCount } 2 { $lEval } default { T 'Ergebnis schreiben' 'Writing results' } }
  $prog = ''
  if ($phase -eq 1 -and $txt) { $ms = [regex]::Matches($txt, '"done":(\d+)[^\n]*"kind":"progress"[^\n]*"total":(\d+)'); if ($ms.Count -gt 0) { $m = $ms[$ms.Count - 1]; $prog = '  ' + [math]::Round(100 * [double]$m.Groups[1].Value / [math]::Max(1, [double]$m.Groups[2].Value)) + ' %' } }
  Write-Host ("`r    " + $Frames[$i % 10] + " $label$prog   ") -NoNewline -ForegroundColor DarkYellow
  Start-Sleep -Milliseconds 120; $i++
}
$p.WaitForExit()
Write-Host ("`r" + (' ' * ($W + 4)) + "`r") -NoNewline
if ($p.ExitCode -ne 0 -or -not (Test-Path -LiteralPath "$Prefix.json")) {
  Fail (T 'Abgebrochen' 'Stopped') ''
  Get-Content -LiteralPath $Err -Tail 15 -Encoding UTF8 | ForEach-Object { Write-Host "    $_" -ForegroundColor DarkGray }
  Finish 1
}
Advance | Out-Null
Write-Host ''
Line (T 'Fertig' 'Done') (Secs $start) 'Green'
Write-Host ''
# the key findings, as the program prints them
Get-Content -LiteralPath $Log -Encoding UTF8 | ForEach-Object { Write-Host "  $_" }
if ((Get-Item -LiteralPath $Err).Length -eq 0) { Remove-Item -LiteralPath $Err }
Write-Host ''
Write-Host "  $Out" -ForegroundColor DarkGray
$Host.UI.RawUI.WindowTitle = "qc-wgs · $S · " + (T 'fertig' 'done')
Invoke-Item -LiteralPath $Out
if (Test-Path "$Prefix.html") { Invoke-Item -LiteralPath "$Prefix.html" }
Finish 0
