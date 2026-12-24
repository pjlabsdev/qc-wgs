#!/bin/bash
# qc-wgs Start: double-click (macOS: .command opens in Terminal) or run `bash qc-wgs-start.command`.
# Asks for the input file; drag the file into the window (Terminal inserts its path) or type the path.
# Runs qc-wgs with an animated progress display
# and shows the result.
set -u
# a UTF-8 character set for the display; macOS has en_US.UTF-8, Linux systems mostly C.UTF-8
case "${LC_ALL:-${LC_CTYPE:-${LANG:-}}}" in
  *UTF-8*|*utf8*) ;;
  *) if [ "$(uname -s)" = Darwin ]; then export LC_CTYPE=en_US.UTF-8; else export LC_CTYPE=C.UTF-8; fi ;;
esac

HERE="$(cd "$(dirname "$0")" && pwd)"

# language: QC_WGS_LANG=de|en wins, otherwise German on a German system, otherwise English
case "${QC_WGS_LANG:-}" in
  de*) DE=1 ;;
  en*) DE=0 ;;
  *) case "${LC_ALL:-${LC_MESSAGES:-${LANG:-}}}" in
       de*) DE=1 ;;
       *) if [ "$(defaults read -g AppleLocale 2>/dev/null | cut -c1-2)" = "de" ]; then DE=1; else DE=0; fi ;;
     esac ;;
esac
tr_() { if [ "$DE" = 1 ]; then printf '%s' "$1"; else printf '%s' "$2"; fi; }

# ── display (PJ Labs: gold accent, no bold) ──────────────────────────────────
TTY=0; [ -t 1 ] && TTY=1
if [ "$TTY" = 1 ] && [ -z "${NO_COLOR:-}" ]; then
  RST=$'\e[0m'; ACC=$'\e[38;5;178m'; OK=$'\e[38;5;71m'; ERR=$'\e[38;5;167m'; MUT=$'\e[38;5;244m'; FNT=$'\e[38;5;238m'
else
  RST=""; ACC=""; OK=""; ERR=""; MUT=""; FNT=""
fi
W=64
FRAMES=(⠋ ⠙ ⠹ ⠸ ⠼ ⠴ ⠦ ⠧ ⠇ ⠏)
PID=""
rep() { local o="" i=0; while [ "$i" -lt "$2" ]; do o="$o$1"; i=$((i + 1)); done; printf '%s' "$o"; }
cursor() { [ "$TTY" = 1 ] && printf '\e[?25%s' "$1"; }
title() { [ "$TTY" = 1 ] && printf '\e]0;%s\a' "$1"; }
now() { perl -MTime::HiRes=time -e 'printf "%.3f", time' 2>/dev/null || date +%s; }
secs() { awk -v a="$1" -v b="$(now)" 'BEGIN { printf "%.1fs", b - a }'; }
row() {  # row INDENT LEFT RIGHT [COLOUR_LEFT] [COLOUR_RIGHT]
  local gap=$((W - $1 - ${#2} - ${#3})); [ "$gap" -lt 1 ] && gap=1
  printf '%s%s%s%s%s%s%s%s\n' "$(rep ' ' "$1")" "${4:-}" "$2" "$RST" "$(rep ' ' "$gap")" "${5:-$MUT}" "$3" "$RST"
}
divider() { printf '  %s%s%s\n' "$FNT" "$(rep ─ $((W - 2)))" "$RST"; }
result() {  # result ok|fail LABEL DETAIL TIME
  local sym="✓" col="$OK" l="$2"; [ "$1" = fail ] && sym="✗" && col="$ERR"
  [ -n "$3" ] && l="$l  $3"
  local gap=$((W - 6 - ${#l} - ${#4})); [ "$gap" -lt 1 ] && gap=1
  local text="$2"; [ -n "$3" ] && text="$text  $MUT$3$RST"; [ "$1" = fail ] && text="$ERR$2${3:+  $3}$RST"
  printf '    %s%s%s %s%s%s%s%s\n' "$col" "$sym" "$RST" "$text" "$(rep ' ' "$gap")" "$MUT" "$4" "$RST"
}
spin() { [ "$TTY" = 1 ] && printf '\r\e[2K    %s%s%s %s' "$ACC" "${FRAMES[$(($1 % 10))]}" "$RST" "$2"; }
clearline() { [ "$TTY" = 1 ] && printf '\r\e[2K'; }
bar() {  # bar DONE TOTAL WIDTH
  local n=0; [ "$2" -gt 0 ] && n=$(($1 * $3 / $2)); [ "$n" -gt "$3" ] && n=$3
  printf '%s%s%s%s%s' "$ACC" "$(rep ━ "$n")" "$FNT" "$(rep ━ $(($3 - n)))" "$RST"
}
group() { local sep=","; [ "$DE" = 1 ] && sep="."; printf '%s' "$1" | perl -pe "1 while s/^(\\d+)(\\d{3})/\$1$sep\$2/"; }
ask() { printf '\n  %s\n  %s>%s ' "$(tr_ "$1" "$2")" "$ACC" "$RST"; }
finish() { cursor h; printf '\n'; printf '  %s%s%s' "$MUT" "$(tr_ "Enter zum Schließen" "Press Enter to close")" "$RST"; read -r _; exit "${1:-0}"; }
trap 'cursor h' EXIT
trap 'cursor h; [ -n "$PID" ] && kill "$PID" 2>/dev/null; exit 130' INT TERM HUP

# runs a command in the background with a spinner: step LABEL COMMAND …  (sets T0 for the result line)
step() {
  local label=$1; shift
  T0=$(now)
  if [ "$TTY" = 1 ]; then
    "$@" >"$WORKLOG" 2>&1 & PID=$!; local i=0
    cursor l
    while kill -0 "$PID" 2>/dev/null; do spin "$i" "$label"; i=$((i + 1)); sleep 0.08; done
    wait "$PID"; local rc=$?; PID=""; clearline; return $rc
  else
    "$@" >"$WORKLOG" 2>&1
  fi
}

# HTTP with curl, or wget where curl is missing (a fresh Linux system often has only wget):
# http URL OUT [SECONDS] [HEADER]; OUT - writes to stdout
http() {
  local url="$1" out="$2" t="${3:-}" h="${4:-}"
  if command -v curl >/dev/null 2>&1; then
    curl -fsSL ${t:+--max-time "$t"} ${h:+-H "$h"} -o "$out" "$url"
  elif command -v wget >/dev/null 2>&1; then
    wget -q ${t:+-T "$t" -t 1} ${h:+--header="$h"} -O "$out" "$url" || { [ "$out" != - ] && rm -f "$out"; return 1; }
  else
    return 1
  fi
}
have_http() { command -v curl >/dev/null 2>&1 || command -v wget >/dev/null 2>&1; }
# size in bytes announced by the server (0 when unknown)
http_size() {
  if command -v curl >/dev/null 2>&1; then
    curl -fsSLI "$1" 2>/dev/null
  else
    wget -q -S --spider "$1" 2>&1
  fi | awk 'tolower($1)=="content-length:"{v=$2} END{gsub("\r","",v); print v+0}'
}
# unpack a ZIP (update)
unzip_to() { command -v unzip >/dev/null 2>&1 && unzip -o -q "$1" -d "$2"; }

# download with progress bar: download URL TARGET
download() {
  T0=$(now)
  if [ "$TTY" = 1 ]; then
    local total; total=$(http_size "$1")
    http "$1" "$2" 2>/dev/null & PID=$!; local i=0 size
    cursor l
    while kill -0 "$PID" 2>/dev/null; do
      size=$(stat -f %z "$2" 2>/dev/null || stat -c %s "$2" 2>/dev/null || echo 0)
      if [ "${total:-0}" -gt 0 ]; then
        spin "$i" "Download  $(bar "$size" "$total" 24)  $MUT$(awk -v s="$size" -v t="$total" 'BEGIN{printf "%5.1f / %.1f MB", s/1048576, t/1048576}')$RST"
      else
        spin "$i" "Download  $MUT$(awk -v s="$size" 'BEGIN{printf "%.1f MB", s/1048576}')$RST"
      fi
      i=$((i + 1)); sleep 0.1
    done
    wait "$PID"; local rc=$?; PID=""; clearline; return $rc
  else
    http "$1" "$2"
  fi
}

# a path as dragged into Terminal: quotes or backslash escapes, trailing space
clean() {
  local p="$1"
  p="${p#"${p%%[![:space:]]*}"}"; p="${p%"${p##*[![:space:]]}"}"
  case "$p" in \'*\') p="${p#\'}"; p="${p%\'}" ;; \"*\") p="${p#\"}"; p="${p%\"}" ;; *) p="$(printf '%s' "$p" | sed 's/\\\(.\)/\1/g')" ;; esac
  case "$p" in "~/"*) p="$HOME/${p#\~/}" ;; esac
  printf '%s' "$p"
}

askpath() {  # $1 de, $2 en, $3 allow empty
  local p
  while true; do
    ask "$1" "$2"; IFS= read -r p || finish 1
    p="$(clean "$p")"
    if [ -z "$p" ] && [ "${3:-}" = empty ]; then REPLY_PATH=""; return; fi
    if [ -f "$p" ]; then REPLY_PATH="$p"; return; fi
    printf '  %s%s %s%s\n' "$ERR" "$(tr_ "Datei nicht gefunden:" "File not found:")" "$p" "$RST"
  done
}

# release packages on GitHub; the one for this system
REPO="pjlabsdev/qc-wgs"
asset_name() {
  case "$(uname -s)" in
    Darwin) echo "qc-wgs-macos.zip" ;;
    Linux) case "$(uname -m)" in x86_64|amd64) echo "qc-wgs-linux-x86_64.zip" ;; *) echo "" ;; esac ;;
    *) echo "" ;;
  esac
}

# qc-wgs program: next to this file, in the repository build, or in PATH
BIN=""
for c in "$HERE/qc-wgs" "$HERE/bin/qc-wgs" "$HERE/../target/release/qc-wgs" "$(command -v qc-wgs 2>/dev/null)"; do
  if [ -n "$c" ] && [ -x "$c" ]; then BIN="$c"; break; fi
done
WORKLOG="$(mktemp -t qc-wgs-start.XXXXXX)"
# a ZIP unpacked after a browser download marks the program as quarantined, and macOS then stops it
# at once; this file was started on purpose, so the mark is removed
# (the whole folder, so that this file also opens later without the warning)
command -v xattr >/dev/null 2>&1 && xattr -dr com.apple.quarantine "$HERE" 2>/dev/null
[ -n "$BIN" ] && command -v xattr >/dev/null 2>&1 && xattr -d com.apple.quarantine "$BIN" 2>/dev/null

# ── header ───────────────────────────────────────────────────────────────────
clear 2>/dev/null
title "qc-wgs"
printf '\n'
row 2 "qc-wgs" "$(date '+%d.%m.%Y  %H:%M')" "$ACC" "$MUT"
printf '  %s%s%s\n' "$MUT" "$(tr_ "Qualität einer Probe · nur für Forschung (RUO)" "Quality of a sample · research use only (RUO)")" "$RST"
divider
# no program (for example the "Source code" ZIP of a release): offer the ready package of this system
fetch_program() {
  local asset tmp f
  asset="$(asset_name)"
  [ -n "$asset" ] && have_http || return 1
  # without unzip the same package as .tar.gz (tar is always there)
  command -v unzip >/dev/null 2>&1 || asset="${asset%.zip}.tar.gz"
  printf '  %s%s%s\n' "$MUT" "$(tr_ "Das fertige Programm für dieses System kann von GitHub geladen werden ($asset, etwa 3 MB)." "The ready program for this system can be downloaded from GitHub ($asset, about 3 MB).")" "$RST"
  ask "Jetzt herunterladen? [J/n]" "Download it now? [Y/n]"
  local yn; IFS= read -r yn || return 1
  case "$yn" in [nN]*) return 1 ;; esac
  tmp="$(mktemp -d -t qc-wgs-fetch.XXXXXX)"
  printf '\n'
  download "https://github.com/$REPO/releases/latest/download/$asset" "$tmp/$asset" || { result fail "Download" "$asset" "$(secs "$T0")"; rm -rf "$tmp"; return 1; }
  result ok "Download" "$asset" "$(secs "$T0")"
  mkdir -p "$tmp/x"
  case "$asset" in *.tar.gz) tar xzf "$tmp/$asset" -C "$tmp/x" 2>/dev/null ;; *) unzip -o -q "$tmp/$asset" -d "$tmp/x" 2>/dev/null ;; esac
  f="$(find "$tmp/x" -maxdepth 2 -type f -name qc-wgs | head -1)"
  if [ -z "$f" ] || ! cp "$f" "$HERE/qc-wgs"; then result fail "$(tr_ "Entpacken" "Unpacking")" "" ""; rm -rf "$tmp"; return 1; fi
  rm -rf "$tmp"
  chmod +x "$HERE/qc-wgs"
  command -v xattr >/dev/null 2>&1 && xattr -d com.apple.quarantine "$HERE/qc-wgs" 2>/dev/null
  BIN="$HERE/qc-wgs"
  result ok "$(tr_ "Programm" "Program")" "$("$BIN" --version 2>/dev/null)" ""
}
if [ -z "$BIN" ]; then
  printf '\n  %s%s%s\n' "$ERR" "$(tr_ "Das Programm qc-wgs wurde nicht gefunden (neben dieser Datei, in ../target/release oder im PATH)." "The qc-wgs program was not found (next to this file, in ../target/release or in PATH).")" "$RST"
  if ! fetch_program; then
    printf '  %s%s%s\n' "$MUT" "$(tr_ "Das fertige Paket für macOS, Windows und Linux: https://github.com/$REPO/releases/latest (nicht das Quelltext-ZIP). Aus dem Quelltext: cargo build --release" "Ready packages for macOS, Windows and Linux: https://github.com/$REPO/releases/latest (not the source code ZIP). From source: cargo build --release")" "$RST"
    finish 1
  fi
fi

# ── update: on every start ask GitHub for the latest release (5 s at most) and offer it ──
# QC_WGS_NO_UPDATE=1 skips the check. The results stay untouched.
vernum() { printf '%s' "$1" | sed -E 's/^v//; s/[-+].*//' | awk -F. '{ printf "%d%04d%04d", $1, $2, $3 }'; }
# newer LATEST CURRENT: a release is newer than a development build of the same number (1.1.0-dev)
newer() {
  local a b; a="$(vernum "$1")"; b="$(vernum "$2")"
  [ "$a" -gt "$b" ] && return 0
  [ "$a" = "$b" ] && [ "$2" != "${2%%-*}" ] && [ "$1" = "${1%%-*}" ] && return 0
  return 1
}
check_update() {
  [ "${QC_WGS_NO_UPDATE:-0}" = 1 ] && return 0
  have_http || return 0
  local cur latest asset tmp dir
  cur="$("$BIN" --version 2>/dev/null | awk '{ print $2 }')"
  latest="$(http "https://api.github.com/repos/$REPO/releases/latest" - 5 'Accept: application/vnd.github+json' 2>/dev/null | sed -n 's/.*"tag_name": *"\([^"]*\)".*/\1/p' | head -1)"
  latest="${latest#v}"
  if [ -z "$latest" ] || [ -z "$cur" ] || ! newer "$latest" "$cur"; then return 0; fi
  asset="$(asset_name)"
  printf '\n'
  row 2 "$(tr_ "Neue Version verfügbar" "New version available")" "$cur → $latest" "$ACC"
  if [ -z "$asset" ]; then
    printf '  %s%s%s\n' "$MUT" "https://github.com/$REPO/releases/latest" "$RST"
    return 0
  fi
  ask "Jetzt aktualisieren? [j/N]" "Update now? [y/N]"
  local yn; IFS= read -r yn || return 0
  case "$yn" in [jJyY]*) ;; *) return 0 ;; esac
  tmp="$(mktemp -d -t qc-wgs-update.XXXXXX)"
  printf '\n'
  download "https://github.com/$REPO/releases/download/v$latest/$asset" "$tmp/$asset" || { result fail "Download" "$asset" "$(secs "$T0")"; rm -rf "$tmp"; return 0; }
  result ok "Download" "$asset" "$(secs "$T0")"
  T0=$(now)
  if ! unzip_to "$tmp/$asset" "$tmp/x"; then result fail "$(tr_ "Entpacken" "Unpacking")" "" "$(secs "$T0")"; rm -rf "$tmp"; return 0; fi
  dir="$(find "$tmp/x" -maxdepth 2 -type f \( -name qc-wgs -o -name qc-wgs.exe \) | head -1)"
  [ -n "$dir" ] || { result fail "$(tr_ "Entpacken" "Unpacking")" "$(tr_ "Programm fehlt im Paket" "program missing in the package")" ""; rm -rf "$tmp"; return 0; }
  dir="$(dirname "$dir")"
  # everything of the package replaces its copy here; other files stay. bash reads this
  # running file piece by piece, so it is moved aside first and the new copy gets a fresh file
  mv -f "$HERE/$(basename "$0")" "$tmp/running.command" 2>/dev/null
  (cd "$dir" && tar cf - .) | (cd "$HERE" && tar xf -) || { result fail "Update" "$(tr_ "Dateien nicht ersetzbar" "files could not be replaced")" ""; rm -rf "$tmp"; return 0; }
  chmod +x "$HERE/qc-wgs" "$HERE"/*.command "$HERE"/*.sh 2>/dev/null
  command -v xattr >/dev/null 2>&1 && xattr -dr com.apple.quarantine "$HERE" 2>/dev/null
  rm -rf "$tmp"
  result ok "Update" "$latest" "$(secs "$T0")"
  printf '  %s%s%s\n' "$MUT" "$(tr_ "Startet neu …" "Restarting …")" "$RST"
  sleep 1
  QC_WGS_NO_UPDATE=1 exec bash "$0" "$@"
}
check_update "$@"

# ── input ────────────────────────────────────────────────────────────────────
askpath "BAM, CRAM oder FASTQ (R1) hier hineinziehen oder Pfad eingeben, dann Enter:" "Drop a BAM, CRAM or FASTQ (R1) here or enter its path, then press Enter:"
IN="$REPLY_PATH"
lower="$(printf '%s' "$IN" | tr '[:upper:]' '[:lower:]')"
EXTRA=(); IN2=""
stop() { printf '  %s%s%s\n' "$ERR" "$1" "$RST"; finish 1; }
case "$lower" in
  *.bam)
    if [ ! -f "$IN.bai" ] && [ ! -f "${IN%.*}.bai" ] && [ ! -f "$IN.csi" ]; then
      printf '  %s%s%s\n' "$MUT" "$(tr_ "Ohne Index (.bai) neben der BAM dauert es länger." "Without an index (.bai) next to the BAM it takes longer.")" "$RST"
    fi ;;
  *.cram)
    askpath "Referenzgenom (FASTA) der CRAM hineinziehen; nur Enter, wenn die CRAM keine braucht:" "Drop the reference genome (FASTA) of the CRAM; just press Enter if the CRAM needs none:" empty
    [ -n "$REPLY_PATH" ] && EXTRA=(--ref "$REPLY_PATH") ;;
  *.fq|*.fastq|*.fq.gz|*.fastq.gz)
    # R2 by its name (R1 -> R2, _1 -> _2), else asked
    for c in "$(printf '%s' "$IN" | sed -E 's/_R1([_.])/_R2\1/')" "$(printf '%s' "$IN" | sed -E 's/_1(\.f(ast)?q)/_2\1/')" "$(printf '%s' "$IN" | sed -E 's/\.R1\./.R2./')"; do
      if [ "$c" != "$IN" ] && [ -f "$c" ]; then IN2="$c"; break; fi
    done
    if [ -z "$IN2" ]; then askpath "Zweite FASTQ-Datei (R2) hineinziehen; nur Enter, wenn es keine gibt:" "Drop the second FASTQ file (R2); just press Enter if there is none:" empty; IN2="$REPLY_PATH"; fi
    if [ -n "$IN2" ]; then EXTRA=(--fastq2 "$IN2"); printf '  %s%s %s%s\n' "$MUT" "R2:" "$(basename "$IN2")" "$RST"; fi ;;
  *) stop "$(tr_ "Unbekanntes Format. Erlaubt sind BAM, CRAM oder FASTQ." "Unknown format. Allowed are BAM, CRAM or FASTQ.")" ;;
esac
case "$lower" in *.bam) KIND=--bam ;; *.cram) KIND=--cram ;; *) KIND=--fastq ;; esac

# sample name and an output folder that holds no earlier result
S="$(basename "$IN")"
for x in .fastq.gz .fq.gz .fastq .fq .bam .cram .BAM .CRAM; do S="${S%"$x"}"; done
# FASTQ: drop the read-1 part of the name (PJ_R1, PJ_1, Illumina S1_L001_R1_001)
case "$lower" in *.fq|*.fastq|*.fq.gz|*.fastq.gz) S="$(printf '%s' "$S" | sed -E 's/_S[0-9]+_L[0-9]{3}_R1_001$//; s/_L[0-9]{3}_R1_001$//; s/_R1_001$//; s/([._])[Rr]?1$//')" ;; esac
# only letters, digits, dot, underscore and hyphen, so spaces or quotes in a file name break nothing
S="$(printf '%s' "$S" | tr -c 'A-Za-z0-9._-' '_')"
[ -z "$S" ] && S=sample
OUT="$HOME/Downloads/qc-wgs-$S"; n=2
while [ -e "$OUT/$S.json" ]; do OUT="$HOME/Downloads/qc-wgs-$S-$n"; n=$((n + 1)); done
T="$( (sysctl -n hw.ncpu 2>/dev/null || nproc 2>/dev/null || echo 4) | head -1)"
SHOWOUT="$OUT"; case "$OUT" in "$HOME"/*) SHOWOUT="~/${OUT#"$HOME"/}" ;; esac

printf '\n'
divider
row 2 "$(tr_ "Probe" "Sample")" "$S" "$MUT" ""
row 2 "$(tr_ "Eingabe" "Input")" "$(basename "$IN")" "$MUT" ""
row 2 "$(tr_ "Ausgabe" "Output")" "$SHOWOUT" "$MUT" ""
row 2 "Threads" "$T" "$MUT" ""
divider
ask "Start mit Enter (oder Strg-C zum Abbrechen)" "Press Enter to start (or Ctrl-C to cancel)"; read -r _ || exit 1
mkdir -p "$OUT" || finish 1
LOG="$OUT/$S.out.txt"; RUNLOG="$OUT/$S.log.jsonl"

# ── run with progress ────────────────────────────────────────────────────────
printf '\n'
title "qc-wgs · $S"
if [ "$DE" = 1 ]; then export QC_WGS_LANG=de; else export QC_WGS_LANG=en; fi   # language of the result page PREFIX.html
START=$(now)
"$BIN" qc "$KIND" "$IN" ${EXTRA[@]+"${EXTRA[@]}"} --out "$OUT/$S" --threads "$T" >"$LOG" 2>"$OUT/$S.err.txt" & PID=$!

# phases from the run log PREFIX.log.jsonl: counting (with progress), evaluation, writing
L_COUNT="$(tr_ "Reads zählen" "Counting reads")"; L_EVAL="$(tr_ "Auswerten" "Evaluating")"; L_WRITE="$(tr_ "Ergebnis schreiben" "Writing results")"
phase=1; i=0; T0=$START; cursor l
ended() { grep '"kind":"end"' "$RUNLOG" 2>/dev/null | grep -q "\"step\":\"$1\""; }
# moves on through the phases the run log has reached; also called once after the end, so that a
# short run shows every phase
advance() {
  if [ "$phase" = 1 ] && ended count; then clearline; result ok "$L_COUNT" "" "$(secs "$T0")"; phase=2; T0=$(now); fi
  if [ "$phase" = 2 ] && ended evaluate; then clearline; result ok "$L_EVAL" "" "$(secs "$T0")"; phase=3; T0=$(now); fi
}
while kill -0 "$PID" 2>/dev/null; do
  advance
  case "$phase" in
    1) pr="$(grep '"kind":"progress"' "$RUNLOG" 2>/dev/null | tail -1 | sed -n 's/.*"done":\([0-9]*\).*"total":\([0-9]*\).*/\1 \2/p')"
       if [ -n "$pr" ] && [ "${pr#* }" -gt 0 ]; then set -- $pr; spin "$i" "$L_COUNT  $(bar "$1" "$2" 24)  $MUT$(secs "$T0")$RST"; else spin "$i" "$L_COUNT  $MUT$(secs "$T0")$RST"; fi ;;
    2) spin "$i" "$L_EVAL" ;;
    *) spin "$i" "$L_WRITE" ;;
  esac
  i=$((i + 1)); sleep 0.1
done
wait "$PID"; rc=$?; PID=""; clearline; cursor h
if [ "$rc" = 0 ]; then
  advance
  result ok "$(tr_ "Ergebnis geschrieben" "Results written")" "$S.json" "$(secs "$T0")"
  [ -f "$OUT/$S.html" ] && result ok "$(tr_ "Ergebnisseite" "Result page")" "$S.html" ""
fi

printf '\n'
divider
if [ "$rc" != 0 ]; then
  row 2 "$(tr_ "Fehler $rc" "Error $rc")" "$(secs "$START")" "$ERR"
  tail -3 "$OUT/$S.err.txt" | sed "s/^/    $MUT/; s/\$/$RST/"
  printf '    %s%s %s%s\n' "$MUT" "$(tr_ "Protokoll:" "Log:")" "$RUNLOG" "$RST"
  finish "$rc"
fi
row 2 "$(tr_ "Fertig" "Done")" "$(secs "$START")" "$OK"
printf '\n'
# the key findings, as the program prints them
sed 's/^/  /' "$LOG"
[ -s "$OUT/$S.err.txt" ] || rm -f "$OUT/$S.err.txt"
printf '\n'
printf '  %s%s%s\n' "$MUT" "$SHOWOUT" "$RST"
title "qc-wgs · $S · $(tr_ "fertig" "done")"
if [ "$(uname -s)" = Darwin ] && command -v open >/dev/null 2>&1; then open "$OUT"; [ -f "$OUT/$S.html" ] && open "$OUT/$S.html"
elif command -v xdg-open >/dev/null 2>&1; then [ -f "$OUT/$S.html" ] && xdg-open "$OUT/$S.html" >/dev/null 2>&1 &
fi
finish 0
