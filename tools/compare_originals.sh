#!/bin/bash
# Runs qc-wgs and the tools it replaces on one BAM, one after the other, and measures time and
# memory. Nothing else may run on the computer. A step whose result is there is skipped.
#   compare_originals.sh SAMPLE.bam GRCh38.fa OUT_FOLDER
# Programs come from PATH, or from QC, VALIDATE, MOSDEPTH, VERIFYBAMID, SOMALIER, TELSEQ, FASTQC,
# SAMTOOLS; one set to "-" is left out. VB_PANEL is the prefix of the VerifyBamID2 panel
# (…/1000g.phase3.100k.b38.vcf.gz.dat), REGION a contig for the FastQC part (chr20).
set -u
BAM=$1 REF=$2 OUT=$3
HERE=$(cd "$(dirname "$0")/.." && pwd)
QC=${QC:-qc-wgs} VALIDATE=${VALIDATE:-qc-wgs-validate} MOSDEPTH=${MOSDEPTH:-mosdepth}
VERIFYBAMID=${VERIFYBAMID:-verifybamid2} SOMALIER=${SOMALIER:-somalier} TELSEQ=${TELSEQ:-telseq}
FASTQC=${FASTQC:-fastqc} SAMTOOLS=${SAMTOOLS:-samtools} THREADS=${THREADS:-4} REGION=${REGION:-chr20}
mkdir -p "$OUT/part" "$OUT/log"
TIMES=$OUT/times.tsv
[ -f "$TIMES" ] || printf 'part\ttool\tthreads\twall_s\tcpu_s\tmemory_mb\n' > "$TIMES"

# measure PART NAME THREADS RESULT_FILE COMMAND...
measure() {
  local part=$1 name=$2 threads=$3 result=$4 log rc
  shift 4
  [ "$1" = - ] && return
  log=$OUT/log/$part-$name.txt
  { [ -s "$result" ] || [ "$result" = "$log.out" ]; } && grep -q "^$part	$name	" "$TIMES" && return
  echo "$(date +%H:%M:%S) $part $name"
  if [ "$(uname)" = Darwin ]; then /usr/bin/time -l "$@" > "$log.out" 2> "$log"; else /usr/bin/time -v "$@" > "$log.out" 2> "$log"; fi
  rc=$?
  if [ $rc != 0 ] || ! { [ -s "$result" ] || [ "$result" = "$log.out" ]; }; then
    echo "$name failed (exit $rc), see $log"
    return
  fi
  if [ "$(uname)" = Darwin ]; then
    awk -v p="$part" -v n="$name" -v t="$threads" '$2=="real"&&$4=="user"{w=$1;c=$3+$5} /maximum resident/{m=$1/1048576} END{printf "%s\t%s\t%s\t%.1f\t%.1f\t%.0f\n",p,n,t,w,c,m}' "$log" >> "$TIMES"
  else
    awk -v p="$part" -v n="$name" -v t="$threads" '/User time|System time/{c+=$NF} /Elapsed/{k=split($NF,a,":");for(i=1;i<=k;i++)w=w*60+a[i]} /Maximum resident/{m=$NF/1024} END{printf "%s\t%s\t%s\t%.1f\t%.1f\t%.0f\n",p,n,t,w,c,m}' "$log" >> "$TIMES"
  fi
}

# the same sites for Somalier as for qc-wgs
SITES=$OUT/sites.vcf
{
  echo '##fileformat=VCFv4.2'
  echo '##INFO=<ID=AF,Number=A,Type=Float,Description="gnomAD v4.1">'
  awk -F'\t' '!/^#/&&!s[$1]++{print "##contig=<ID="$1">"}' "$HERE/data/sites_gnomad41.tsv"
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
  awk -F'\t' '!/^#/{print $1"\t"$2"\t.\t"$3"\t"$4"\t.\tPASS\tAF="$5}' "$HERE/data/sites_gnomad41.tsv"
} > "$SITES"

measure genome qc-wgs "$THREADS" "$OUT/qc.json" "$QC" qc --bam "$BAM" --out "$OUT/qc" --threads "$THREADS" --mosdepth --per-base
QC_WGS_OVERLAP=proper QC_WGS_READ_QUALITY=0 QC_WGS_FINGERPRINT=0 measure genome qc-wgs-coverage "$THREADS" "$OUT/proper.json" "$QC" qc --bam "$BAM" --out "$OUT/proper" --threads "$THREADS" --mosdepth --per-base
measure genome mosdepth "$THREADS" "$OUT/mosdepth.per-base.bed.gz" "$MOSDEPTH" -t "$THREADS" "$OUT/mosdepth" "$BAM"
measure genome verifybamid2 "$THREADS" "$OUT/vb2.selfSM" "$VERIFYBAMID" --SVDPrefix "${VB_PANEL:-}" --Reference "$REF" --BamFile "$BAM" --Output "$OUT/vb2" --NumThread "$THREADS"
measure genome somalier 1 "$OUT/log/genome-somalier.txt.out" "$SOMALIER" extract -d "$OUT/somalier" --sites "$SITES" -f "$REF" "$BAM"
[ "$SOMALIER" = - ] || "$SOMALIER" relate -o "$OUT/somalier" "$OUT"/somalier/*.somalier > "$OUT/log/relate.txt" 2>&1
measure genome flagstat "$THREADS" "$OUT/log/genome-flagstat.txt.out" "$SAMTOOLS" flagstat -@ $((THREADS - 1)) "$BAM"
[ -s "$OUT/log/genome-flagstat.txt.out" ] && cp "$OUT/log/genome-flagstat.txt.out" "$OUT/flagstat.txt"

# FastQC uses one thread for each file, so it gets one contig; it would also count supplementary
# alignments as reads, so these are left out
P=$OUT/part
[ -s "$P/part.bam" ] || "$SAMTOOLS" view -@ "$THREADS" -F 0x900 -b -o "$P/part.bam" "$BAM" "$REGION"
measure "$REGION" qc-wgs 1 "$P/qc.json" "$QC" qc --bam "$P/part.bam" --out "$P/qc" --threads 1
measure "$REGION" fastqc 1 "$P/part_fastqc.zip" "$FASTQC" --nogroup --extract -t 1 --outdir "$P" "$P/part.bam"
[ -d "$P/part_fastqc" ] && cp "$P/part_fastqc/fastqc_data.txt" "$P/fastqc_data.txt"

# TelSeq needs hours for a genome, so it gets one pair of twenty
S=$OUT/sample
mkdir -p "$S"
[ "$TELSEQ" = - ] || [ -s "$S/sample.bam" ] || "$SAMTOOLS" view -@ "$THREADS" -F 0x900 -s 7.05 -b -o "$S/sample.bam" "$BAM"
if [ "$TELSEQ" != - ]; then
  # without -r TelSeq expects 100 bases and drops reads with more than 16 repeats, which are the ones
  # that lie wholly in a telomere; -u: all read groups together
  READ=$("$SAMTOOLS" view "$S/sample.bam" 2> /dev/null | awk 'NR<=1000&&length($10)>n{n=length($10)} NR==1000{exit} END{print n}')
  measure sample qc-wgs 1 "$S/qc.json" "$QC" qc --bam "$S/sample.bam" --out "$S/qc" --threads 1
  measure sample telseq 1 "$S/telseq.tsv" "$TELSEQ" -u -r "$READ" -o "$S/telseq.tsv" "$S/sample.bam"
fi

echo "== genome"
"$VALIDATE" originals "$OUT" "$OUT"
echo "== $REGION"
"$VALIDATE" originals "$P" "$P"
[ -s "$S/telseq.tsv" ] && echo "== one pair of twenty" && "$VALIDATE" originals "$S" "$S"
echo "== times"
cat "$TIMES"
