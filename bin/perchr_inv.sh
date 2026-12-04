#!/usr/bin/env bash
# Delly INV one chromosome at a time, all chromosomes in parallel: an operations tool for deep or artefact samples whose whole-genome
# `delly call -t INV` does not finish in a day (docs/CHANGES.md 2026-12-01 and 2026-12-04). Not a pipeline step: the result goes to
# bin/fold_delly_inv.sh, which folds it into a finished sample's merged VCF.
#
# usage: perchr_inv.sh SAMPLE BAM OUTDIR CAP_SECONDS REF_FASTA        (REF_FASTA needs its .fai beside it)
#   One delly task per chr1-22, chrX, chrY, chrM of the reference, each `delly call -t INV -x <every other contig>` under its own
#   wall-clock cap (CAP_SECONDS; the delly image has BusyBox timeout, so the cap is `timeout -s KILL`). Intra-chromosomal inversions
#   only need their own chromosome. Images come from conf/docker.config (delly: DELLY_CALL_SVTYPE, bcftools: DELLY_MERGE).
#   Containers run as the invoking user (env OG_DOCKER_USER, e.g. "--user 1000:1000"). OUTDIR must be new or empty.
#   env PERCHR_MEM_LOG=FILE   append `docker stats` of the tasks (containers are named perchr_<S>_<chr>) every PERCHR_MEM_LOG_EVERY seconds
#                             (default 30); a background logger, always stopped before return
# writes in OUTDIR: <chr>.bcf, <chr>.log (delly output with timestamps), <chr>.done (rc and wall seconds), and
#   every task finished rc=0 -> <S>.delly.INV.vcf (BCF under delly's own name), made by concatenating the per-chromosome files, and
#                               <S>.sv_not_assessed.tsv with the header only; exit 0
#   otherwise                 -> NO INV file; <S>.sv_not_assessed.tsv has one row naming the chromosomes that hit the cap
#                               (time_limit_exceeded: only when the watchdog fired) or failed (task_failed: every other non-zero exit, a SIGKILL from an out-of-memory kill included); exit 1. A partial set is never merged.
# The concatenation is checked: its record count must equal the sum of the parts, or the run fails (exit 5).
# Results against whole-genome INV on a 27x normal sample: 744 of 746 PASS calls identical; the two others are chrY calls at the same
# position with a different QUAL, and one chrM PASS call is added; the LowQual differences sit at known mismapping hotspots.
# Delly gives identical output on a repeated whole-genome run, so these differences are real (likely: per-chromosome library statistics).
set -euo pipefail
[ $# -eq 5 ] || { echo "usage: perchr_inv.sh SAMPLE BAM OUTDIR CAP_SECONDS REF_FASTA" >&2; exit 2; }
S=$1; BAM=$2; OUT=$3; CAP=$4; FA=$5
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); REPO=$(dirname "$HERE")
img() { grep -E "withName:.*[|']$1[|']" "$REPO/conf/docker.config" | sed -n "s/.*container *= *'\([^']*\)'.*/\1/p" | head -1 || true; }
DEL=$(img DELLY_CALL_SVTYPE); BCF=$(img DELLY_MERGE)
[ -n "$DEL" ] && [ -n "$BCF" ] || { echo "ERROR: could not read image tags from conf/docker.config" >&2; exit 3; }
[[ "$S" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "ERROR: bad sample id" >&2; exit 2; }
[[ "$CAP" =~ ^[1-9][0-9]*$ ]] || { echo "ERROR: CAP_SECONDS must be a positive integer" >&2; exit 2; }
for f in "$BAM" "$FA" "$FA.fai"; do [ -s "$f" ] || { echo "ERROR: missing or empty input: $f" >&2; exit 2; }; done
mkdir -p "$OUT"; OUT=$(readlink -f "$OUT")
[ -z "$(ls -A "$OUT")" ] || { echo "ERROR: OUTDIR $OUT is not empty" >&2; exit 2; }
USR=${OG_DOCKER_USER:---user $(id -u):$(id -g)}; read -ra USRA <<< "$USR"
BAM=$(readlink -f "$BAM"); FA=$(readlink -f "$FA")
D() { local im=$1; shift; docker run --rm ${DNAME:+--name "$DNAME"} "${USRA[@]}" -v "$(dirname "$FA"):$(dirname "$FA"):ro" -v "$(dirname "$BAM"):$(dirname "$BAM"):ro" -v "$OUT:$OUT" -w "$OUT" "$im" "$@"; }
chrs=$(awk '$1 ~ /^chr([0-9]+|X|Y|M)$/{print $1}' "$FA.fai")
[ -n "$chrs" ] || { echo "ERROR: $FA.fai has no chr1-22/X/Y/M contigs" >&2; exit 2; }
cd "$OUT"

mp=
if [ -n "${PERCHR_MEM_LOG:-}" ]; then
    ( while :; do sleep "${PERCHR_MEM_LOG_EVERY:-30}"; docker stats --no-stream --format "$(date +%s) {{.Name}} {{.MemUsage}}" 2>/dev/null | grep " perchr_${S}_" >> "$PERCHR_MEM_LOG" || true; done ) &
    mp=$!
fi
stop_logger() { [ -z "$mp" ] || { kill "$mp" 2>/dev/null || true; wait "$mp" 2>/dev/null || true; }; }
trap stop_logger EXIT

pids=()
for c in $chrs; do
    awk -v c="$c" 'BEGIN{OFS="\t"} $1!=c{print $1,0,$2}' "$FA.fai" > "excl_$c.tsv"
    ( set +e; t0=$(date +%s)
      # own watchdog (BusyBox timeout cannot tell its own kill from any other SIGKILL): the marker file exists only when the cap fired
      DNAME="perchr_${S}_${c}" D "$DEL" sh -c "delly call -t INV -x $OUT/excl_$c.tsv -g $FA -o $OUT/$c.bcf $BAM & dp=\$!
        ( sleep $CAP; if kill -0 \$dp 2>/dev/null; then : > $OUT/$c.capped; kill -KILL \$dp; fi ) >/dev/null 2>&1 & wd=\$!
        wait \$dp; rc=\$?; kill \$wd 2>/dev/null; exit \$rc" 2>&1 \
          | while IFS= read -r l; do echo "$(date +%T) $l"; done > "$c.log"
      rc=${PIPESTATUS[0]}
      echo "$c rc=$rc wall=$(( $(date +%s) - t0 ))" > "$c.done" ) &
    pids+=($!)
done
# Wait for the chromosome tasks ONLY. A bare `wait` also waits for the memory logger, which only ends when this script does: the
# first version of this tool hung for 21 h on exactly that.
wait "${pids[@]}" || true
stop_logger; mp=

capped=; failed=
for c in $chrs; do
    line=$(cat "$c.done" 2>/dev/null || echo "$c rc=missing")
    rc=${line#*rc=}; rc=${rc%% *}
    if [ "$rc" = 0 ]; then :; elif [ -e "$c.capped" ]; then capped="$capped $c"; else failed="$failed $c"; fi    # 137 alone is any SIGKILL (out of memory, an outside kill)
done
if [ -n "$capped$failed" ]; then
    { printf 'sample\tcaller\tsvtype\treason\tlimit\n'
      [ -n "$capped" ] && printf '%s\tdelly\tINV\ttime_limit_exceeded\t%ss per chromosome; not completed:%s\n' "$S" "$CAP" "$(echo $capped | sed 's/ /, /g; s/^/ /')"
      [ -n "$failed" ] && printf '%s\tdelly\tINV\ttask_failed\tnot completed:%s\n' "$S" "$(echo $failed | sed 's/ /, /g; s/^/ /')"
      true; } > "$S.sv_not_assessed.tsv"
    echo "perchr_inv: NOT COMPLETE for $S; capped:${capped:- none}; failed:${failed:- none}; no INV file written" >&2
    exit 1
fi

# every chromosome finished: concatenate and check the record count
cat > concat.sh <<EOS
set -euo pipefail
n_in=0
for c in $(echo $chrs); do bcftools index -f \$c.bcf; n_in=\$((n_in + \$(bcftools view -H \$c.bcf | wc -l))); done
bcftools concat -a --allow-overlaps $(for c in $chrs; do printf '%s.bcf ' "$c"; done) | bcftools sort -O b -o $S.delly.INV.tmp.bcf
n_out=\$(bcftools view -H $S.delly.INV.tmp.bcf | wc -l)
[ "\$n_in" -eq "\$n_out" ] || { echo "ERROR: per-chromosome records \$n_in, concatenated \$n_out" >&2; exit 1; }
echo "perchr_inv: \$n_in INV records from $(echo $chrs | wc -w) chromosomes"
EOS
if ! D "$BCF" bash concat.sh > concat.log 2>&1; then
    cat concat.log >&2; rm -f "$S.delly.INV.tmp.bcf"; echo "perchr_inv: concatenation failed" >&2; exit 5
fi
cat concat.log
mv "$S.delly.INV.tmp.bcf" "$S.delly.INV.vcf"      # a .vcf OUTPUT name would make bcftools write text, so the BCF is written as .bcf first
printf 'sample\tcaller\tsvtype\treason\tlimit\n' > "$S.sv_not_assessed.tsv"
