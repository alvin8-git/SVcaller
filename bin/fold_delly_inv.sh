#!/usr/bin/env bash
# Fold the calls of a COMPLETED `delly call -t INV` re-run into an existing published <sample>.sv_merged.vcf.gz,
# without re-running Manta or the other Delly types (their original work folders are normally gone).
# Steps, in the images the pipeline uses (tags read from conf/docker.config): DELLY_MERGE for the single INV file
# (gatk image: bcftools concat | sort), then bin/fold_delly_inv_core.sh (jasmine image). Output goes to a new or EMPTY
# OUTDIR: <S>.sv_merged.vcf.gz(+.tbi) and <S>.delly.sv.vcf.gz. Never touches results/: the caller backs up, installs, and
# runs bin/reannotate_sv.sh on the new merged VCF so filtered.tsv sees the inversions. Containers run as the invoking user.
# usage: fold_delly_inv.sh SAMPLE MERGED_VCF DELLY_INV_VCF REF_FASTA OUTDIR     (or --print-images)
#   An INV input with NO records is refused (it would clear the not-assessed row over nothing); set FOLD_ALLOW_EMPTY=1 only when the
#   delly run is known to have called no inversions. Work happens in a hidden folder inside OUTDIR; only finished files are moved into
#   OUTDIR, and a failure removes the work folder, so a re-run is never blocked by partial output.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); REPO=$(dirname "$HERE")
img() { grep -E "withName:.*[|']$1[|']" "$REPO/conf/docker.config" | sed -n "s/.*container *= *'\([^']*\)'.*/\1/p" | head -1 || true; }
GATK=$(img DELLY_MERGE); JAS=$(img JASMINE_MERGE)
[ -n "$GATK" ] && [ -n "$JAS" ] || { echo "ERROR: could not read image tags from conf/docker.config" >&2; exit 3; }
if [ "${1:-}" = --print-images ]; then echo "delly_merge=$GATK"; echo "jasmine=$JAS"; exit 0; fi
[ $# -eq 5 ] || { echo "usage: fold_delly_inv.sh SAMPLE MERGED_VCF DELLY_INV_VCF REF_FASTA OUTDIR" >&2; exit 2; }
S=$1; MERGED=$2; DINV=$3; FA=$4; OUT=$5
for f in "$MERGED" "$DINV" "$FA"; do [ -s "$f" ] || { echo "ERROR: missing or empty input: $f" >&2; exit 2; }; done
mkdir -p "$OUT"; OUT=$(readlink -f "$OUT")
[ -z "$(ls -A "$OUT")" ] || { echo "ERROR: OUTDIR $OUT is not empty" >&2; exit 2; }
WORK=$(mktemp -d "$OUT/.work.XXXXXX"); trap 'rm -rf "$WORK"' EXIT
USR=${OG_DOCKER_USER:---user $(id -u):$(id -g)}; read -ra USRA <<< "$USR"
MOUNTS=(); SEEN=" "
ro() { local d; for p in "$@"; do for q in "$p" "$(readlink -f "$p")"; do d=$(dirname "$q"); case "$SEEN" in *" $d "*) ;; *) SEEN="$SEEN$d "; MOUNTS+=(-v "$d:$d:ro");; esac; done; done; }
ro "$MERGED" "$DINV" "$FA" "$HERE/x"
D() { local im=$1; shift; docker run --rm "${USRA[@]}" "${MOUNTS[@]}" -v "$OUT:$OUT" -w "$WORK" "$im" "$@"; }
cp "$DINV" "$WORK/$S.delly.INV.vcf"      # delly writes BCF under a .vcf name; bcftools reads it by magic
# DELLY_MERGE (modules/delly/merge.nf) restricted to the one INV file. Fails loud: a failed bcftools step once folded 0 records and
# left the not-assessed row cleared (the input was text, not BCF). The record counts in and out must match, and must not be 0.
D "$GATK" bash -c 'set -euo pipefail; id=$1; allow_empty=$2; bcftools index "$id.delly.INV.vcf"
  n_in=$(bcftools view -H "$id.delly.INV.vcf" | wc -l)
  [ "$n_in" -gt 0 ] || [ "$allow_empty" = 1 ] || { echo "ERROR: the delly INV input has no records; refusing to fold nothing (FOLD_ALLOW_EMPTY=1 if delly called no inversions)" >&2; exit 1; }
  bcftools concat -a --allow-overlaps "$id.delly.INV.vcf" | bcftools sort -O z -o "$id.delly.sv.vcf.gz"
  tabix -p vcf "$id.delly.sv.vcf.gz"
  n_out=$(bcftools view -H "$id.delly.sv.vcf.gz" | wc -l)
  [ "$n_in" = "$n_out" ] || { echo "ERROR: delly INV records in $n_in, after the merge step $n_out" >&2; exit 1; }
  echo "delly_merge: $n_in INV records"' _ "$S" "${FOLD_ALLOW_EMPTY:-0}"
D "$JAS" bash "$HERE/fold_delly_inv_core.sh" "$S" "$MERGED" "$WORK/$S.delly.sv.vcf.gz" "$WORK/$S.sv_merged.vcf.gz" "$FA"
# finished: move the outputs in (the merged VCF and its index last)
mv "$WORK/$S.delly.sv.vcf.gz" "$WORK/$S.delly.sv.vcf.gz.tbi" "$OUT/"
mv "$WORK/$S.sv_merged.vcf.gz.tbi" "$OUT/"; mv "$WORK/$S.sv_merged.vcf.gz" "$OUT/"
