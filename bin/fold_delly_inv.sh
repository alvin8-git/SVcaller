#!/usr/bin/env bash
# Fold the calls of a COMPLETED `delly call -t INV` re-run into an existing published <sample>.sv_merged.vcf.gz,
# without re-running Manta or the other Delly types (their original work folders are normally gone).
# Steps, in the images the pipeline uses (tags read from conf/docker.config): DELLY_MERGE for the single INV file
# (gatk image: bcftools concat | sort), then bin/fold_delly_inv_core.sh (jasmine image). Output goes to a new or EMPTY
# OUTDIR: <S>.sv_merged.vcf.gz(+.tbi) and <S>.delly.sv.vcf.gz. Never touches results/: the caller backs up, installs, and
# runs bin/reannotate_sv.sh on the new merged VCF so filtered.tsv sees the inversions. Containers run as the invoking user.
# usage: fold_delly_inv.sh SAMPLE MERGED_VCF DELLY_INV_VCF REF_FASTA OUTDIR     (or --print-images)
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
USR=${OG_DOCKER_USER:---user $(id -u):$(id -g)}; read -ra USRA <<< "$USR"
MOUNTS=(); SEEN=" "
ro() { local d; for p in "$@"; do for q in "$p" "$(readlink -f "$p")"; do d=$(dirname "$q"); case "$SEEN" in *" $d "*) ;; *) SEEN="$SEEN$d "; MOUNTS+=(-v "$d:$d:ro");; esac; done; done; }
ro "$MERGED" "$DINV" "$FA" "$HERE/x"
D() { local im=$1; shift; docker run --rm "${USRA[@]}" "${MOUNTS[@]}" -v "$OUT:$OUT" -w "$OUT" "$im" "$@"; }
cp "$DINV" "$OUT/$S.delly.INV.vcf"      # delly writes BCF under a .vcf name; bcftools reads it by magic
# DELLY_MERGE (modules/delly/merge.nf) restricted to the one INV file
D "$GATK" bash -c 'id=$1; bcftools index "$id.delly.INV.vcf"
  bcftools concat -a --allow-overlaps "$id.delly.INV.vcf" | bcftools sort -O z -o "$id.delly.sv.vcf.gz"
  tabix -p vcf "$id.delly.sv.vcf.gz"' _ "$S"
D "$JAS" sh "$HERE/fold_delly_inv_core.sh" "$S" "$MERGED" "$OUT/$S.delly.sv.vcf.gz" "$OUT/$S.sv_merged.vcf.gz" "$FA"
