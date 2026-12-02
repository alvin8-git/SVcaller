#!/usr/bin/env bash
# Re-run the annotation tail (SV_PON_ANNOTATE -> ANNOTSV -> sv_af_filter -> caller_consensus -> depth_check) from a
# published <sample>.sv_merged.vcf.gz, without re-calling. Use it for outputs made BEFORE commit 455eeb6 (per-type AF
# filter): callers and merging are unchanged, only <sample>.filtered.tsv changes.
# Same commands as modules/sv_pon/annotate.nf, modules/annotsv/annotate.nf, modules/samtools/filter_chroms.nf,
# modules/samtools/validate_ref_bam.nf and modules/depth/depth_check.nf. Image tags are read from conf/docker.config
# (SV_PON_ANNOTATE/ANNOTSV, SAMTOOLS_FILTER_CHROMS) and nextflow.config (utils_container); none is hard-coded here.
#
# The pipeline runs depth_check on the VALIDATED BAM (canonical chromosomes only), not the raw BAM. Give exactly one of
#   --validated-bam FILE   the filtered BAM the original run used (needs FILE.bai), or
#   --raw-bam FILE --ref-fai FAI   reproduce SAMTOOLS_FILTER_CHROMS + VALIDATE_REF_BAM first (deleted afterwards)
# and exactly one of --sv-pon BED | --no-sv-pon (state whether the original run used --sv_pon).
# Output goes to a new or EMPTY OUTDIR (refused otherwise): <S>.filtered.tsv, provenance.json and the intermediates.
# Never touches results/; the caller backs up and copies. Containers run as the invoking user (env OG_DOCKER_USER, e.g.
# "--user 1000:1000", else the current uid:gid), never root.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); REPO=$(dirname "$HERE")
usage() { echo "usage: reannotate_sv.sh --annotsv-db DIR (--validated-bam BAM | --raw-bam BAM --ref-fai FAI) (--sv-pon BED | --no-sv-pon) [--threads N] [--origin-provenance FILE] SAMPLE MERGED_VCF OUTDIR   (or --print-images)" >&2; exit 2; }
DB=${ANNOTSV_DB:-}; THREADS=4; PRINT=0; VBAM=; RBAM=; FAI=; PON=; NOPON=0; ORIGIN=; POS=()
while [ $# -gt 0 ]; do case $1 in
  --annotsv-db) DB=${2:?}; shift 2;; --threads) THREADS=${2:?}; shift 2;; --print-images) PRINT=1; shift;;
  --validated-bam) VBAM=${2:?}; shift 2;; --raw-bam) RBAM=${2:?}; shift 2;; --ref-fai) FAI=${2:?}; shift 2;;
  --sv-pon) PON=${2:?}; shift 2;; --no-sv-pon) NOPON=1; shift;; --origin-provenance) ORIGIN=${2:?}; shift 2;;
  -h|--help) usage;; --) shift; POS+=("$@"); break;; -*) echo "unknown option $1" >&2; usage;; *) POS+=("$1"); shift;; esac; done
img() { grep -E "withName:.*[|']$1[|']" "$REPO/conf/docker.config" | sed -n "s/.*container *= *'\([^']*\)'.*/\1/p" | head -1 || true; }
ANN=$(img ANNOTSV); SAM=$(img SAMTOOLS_FILTER_CHROMS); POND=$(img SV_PON_ANNOTATE)
UT=$(sed -n "s/^ *utils_container *= *'\([^']*\)'.*/\1/p" "$REPO/nextflow.config" | head -1 || true)
if [ -z "$ANN" ] || [ -z "$SAM" ] || [ -z "$POND" ] || [ -z "$UT" ]; then echo "ERROR: could not read image tags from conf/docker.config / nextflow.config" >&2; exit 3; fi
if [ "$PRINT" = 1 ]; then echo "annotsv=$ANN"; echo "svpon=$POND"; echo "samtools=$SAM"; echo "utils=$UT"; exit 0; fi
[ ${#POS[@]} -eq 3 ] || usage
S=${POS[0]}; VCF=${POS[1]}; OUT=${POS[2]}
[ -n "$DB" ] || usage
if [ -n "$VBAM" ] && [ -z "$RBAM" ]; then :; elif [ -z "$VBAM" ] && [ -n "$RBAM" ] && [ -n "$FAI" ]; then :
else echo "ERROR: give --validated-bam, or --raw-bam with --ref-fai (the pipeline's depth check uses the validated BAM, never the raw one)" >&2; exit 2; fi
if [ -n "$PON" ] && [ "$NOPON" = 1 ] || { [ -z "$PON" ] && [ "$NOPON" = 0 ]; }; then echo "ERROR: give exactly one of --sv-pon BED | --no-sv-pon" >&2; exit 2; fi
[ "$(basename "$DB")" = Annotations_Human ] && [ -d "$DB" ] || { echo "ERROR: --annotsv-db must be an existing directory named Annotations_Human" >&2; exit 2; }
for f in "$VCF" ${VBAM:+"$VBAM" "$VBAM.bai"} ${RBAM:+"$RBAM"} ${FAI:+"$FAI"} ${PON:+"$PON"}; do [ -s "$f" ] || { echo "ERROR: missing or empty input: $f" >&2; exit 2; }; done
if [ -n "$RBAM" ]; then [ -s "$RBAM.bai" ] || [ -s "${RBAM%.bam}.bai" ] || { echo "ERROR: no index beside $RBAM" >&2; exit 2; }; fi
mkdir -p "$OUT"; OUT=$(readlink -f "$OUT")
if [ -n "$(ls -A "$OUT")" ]; then echo "ERROR: OUTDIR $OUT is not empty; use a new or empty directory so no stale table is picked up" >&2; exit 2; fi
USR=${OG_DOCKER_USER:---user $(id -u):$(id -g)}; read -ra USRA <<< "$USR"
mkdir -p "$OUT/tmp"; cd "$OUT"
# mounts: inputs read-only (given path and, for symlinks, the real location), OUTDIR read-write
MOUNTS=(); SEEN=" "
ro() { local d; for p in "$@"; do for q in "$p" "$(readlink -f "$p")"; do d=$(dirname "$q"); case "$SEEN" in *" $d "*) ;; *) SEEN="$SEEN$d "; MOUNTS+=(-v "$d:$d:ro");; esac; done; done; }
ro "$VCF" "$DB" "$REPO/bin/x" ${VBAM:+"$VBAM" "$VBAM.bai"} ${RBAM:+"$RBAM" "$RBAM.bai"} ${FAI:+"$FAI"} ${PON:+"$PON"}
D() { local img=$1; shift; docker run --rm "${USRA[@]}" "${MOUNTS[@]}" -v "$OUT:$OUT" -v "$OUT/tmp:/tmp" -w "$OUT" "$img" "$@"; }
STEPS=()
# --- validated BAM (SAMTOOLS_FILTER_CHROMS + VALIDATE_REF_BAM) ---
if [ -n "$RBAM" ]; then
  VB="$OUT/$S.filtered.bam"
  D "$SAM" bash "$REPO/bin/filter_chroms.sh" "$RBAM" "$FAI" "$THREADS" "$VB"
  D "$SAM" bash -c 'bam_chroms=$(samtools view -H "$1" | awk "/^@SQ/{gsub(\"SN:\",\"\",\$2); print \$2}" | sort); ref_chroms=$(cut -f1 "$2" | sort); missing=$(comm -23 <(echo "$ref_chroms") <(echo "$bam_chroms")); [ -z "$missing" ] || { echo "ERROR: reference chromosomes missing from BAM: $missing" >&2; exit 1; }; echo "VALIDATE_REF_BAM OK"' _ "$VB" "$FAI"
  STEPS+=(SAMTOOLS_FILTER_CHROMS VALIDATE_REF_BAM); VBAM=$VB
fi
# --- SV_PON_ANNOTATE (only when the original run used --sv_pon) ---
IN=$VCF
if [ -n "$PON" ]; then
  D "$POND" bash -c '
    pon_bed=$1; vcf=$2; id=$3
    awk '"'"'BEGIN{OFS="\t"} NF>=3 && $2+0>$3+0 {t=$2;$2=$3;$3=t} {print}'"'"' "$pon_bed" > pon_norm.bed
    bedtools intersect -a "$vcf" -b pon_norm.bed -u -f 0.5 -r -wa | grep -v "^#" | cut -f3 > pon_hit_ids.txt || true
    zcat "$vcf" | awk -v hitfile="pon_hit_ids.txt" '"'"'BEGIN {
            OFS = "\t"
            while ((getline line < hitfile) > 0) hits[line] = 1
            close(hitfile)
            q = sprintf("%c", 34)
            infohdr = "##INFO=<ID=SV_PON,Number=0,Type=Flag,Description=" q "SV overlaps recurrent site in GIAB multi-sample PON (>=2 of HG001/HG003-HG007)" q ">"
        }
        /^##/ { print; next }
        /^#CHROM/ { print infohdr; print; next }
        { if ($3 in hits) $8 = "SV_PON;" $8; print }
    '"'"' | bgzip > "$id.sv_pon.vcf.gz"
    tabix -p vcf "$id.sv_pon.vcf.gz"' _ "$PON" "$VCF" "$S"
  IN="$OUT/$S.sv_pon.vcf.gz"; STEPS+=(SV_PON_ANNOTATE)
fi
# --- ANNOTSV (annotationsDir = dirname of the Annotations_Human path, as the module passes it) ---
D "$ANN" AnnotSV -SVinputFile "$IN" -annotationsDir "$(dirname "$DB")" -genomeBuild GRCh38 \
   -outputFile "$OUT/$S.annotated" -SVminSize 50 -tx ENSEMBL -annotationMode both > annotsv.log 2>&1
if [ ! -s "$S.annotated.tsv" ]; then f=$(find . -mindepth 2 -maxdepth 3 -name "$S.annotated.tsv" | head -1); [ -n "$f" ] && mv "$f" .; fi
if [ ! -s "$S.annotated.tsv" ]; then
  n_in=$(zcat -f "$IN" | grep -vc '^#' || true)
  [ "${n_in:-0}" -eq 0 ] || { echo "ERROR: AnnotSV produced no output for $S ($n_in input records)" >&2; exit 1; }
  printf 'SV_chrom\tSV_start\tSV_end\tSV_type\tAnnotSV_ranking_score\tGene_name\tOMIM_morbid\tB_gain_AFmax\tB_loss_AFmax\n' > "$S.annotated.tsv"
fi
D "$ANN" python3 "$REPO/bin/sv_af_filter.py" "$S.annotated.tsv" "$S.af_filtered.tsv" 0.01
D "$ANN" python3 "$REPO/bin/caller_consensus.py" "$S.af_filtered.tsv" "$IN" "$S.gnomad_filtered.tsv"
D "$UT" python3 "$REPO/bin/depth_check.py" "$S.gnomad_filtered.tsv" "$VBAM" "$S.filtered.tsv" --threads "$THREADS"
STEPS+=(ANNOTSV sv_af_filter caller_consensus depth_check)
[ -s "$S.filtered.tsv" ] || { echo "ERROR: no $S.filtered.tsv written" >&2; exit 1; }
# --- provenance: names the version that produced filtered.tsv, keeps the original run's version as origin ---
# version stamp: the one implementation in write_provenance.repo_state() (-dirty / -unverified / "not reported")
python3 -I - "$S" "$OUT/provenance.json" "$REPO" "$ANN" "$UT" "$VCF" "$VBAM" "${PON:-none}" "${ORIGIN:-}" "${STEPS[*]}" <<'PY'
import datetime, json, os, sys
s, out, repo, ann, ut, vcf, bam, pon, origin, steps = sys.argv[1:11]
sys.path.insert(0, os.path.join(repo, "bin"))
import write_provenance
describe, commit = write_provenance.repo_state()
now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
o = None
if origin and os.path.exists(origin):
    o = json.load(open(origin))
doc = dict(o) if o else {"sample": s, "tools": {}, "images": {}}
orig = ({"pipeline": o.get("pipeline"), "svcaller_commit": o.get("svcaller_commit"), "generated_utc": o.get("generated_utc")}
        if o else {"pipeline": "not reported by pipeline", "note": "the original run wrote no provenance.json"})
doc.update({"pipeline": f"SVcaller {describe} (SV table re-annotated {now[:10]}; original run: {orig.get('pipeline')})",
            "svcaller_commit": commit, "generated_utc": now, "sample": s})
doc.setdefault("tools", {})["annotsv"] = ann.split(":")[-1].split("--")[0]
doc.setdefault("images", {}).update({"annotsv": ann, "utils": ut})
doc["reannotation"] = {"date_utc": now, "svcaller_commit": commit, "steps_rerun": steps.split(),
                       "inputs": {"merged_vcf": vcf, "bam_for_depth": bam, "sv_pon": pon}, "origin": orig}
open(out, "w").write(json.dumps(doc, indent=2) + "\n")
PY
[ -z "$RBAM" ] || rm -f "$OUT/$S.filtered.bam" "$OUT/$S.filtered.bam.bai"
COMMIT=$(python3 -I -c 'import json,sys; print(json.load(open(sys.argv[1]))["svcaller_commit"])' "$OUT/provenance.json")   # was never assigned: set -u aborted after the outputs were written
echo "OK $S rows=$(($(wc -l < "$S.filtered.tsv") - 1)) svcaller=$COMMIT steps=${STEPS[*]}"
