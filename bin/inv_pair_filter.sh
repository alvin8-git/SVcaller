#!/bin/bash
# Measure the rate of SHORT SAME-STRAND read pairs and, only for a sample above the threshold, remove them from the BAM
# that the Delly INV step reads. Runs inside the samtools image (samtools, bash, awk).
#
# usage: inv_pair_filter.sh <sample> <bam> <out.bam> <threshold_per_100k> [threads]
#   threshold <= 0, or env INV_PAIR_MEASURE_ONLY=1   measure and record only; never filter
#   env INV_RUN_ID   written into the record so provenance can tell this run's record from a stale one
# writes (cwd): <out.bam> + index   the filtered BAM when flagged, else symlinks to the input BAM and its index (also in
#                                   measure-only mode: the INV step always gets a BAM, the process declares it as an output)
#               <sample>.inv_filter.json    the record (provenance reads it)
#               <sample>.inv_filter.tsv     one row (OmniGen reads it)
#
# Why (2026-12-01): on three 43-65x samples a library artefact (about 2-4 short same-strand pairs per 100 pairs, against
# 0.1-0.2 in normal samples) gave Delly 775,000 INV candidates and its single-threaded split-read assembly ran past 8 h.
# With these pairs removed the same input finished in 38 min (docs/CHANGES.md 2026-12-01).
#
# ONE definition serves the measurement and the filter. A COUNTED record is: primary (not secondary, not supplementary),
# mapped, paired, mate mapped, not a duplicate, MAPQ >= 1 (Delly's default -q 1), and, for the numerator, on the same
# chromosome as its mate (RNEXT is "=" or equal to RNAME), both mates on the same strand (FF or RR), |TLEN| <= MAXINS.
#   rate = numerator records / eligible records x 100,000   (each pair contributes both its mates to both counts, so this is
#          the rate per 100,000 pairs)
# The filter drops exactly the numerator records, so supplementary/secondary records (split-read evidence of inversions larger
# than 1 kb), duplicates and MAPQ0 reads are never removed. Inversions smaller than about 1 kb are then NOT assessed by delly.
# Measured on one chromosome (chr2 or 2, from the BAM header; a diffuse artefact shows everywhere), 10% of read pairs by a
# FIXED seed (samtools -s).
# Any samtools failure aborts the script (pipefail), never a partial rate.
set -euo pipefail
sample=$1; bam=$2; out=$3; thr=$4; thr_n=${5:-4}
MAXINS=${INV_PAIR_MAXINS:-1000}; FRAC=${INV_PAIR_FRAC:-0.10}; SEED=11          # the env overrides are for tests only
SAMP="-s $SEED.${FRAC#0.}"; [ "$FRAC" = 1 ] && SAMP=""
[ -s "$bam" ] || { echo "ERROR: missing BAM $bam" >&2; exit 2; }

# region: chr2 or 2, whatever the header names it
REGION=${INV_PAIR_REGION:-}
if [ -z "$REGION" ]; then
    contigs=$(samtools view -H "$bam" | awk -F'\t' '$1=="@SQ"{for(i=2;i<=NF;i++) if($i ~ /^SN:/) print substr($i,4)}')
    # awk reads the whole list (grep -q would close the pipe early and, under pipefail, fail on a header with thousands of contigs)
    for c in chr2 2; do printf '%s\n' "$contigs" | awk -v c="$c" '$0==c{f=1} END{exit !f}' && { REGION=$c; break; }; done
    [ -n "$REGION" ] || { echo "ERROR: $bam has neither contig chr2 nor 2 in its header; cannot measure the short same-strand pair rate" >&2; exit 3; }
fi

res=$(samtools view -@ "$thr_n" -F 0xD04 $SAMP "$bam" "$REGION" | awk -v maxins="$MAXINS" '
    function bit(f,b){return int(f/b)%2}
    BEGIN{FS="\t"}
    { f=$2; if(!bit(f,1) || bit(f,8) || $5<1) next
      n++
      if(($7=="=" || $7==$3) && bit(f,16)==bit(f,32)){ a=$9<0?-$9:$9; if(a<=maxins) k++ } }
    END{ printf "%d %d", n+0, k+0 }')
pairs=${res% *}; short=${res#* }
[ "$pairs" -gt 0 ] || { echo "ERROR: no eligible reads counted on $REGION of $bam" >&2; exit 3; }
rate=$(awk -v k="$short" -v n="$pairs" 'BEGIN{printf "%.1f", 1e5*k/n}')

measure_only=0
[ "${INV_PAIR_MEASURE_ONLY:-0}" = 1 ] && measure_only=1
awk -v t="$thr" 'BEGIN{exit !(t+0 <= 0)}' && measure_only=1
flagged=$(awk -v r="$rate" -v t="$thr" 'BEGIN{print (t+0>0 && r+0>t+0) ? 1 : 0}')

filtered=0
if [ "$measure_only" = 0 ] && [ "$flagged" = 1 ]; then
    # level=1: low compression; this BAM is a work-folder intermediate for the INV step only and is never published
    samtools view -@ "$thr_n" -b --output-fmt-option level=1 -e "!(flag.paired && !flag.unmap && !flag.munmap && !flag.secondary && !flag.supplementary && !flag.dup && mapq>=1 && ((flag.reverse && flag.mreverse) || (!flag.reverse && !flag.mreverse)) && (rnext==\"=\" || rnext==rname) && tlen<=$MAXINS && tlen>=-$MAXINS)" -o "$out.part" "$bam"
    mv "$out.part" "$out"
    samtools index -@ "$thr_n" "$out"
    filtered=1
else
    # not flagged, or measure-only: the INV step reads the input unchanged (symlinks, index of either kind)
    rm -f "$out" "$out.bai" "$out.csi"
    ln -s "$(readlink -f "$bam")" "$out"
    idx=
    for i in "$bam.bai" "${bam%.bam}.bai" "$bam.csi"; do [ -s "$i" ] && { idx=$i; break; }; done
    if [ -n "$idx" ]; then
        case "$idx" in *.csi) ln -s "$(readlink -f "$idx")" "$out.csi";; *) ln -s "$(readlink -f "$idx")" "$out.bai";; esac
    else
        samtools index -@ "$thr_n" "$bam" "$out.bai"      # no index beside the input: build one, and fail loud if that fails
    fi
fi
yn() { [ "$1" = 1 ] && echo yes || echo no; }
tf() { [ "$1" = 1 ] && echo true || echo false; }
text="Delly INV input: short same-strand pairs measured at $rate per 100k pairs (threshold $thr); filtered: $(yn $filtered)"
[ "$filtered" = 1 ] && text="$text; inversions under about 1 kb not assessed"
printf '{"sample":"%s","run_id":"%s","input_bam":"%s","generated_utc":"%s","rate_per_100k_pairs":%s,"threshold_per_100k_pairs":%s,"flagged":%s,"filtered":%s,"inversions_under_1kb_not_assessed":%s,"measured_on":{"region":"%s","pair_fraction":%s,"seed":%s,"eligible_records":%s,"short_same_strand_records":%s,"max_insert":%s},"text":"%s"}\n' \
    "$sample" "${INV_RUN_ID:-}" "$(readlink -f "$bam")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$rate" "$thr" "$(tf $flagged)" "$(tf $filtered)" "$(tf $filtered)" "$REGION" "$FRAC" "$SEED" "$pairs" "$short" "$MAXINS" "$text" > "$sample.inv_filter.json"
printf 'sample\trate_per_100k_pairs\tthreshold_per_100k_pairs\tfiltered\tinversions_under_1kb_not_assessed\ttext\n%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$sample" "$rate" "$thr" "$(yn $filtered)" "$(yn $filtered)" "$text" > "$sample.inv_filter.tsv"
echo "inv_pair_filter: $sample rate=$rate per 100k (eligible=$pairs short=$short, $REGION) threshold=$thr flagged=$flagged filtered=$filtered" >&2
