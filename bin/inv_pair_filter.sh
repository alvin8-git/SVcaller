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
# ONE definition of the geometry (the shell variables ELIG and GEO below, the same samtools -e text for the rate and the filter):
#   ELIG  paired, mapped, mate mapped, not a duplicate, MAPQ >= 1 (Delly's default -q 1)
#   GEO   both mates on the same strand (FF or RR), same chromosome (RNEXT is "=" or equal to RNAME), 1 <= |TLEN| <= MAXINS.
#         TLEN 0 never matches: aligners such as bwa write TLEN 0 on supplementary/secondary records, and a supplementary
#         at TLEN 0 can be the far-breakpoint evidence of an inversion over 1 kb.
#   RATE (what the threshold was set on): over PRIMARY records only (samtools -F 0xD04), records meeting ELIG && GEO per 100,000
#         records meeting ELIG (each pair contributes both its mates to both counts, so it is per 100,000 pairs).
#         Supplementary and secondary records are not in the rate, so the threshold keeps its meaning.
#   FILTER (what Delly stops seeing, only above the threshold): every record meeting ELIG && GEO is dropped, whether it is
#         primary, SUPPLEMENTARY or SECONDARY. The artefact's supplementary alignments keep Delly's split-read assembly flooded
#         (docs/CHANGES.md 2026-12-04: a filter that kept them left 795,000 INV candidates on a 60x sample). A supplementary or
#         secondary record with a different chromosome, or |TLEN| > MAXINS, or TLEN 0, stays. Duplicates and MAPQ0 are never
#         removed. The counts removed, by type, go into the record.
# Inversions smaller than about 1 kb are then NOT assessed by delly (on a normal sample 101 of 110 PASS calls up to 1 kb were
# lost, and 99.4% of the PASS calls over 1 kb were kept).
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

ELIG='flag.paired && !flag.unmap && !flag.munmap && !flag.dup && mapq>=1'
GEO="((flag.reverse && flag.mreverse) || (!flag.reverse && !flag.mreverse)) && (rnext==\"=\" || rnext==rname) && ((tlen>=1 && tlen<=$MAXINS) || (tlen<=-1 && tlen>=-$MAXINS))"
pairs=$(samtools view -c -@ "$thr_n" -F 0xD04 $SAMP -e "$ELIG" "$bam" "$REGION")
short=$(samtools view -c -@ "$thr_n" -F 0xD04 $SAMP -e "($ELIG) && ($GEO)" "$bam" "$REGION")
[ "$pairs" -gt 0 ] || { echo "ERROR: no eligible reads counted on $REGION of $bam" >&2; exit 3; }
rate=$(awk -v k="$short" -v n="$pairs" 'BEGIN{printf "%.1f", 1e5*k/n}')

measure_only=0
[ "${INV_PAIR_MEASURE_ONLY:-0}" = 1 ] && measure_only=1
awk -v t="$thr" 'BEGIN{exit !(t+0 <= 0)}' && measure_only=1
flagged=$(awk -v r="$rate" -v t="$thr" 'BEGIN{print (t+0>0 && r+0>t+0) ? 1 : 0}')

filtered=0; rm_pri=0; rm_sup=0; rm_sec=0
if [ "$measure_only" = 0 ] && [ "$flagged" = 1 ]; then
    # level=1: low compression; this BAM is a work-folder intermediate for the INV step only and is never published.
    # -U writes the removed records (about 5% of the BAM) to a second file, counted by type and then deleted.
    samtools view -@ "$thr_n" -b --output-fmt-option level=1 -e "!(($ELIG) && ($GEO))" -U "$out.removed.bam" -o "$out.part" "$bam"
    mv "$out.part" "$out"
    samtools index -@ "$thr_n" "$out"
    read -r rm_pri rm_sup rm_sec < <(samtools view -@ "$thr_n" "$out.removed.bam" | awk -F'\t' '{f=$2; if(int(f/2048)%2) s++; else if(int(f/256)%2) c++; else p++} END{print p+0, s+0, c+0}')
    rm -f "$out.removed.bam"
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
removed="{\"primary\":$rm_pri,\"supplementary\":$rm_sup,\"secondary\":$rm_sec,\"total\":$((rm_pri+rm_sup+rm_sec))}"
printf '{"sample":"%s","run_id":"%s","input_bam":"%s","generated_utc":"%s","rate_per_100k_pairs":%s,"threshold_per_100k_pairs":%s,"flagged":%s,"filtered":%s,"inversions_under_1kb_not_assessed":%s,"measured_on":{"region":"%s","pair_fraction":%s,"seed":%s,"eligible_records":%s,"short_same_strand_records":%s,"max_insert":%s},"removed_records":%s,"text":"%s"}\n' \
    "$sample" "${INV_RUN_ID:-}" "$(readlink -f "$bam")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$rate" "$thr" "$(tf $flagged)" "$(tf $filtered)" "$(tf $filtered)" "$REGION" "$FRAC" "$SEED" "$pairs" "$short" "$MAXINS" "$removed" "$text" > "$sample.inv_filter.json"
printf 'sample\trate_per_100k_pairs\tthreshold_per_100k_pairs\tfiltered\tinversions_under_1kb_not_assessed\ttext\tremoved_primary\tremoved_supplementary\tremoved_secondary\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$sample" "$rate" "$thr" "$(yn $filtered)" "$(yn $filtered)" "$text" "$rm_pri" "$rm_sup" "$rm_sec" > "$sample.inv_filter.tsv"
echo "inv_pair_filter: $sample rate=$rate per 100k (eligible=$pairs short=$short, $REGION) threshold=$thr flagged=$flagged filtered=$filtered" >&2
