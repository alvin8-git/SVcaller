#!/bin/bash
# Fold Delly INV calls into an EXISTING published <sample>.sv_merged.vcf.gz without re-running Manta or the other
# Delly types. Runs inside the Jasmine container (jasmine, awk, bgzip, tabix); bin/fold_delly_inv.sh drives it.
#
# usage (cwd = scratch dir): fold_delly_inv_core.sh <sample> <merged.vcf.gz> <delly_inv.vcf.gz> <out.vcf.gz> <fasta>
#   <delly_inv.vcf.gz>  the INV VCF after the DELLY_MERGE step (text, bgzipped), from a COMPLETED delly INV run
#
# Why this is a faithful stand-in for the original JASMINE_MERGE (modules/jasmine/merge.nf): with the default caller
# set Manta emits no INV record (inversions are BND, see docs/CHANGES.md 2026-11-14), so the INV records of a merged
# VCF come from Delly alone, and Jasmine does not merge two records of the same file. The same Delly pre-filter,
# the same `jasmine` flags and the same post-merge filter are applied to the INV file alone, with a header-only file
# in the Manta slot so SUPP_VEC keeps its two bits. KEEP THE TWO awk PROGRAMS IN SYNC WITH modules/jasmine/merge.nf
# (tests/test_fold_delly_inv.py compares them). TRA_CONSENSUS leaves non-TRA records untouched, so it is not re-run.
# Aborts (never a partial file) when: the merged VCF already holds an INV record, a new record is not INV, a new ID
# already exists, a new INFO key is not already used by the merged VCF, or the column count differs.
set -euo pipefail
sample=$1; merged=$2; dinv=$3; out=$4; fasta=$5
export LC_ALL=C

# (awk reads everything: `grep -q` would end the pipe early and, under pipefail, read as "no INV records")
n_have=$(zcat "$merged" | awk -F'\t' '!/^#/ && $8 ~ /(^|;)SVTYPE=INV(;|$)/{n++} END{print n+0}')
if [ "$n_have" -gt 0 ]; then
    echo "ERROR: $merged already holds $n_have INV records; refusing to fold INV calls in twice" >&2; exit 1; fi

# --- Delly pre-filter: verbatim from modules/jasmine/merge.nf (vcfs[1]) ---
zcat "$dinv" | awk '
        BEGIN{OFS="\t"; keep="^(SVTYPE|END|SVLEN|CIPOS|CIEND|HOMLEN|HOMSEQ|INSSEQ)$"}
        /^#/{print;next}
        $1~/^chr([0-9]+|X|Y|M)$/ && $7=="PASS"{
            n=split($8,info,";"); new_info=""
            for(i=1;i<=n;i++){
                key=info[i]; if(index(key,"=")) key=substr(key,1,index(key,"=")-1)
                if(key ~ keep || info[i]=="IMPRECISE" || info[i]=="PRECISE")
                    new_info=(new_info=="")?info[i]:new_info";"info[i]
            }
            $8=(new_info=="")?".":new_info; print
        }' > delly_inv_f.vcf

nrec=$(grep -vc '^#' delly_inv_f.vcf || true)
ncol=$(zcat "$merged" | awk -F'\t' '/^#CHROM/{n=NF} END{print n}')     # no early `exit`: zcat would get SIGPIPE and pipefail would abort silently on a big VCF
: > inv_records.txt
if [ "${nrec:-0}" -gt 0 ]; then
    grep '^#' delly_inv_f.vcf > manta_stub.vcf          # header-only: the Manta slot of SUPP_VEC
    printf 'manta_stub.vcf\ndelly_inv_f.vcf\n' > vcf_list.txt
    jasmine file_list=vcf_list.txt out_file=inv.jasmine.vcf genome_file="$fasta" min_support=1 --normalize_type --ignore_strand
    # --- post-merge filter: verbatim from modules/jasmine/merge.nf, callers/gpos for a Manta+Delly run ---
    awk -v callers="Manta,Delly" -v gpos="0" 'BEGIN{OFS="\t"}
        /^##FORMAT/{if(/ID=GT,/)print; next}
        /^#CHROM/{
            print "##INFO=<ID=MEITYPE,Number=1,Type=String,Description=\"Mobile element insertion type (ALU/LINE1/SVA/HERVK)\">"
            print "##SVcaller_callers=" callers
            print; next
        }
        /^#/{print;next}
        {
            supp=""; svlen=0; is_tra=0; is_ins=0
            n=split($8,info,";")
            for(i=1;i<=n;i++){
                if(index(info[i],"SUPP_VEC=")==1) supp=substr(info[i],10)
                if(index(info[i],"SVTYPE=")==1){
                    t=substr(info[i],8)
                    if(t=="TRA"||t=="BND") is_tra=1
                    if(t=="INS") is_ins=1
                }
                if(index(info[i],"SVLEN=")==1){ svlen=substr(info[i],7)+0; if(svlen<0) svlen=-svlen }
            }
            if(supp!=""){
                ones=0; for(j=1;j<=length(supp);j++) if(substr(supp,j,1)=="1") ones++
                if(gpos>0 && is_tra && ones==1 && substr(supp,gpos,1)=="1") next
                if(ones==1 && svlen>10000 && !is_ins) next
            }
            m=split($9,f,":"); gt_i=1
            for(i=1;i<=m;i++){if(f[i]=="GT"){gt_i=i;break}}
            split($10,s,":"); $9="GT"; $10=s[gt_i]
            print
        }' inv.jasmine.vcf > inv.filt.vcf
    grep -v '^#' inv.filt.vcf > inv_records.txt || true
    # Jasmine does not merge two records of one file, so every pre-filtered record must come out of it
    n_jas=$(grep -vc '^#' inv.jasmine.vcf || true)
    [ "${n_jas:-0}" -eq "$nrec" ] || { echo "ERROR: $nrec INV records went into jasmine, $n_jas came out" >&2; exit 1; }
fi
n_new=$(grep -c . inv_records.txt || true)
# the post-merge filter may drop single-caller records over 10 kb, and nothing else
n_dropped=$(( ${n_jas:-0} - ${n_new:-0} ))
if [ "${nrec:-0}" -gt 0 ]; then
    n_big=$(awk -F'\t' '!/^#/{ if(match($8,/SVLEN=-?[0-9]+/)){l=substr($8,RSTART+6,RLENGTH-6)+0; if(l<0)l=-l; if(l>10000)b++} } END{print b+0}' inv.jasmine.vcf)
    [ "$n_dropped" -le "$n_big" ] || { echo "ERROR: $n_dropped records dropped after jasmine but only $n_big are over 10 kb" >&2; exit 1; }
fi

# --- checks, then the combined file ---
if [ "${n_new:-0}" -gt 0 ]; then
    if [ "$(awk -F'\t' '{print NF}' inv_records.txt | sort -u | tr '\n' ' ')" != "$ncol " ]; then
        echo "ERROR: new INV records do not have the merged VCF's $ncol columns" >&2; exit 1; fi
    if [ "$(awk -F'\t' '{n=split($8,a,";"); t=""; for(i=1;i<=n;i++) if(a[i]~/^SVTYPE=/) t=a[i]; print t}' inv_records.txt | sort -u | tr '\n' ' ')" != "SVTYPE=INV " ]; then
        echo "ERROR: new records are not all SVTYPE=INV" >&2; exit 1; fi
    zcat "$merged" | grep '^##INFO=<ID=' | sed 's/^##INFO=<ID=\([^,]*\),.*/\1/' | sort -u > hdr_info.txt
    awk -F'\t' '{n=split($8,a,";"); for(i=1;i<=n;i++){k=a[i]; sub(/=.*/,"",k); print k}}' inv_records.txt | sort -u > new_info.txt
    # A key is accepted when the merged VCF already uses it: declared in its header, or present on its records
    # (Jasmine writes STRANDS=?? on every record without declaring it; the real merged VCFs are the same).
    zcat "$merged" | grep -v '^#' | awk -F'\t' '{n=split($8,a,";"); for(i=1;i<=n;i++){k=a[i]; sub(/=.*/,"",k); print k}}' | sort -u > rec_info.txt
    sort -u hdr_info.txt rec_info.txt > old_info.txt
    miss=$(comm -13 old_info.txt new_info.txt | tr '\n' ' ')
    if [ -n "$miss" ]; then echo "ERROR: INFO keys not used by the merged VCF: $miss" >&2; exit 1; fi
    zcat "$merged" | grep -v '^#' | cut -f3 | sort > ids_old.txt
    cut -f3 inv_records.txt | sort > ids_new.txt
    if [ -n "$(comm -12 ids_old.txt ids_new.txt | head -1)" ] || [ -n "$(uniq -d ids_new.txt | head -1)" ]; then
        echo "ERROR: a new INV record ID already exists in the merged VCF" >&2; exit 1; fi
fi
zcat "$merged" | grep '^#' > combined.vcf
{ zcat "$merged" | grep -v '^#' || true; cat inv_records.txt; } | sort -T . -k1,1 -k2,2n >> combined.vcf
bgzip -c combined.vcf > "$out.part"
tabix -p vcf "$out.part"
mv "$out.part" "$out"; mv "$out.part.tbi" "$out.tbi"
echo "folded_inv_records=${n_new:-0} dropped_over_10kb_single_caller=${n_dropped} delly_inv_records_in=$(zcat "$dinv" | grep -vc '^#' || true) passing_prefilter=${nrec:-0} sample=$sample"
