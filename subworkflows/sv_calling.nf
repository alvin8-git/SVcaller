include { MANTA_CALL             } from '../modules/manta/call'
include { MANTA_RESIDUAL_REGIONS } from '../modules/manta/residual_regions'
include { DELLY_CALL_SVTYPE; delly_inv_cap_seconds } from '../modules/delly/call'
include { DELLY_MERGE            } from '../modules/delly/merge'
include { INV_PAIR_FILTER        } from '../modules/delly/inv_filter'
include { GRIDSS_CALL            } from '../modules/gridss/call'
include { GRIDSS_CONVERT_BND     } from '../modules/gridss/convert_bnd'
include { GRIDSS_SETUP           } from '../modules/gridss/setup'
include { GRIDSS_STUB            } from '../modules/gridss/stub'
include { SAMTOOLS_SUBSET        } from '../modules/samtools/subset'
include { EXPANSIONHUNTER        } from '../modules/expansionhunter/call'
include { INFER_SEX             } from '../modules/expansionhunter/infer_sex'
include { EH_SIZING              } from '../modules/expansionhunter/sizing'
include { JASMINE_MERGE          } from '../modules/jasmine/merge'
include { TRA_CONSENSUS          } from '../modules/jasmine/tra_consensus'
include { SCRAMBLE_CALL          } from '../modules/scramble/call'
include { SCRAMBLE_STUB          } from '../modules/scramble/stub'
include { MELT_CALL              } from '../modules/melt/call'
include { MELT_MERGE             } from '../modules/melt/merge'
include { MELT_STUB              } from '../modules/melt/stub'
include { SVABA_CALL             } from '../modules/svaba/call'
include { STRLING_CALL           } from '../modules/strling/call'

workflow SV_CALLING {
    take:
    ch_validated_bam // [ meta, bam, bai ] — already canonical-filtered + ref-validated (svcaller.nf)
    ch_fasta         // path
    ch_fai           // path
    ch_eh_catalog    // path
    ch_bwa_index     // classic bwa index files (.amb/.ann/.bwt/.pac/.sa) for SvABA

    main:
    // FILTER_CHROMS + VALIDATE_REF_BAM were lifted to svcaller.nf so CNV/SMN/traits
    // share the same validated BAM. This subworkflow receives it ready to use.

    // DELLY: fan out 5 SV types in parallel. BND is listed first on purpose: it is the
    // longest type and bounds the sample's wall time, so it must claim a slot first
    // when cores are scarce (the merge is order-independent); collect groupTuple(size:5) → merge.
    // (INV is mixed in last: it starts after INV_PAIR_FILTER's quick measurement; ordering is not relied on.)
    // The INV cap (params.delly_inv_max_time) rides along as an input value; the other types get 0.
    // INV reads the output of INV_PAIR_FILTER: the validated BAM itself, or (only for a sample whose short same-strand pair
    // rate is above params.inv_pair_threshold) that BAM without those pairs. The other four types always read the full BAM.
    INV_PAIR_FILTER(ch_validated_bam)
    ch_delly_input = ch_validated_bam.combine(Channel.from(['BND', 'DEL', 'INS', 'DUP']))
        .map { meta, bam, bai, t -> [meta, bam, bai, t, 0] }
        .mix(INV_PAIR_FILTER.out.bam.map { meta, bam, bai -> [meta, bam, bai, 'INV', delly_inv_cap_seconds(params.delly_inv_max_time)] })
    DELLY_CALL_SVTYPE(ch_delly_input, ch_fasta, ch_fai)
    DELLY_MERGE(DELLY_CALL_SVTYPE.out.vcf.groupTuple(size: 5))

    // Run on the validated, canonical-filtered BAM, same as STRling and every SV
    // caller. EH used to take the raw ch_bam, so for a full-hg38 BAM input the two
    // STR callers (EH + STRling) genotyped DIFFERENT read sets (the raw BAM keeps
    // reads whose mate is on an alt contig; the filtered BAM drops them), and EH
    // alone skipped the VALIDATE_REF_BAM pre-flight. Both now see ch_validated_bam.
    INFER_SEX(ch_validated_bam)
    EXPANSIONHUNTER(ch_validated_bam.join(INFER_SEX.out.sex), ch_fasta, ch_fai, ch_eh_catalog)
    EH_SIZING(EXPANSIONHUNTER.out.json.join(INFER_SEX.out.sex.map { m, j, t -> [m, j] }),
             file("${projectDir}/assets/eh_count_offsets.tsv", checkIfExists: true),
             file("${projectDir}/assets/eh_graded_variants.tsv", checkIfExists: true))

    // P6: STRling genome-wide STR expansion detection (parallel with EH)
    if (!params.skip_strling) {
        STRLING_CALL(ch_validated_bam, ch_fasta, ch_fai)
        ch_strling_tsv = STRLING_CALL.out.tsv
    } else {
        ch_strling_tsv = Channel.empty()
    }

    // Manta always runs first; its output feeds tiered GRIDSS when enabled
    MANTA_CALL(ch_validated_bam, ch_fasta, ch_fai)

    // GRIDSS/MELT are opt-in (2026-11-07): --run_gridss / --run_melt, or the old --skip_X false.
    if (params.run_gridss || !params.skip_gridss) {
        GRIDSS_SETUP(ch_fasta, ch_fai)

        if (params.tiered_gridss) {
            MANTA_RESIDUAL_REGIONS(MANTA_CALL.out.vcf, ch_fai)
            SAMTOOLS_SUBSET(
                ch_validated_bam.join(MANTA_RESIDUAL_REGIONS.out.bed)
            )
            GRIDSS_CALL(
                SAMTOOLS_SUBSET.out.bam, ch_fasta, ch_fai,
                GRIDSS_SETUP.out.amb, GRIDSS_SETUP.out.ann,
                GRIDSS_SETUP.out.bwt, GRIDSS_SETUP.out.pac,
                GRIDSS_SETUP.out.sa
            )
        } else {
            GRIDSS_CALL(
                ch_validated_bam, ch_fasta, ch_fai,
                GRIDSS_SETUP.out.amb, GRIDSS_SETUP.out.ann,
                GRIDSS_SETUP.out.bwt, GRIDSS_SETUP.out.pac,
                GRIDSS_SETUP.out.sa
            )
        }
        // Convert BND pairs → simple DEL/DUP/INV so Jasmine can merge them correctly.
        // Raw GRIDSS output is all BND; without conversion GRIDSS contributes 0 SVs.
        GRIDSS_CONVERT_BND(
            GRIDSS_CALL.out.vcf.join(GRIDSS_CALL.out.tbi)
        )
        ch_gridss_vcf = GRIDSS_CONVERT_BND.out.vcf
    } else {
        GRIDSS_STUB(ch_validated_bam)
        ch_gridss_vcf = GRIDSS_STUB.out.vcf
    }

    if (params.run_scramble || !params.skip_scramble) {
        SCRAMBLE_CALL(ch_validated_bam, ch_fasta, ch_fai)
        ch_scramble_vcf = SCRAMBLE_CALL.out.vcf
    } else {
        SCRAMBLE_STUB(ch_validated_bam)
        ch_scramble_vcf = SCRAMBLE_STUB.out.vcf
    }

    if (params.run_melt || !params.skip_melt) {
        // Fan out the 4 ME types (ALU, HERVK, LINE1, SVA) in parallel, one MELT Single
        // per task, then collect into MELT_MERGE. Same pattern as DELLY's 5 SV types.
        // groupTuple(size: 4) waits for all 4 types before merging; a crashed type
        // fails its own task and the whole sample, so the merge never sees a partial set.
        ch_melt_input = ch_validated_bam.combine(Channel.from(['ALU', 'HERVK', 'LINE1', 'SVA']))
        MELT_CALL(ch_melt_input, ch_fasta, ch_fai)
        MELT_MERGE(MELT_CALL.out.vcf.groupTuple(size: 4))
        ch_melt_vcf = MELT_MERGE.out.vcf
    } else {
        MELT_STUB(ch_validated_bam)
        ch_melt_vcf = MELT_STUB.out.vcf
    }

    // SvABA is NOT part of the ensemble. modules/jasmine/merge.nf reads vcfs[0..4]
    // only and never vcfs[5], so SvABA's VCF is never merged. It therefore does not
    // enter ch_to_merge below, and no stub is produced when skipped (the old stub
    // rode the merge join to be discarded). SVABA_CALL runs ONLY when explicitly
    // re-enabled, for evaluation; wire vcfs[5] into merge.nf before trusting it.
    // See docs/reorg-plan-2026-07-21.md and test_ensemble_caller_count.
    if (!params.skip_svaba) {
        SVABA_CALL(ch_validated_bam, ch_fasta, ch_fai, ch_bwa_index)
    }

    // Collect the 5 ensemble VCF slots per sample and merge with JASMINE (min_support=1).
    // GRIDSS/MELT slots hold empty stubs when not run. JASMINE_MERGE (caller_set.sh) lists only the
    // callers that ran, in order [manta, delly, gridss?, scramble?, melt?]; that order is the SUPP_VEC
    // bit order and is recorded in <id>.sv_callers.json and the VCF header (##SVcaller_callers=).
    ch_to_merge = MANTA_CALL.out.vcf
        .join(DELLY_MERGE.out.vcf)
        .join(ch_gridss_vcf)
        .join(ch_scramble_vcf)
        .join(ch_melt_vcf)
        .map { meta, manta_vcf, delly_vcf, gridss_vcf, scramble_vcf, melt_vcf ->
            [meta, [manta_vcf, delly_vcf, gridss_vcf, scramble_vcf, melt_vcf]]
        }

    JASMINE_MERGE(ch_to_merge, ch_fasta, ch_fai)

    // Rebuild cross-caller support for translocations (Jasmine leaves all TRA at
    // SUPP=1). Produces the published final sv_merged.vcf.gz.
    TRA_CONSENSUS(JASMINE_MERGE.out.vcf.join(JASMINE_MERGE.out.tbi))

    emit:
    sv_vcf      = TRA_CONSENSUS.out.vcf
    sv_tbi      = TRA_CONSENSUS.out.tbi
    str_vcf     = EXPANSIONHUNTER.out.vcf
    str_summary = EH_SIZING.out.tsv
    sv_not_assessed = DELLY_CALL_SVTYPE.out.not_assessed   // INV task only: header only = delly INV finished, a row = it hit the cap
    strling_tsv = ch_strling_tsv
}
