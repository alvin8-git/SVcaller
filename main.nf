#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { SVCALLER } from './workflows/svcaller'
include { delly_inv_cap_seconds } from './modules/delly/call'

def validate_params() {
    if (!params.input)     error "ERROR: --input is required"
    if (!params.ref_fasta) error "ERROR: --ref_fasta is required"
    delly_inv_cap_seconds(params.delly_inv_max_time)   // fail fast on a bad cap
}

// provenance.json per sample (versions of the producing tools, for OmniGen).
// Strictly non-blocking: any failure only logs a warning.
// Two stages. At START a minimal provenance.json is written in-process (no docker, no
// image pulls, milliseconds): when a run fails, Nextflow interrupts the onComplete
// thread during shutdown and kills the ~8 s version probes, so a failed run would
// otherwise leave no provenance.json. onComplete then replaces it with the full
// document (tool versions probed in their own images) on a best-effort basis.
def sample_ids() {
    file(params.input).splitCsv(header: true).collect { it.sample }.findAll { it }.unique()
}

def write_provenance_stub() {
    try {
        // One implementation of the version stamp: write_provenance.repo_state() (-dirty, -unverified).
        // Taken once here and kept: onComplete passes it back, so the results are always stamped with
        // the code that started the run.
        def describe = 'not reported'
        def commit = 'not reported'
        try {
            def g = new ProcessBuilder(['python3', "${projectDir}/bin/write_provenance.py".toString(), '--print-state'])
                .redirectErrorStream(false).start()
            def out = g.inputStream.text.trim()
            def parts = out.split('\t')
            if (g.waitFor() == 0 && parts.size() == 2) { describe = parts[0]; commit = parts[1] }
        } catch (Throwable ignored) { }
        startState = [describe: describe, commit: commit]
        sample_ids().each { s ->
            def d = new File("${params.outdir}/${s}".toString())
            d.mkdirs()
            def doc = [pipeline: "SVcaller ${describe}",
                       svcaller_commit: commit,
                       generated_utc: new Date().format("yyyy-MM-dd'T'HH:mm:ss'Z'", TimeZone.getTimeZone('UTC')),
                       sample: s, reference: [path: params.ref_fasta.toString()],
                       tools: [:], images: [:],
                       note: 'minimal record written at start; tool versions not reported (run did not finish)']
            new File(d, 'provenance.json').text =
                groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(doc)) + "\n"
        }
    } catch (Throwable t) {
        log.warn "provenance stub not written: ${t.message}"
    }
}

def write_provenance() {
    try {
        def ids = sample_ids()
        if (ids) {
            // Every element must be a java.lang.String: "${...}" is a GString, and
            // ProcessBuilder(List) then fails with "arraycopy: element type mismatch".
            List<String> cmd = ['python3', "${projectDir}/bin/write_provenance.py".toString(),
                                '--outdir', "${params.outdir}".toString(),
                                '--ref-fasta', "${params.ref_fasta}".toString(),
                                '--run-id', "${workflow.sessionId}".toString()]
            if (binding.hasVariable('startState')) {
                cmd.addAll(['--start-describe', startState.describe.toString(), '--start-commit', startState.commit.toString()])
            }
            ids.each { cmd.addAll(['--sample', it.toString()]) }
            def pr = new ProcessBuilder(cmd).redirectErrorStream(true).start()
            pr.inputStream.eachLine { log.info it }
            pr.waitFor()
        }
    } catch (Throwable t) {
        log.warn "provenance.json not written: ${t.message}"
    }
}

workflow {
    validate_params()
    write_provenance_stub()

    // Parse samplesheet → channel of [meta, fq1|null, fq2|null, bam|null]
    ch_input = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            def meta = [id: row.sample]
            def fq1  = row.fastq_1 ? file(row.fastq_1, checkIfExists: true) : null
            def fq2  = row.fastq_2 ? file(row.fastq_2, checkIfExists: true) : null
            def bam  = row.bam     ? file(row.bam,     checkIfExists: true) : null
            [meta, fq1, fq2, bam]
        }

    // Value channels so all subworkflows (PREPROCESS, SV_CALLING, CNV_CALLING, SMN_CALLING)
    // can each receive the same reference files without queue-channel exhaustion
    ch_fasta     = Channel.value(file(params.ref_fasta, checkIfExists: true))
    ch_fai       = Channel.value(file("${params.ref_fasta}.fai", checkIfExists: true))
    ch_dict      = Channel.value(file("${params.ref_fasta}".replaceAll(/\.fa(sta)?$/, ".dict"),
                                      checkIfExists: false))
    ch_bwt_index = Channel.value(file(params.ref_fasta).parent)

    // CLASSIC bwa index for SvABA. SvABA calls bwa_idx_load_from_disk internally, which
    // needs hg38.canonical.fa.{amb,ann,bwt,pac,sa} co-located with ref_fasta in the task
    // work dir. This is a DIFFERENT format from the bwa-mem2 index (.0123/.bwt.2bit.64)
    // used for alignment, so ch_bwt_index does NOT satisfy SvABA. Historically these files
    // were never staged and `2>&1 || true` masked the crash, so SvABA silently produced
    // nothing. Stage them explicitly (see modules/svaba/call.nf) — only required when SvABA
    // actually runs, so operators using --skip_svaba need not build the classic index.
    def bwa_prefix = params.bwa_index ?: params.ref_fasta
    ch_bwa_index = Channel.value(file("NO_BWA_INDEX"))
    if (!params.skip_svaba) {
        def bwa_exts    = ['amb', 'ann', 'bwt', 'pac', 'sa']
        def bwa_missing = bwa_exts.findAll { !file("${bwa_prefix}.${it}").exists() }
        if (bwa_missing) {
            error """ERROR: classic BWA index not found for ${bwa_prefix} """ +
                  """(missing: ${bwa_missing.collect { "${bwa_prefix}.${it}" }.join(', ')}).
SvABA needs the CLASSIC bwa index (.amb/.ann/.bwt/.pac/.sa) alongside the reference; the
bwa-mem2 alignment index (.0123/.bwt.2bit.64) is a different format and will NOT work.
Build it with:   bwa index ${bwa_prefix}
or run without SvABA:   --skip_svaba"""
        }
        ch_bwa_index = Channel.value(bwa_exts.collect {
            file("${bwa_prefix}.${it}", checkIfExists: true)
        })
    }

    ch_pon       = params.pon
                    ? Channel.value(file(params.pon, checkIfExists: true))
                    : Channel.value(file("NO_PON"))
    ch_intervals = params.intervals
                    ? Channel.value(file(params.intervals, checkIfExists: true))
                    : Channel.value(file("NO_INTERVALS"))
    ch_annotsv   = params.annotsv_db
                    ? Channel.value(file(params.annotsv_db, checkIfExists: true))
                    : Channel.value(file("NO_ANNOTSV"))
    // Value channels — shared reference files reused across every sample. A queue
    // channel (fromPath) holds one item and is consumed on the FIRST sample, so a
    // multi-sample process (e.g. CIRCOS_PLOT, EXPANSIONHUNTER) only runs once and the
    // rest of the samples silently vanish downstream. Must be Channel.value.
    ch_cytobands = Channel.value(file("${projectDir}/assets/GRCh38_cytobands.txt"))
    ch_catalog   = Channel.value(file(params.eh_catalog, checkIfExists: true))
    ch_trait_regions = Channel.value(file("${projectDir}/assets/cnv_trait_regions.bed",
                                          checkIfExists: true))
    // M8 alpha-globin assets. All three are GENERATED (bin/make_globin_panels.py,
    // bin/make_hba_deletion_alleles.py) — change the generator and re-run, never
    // hand-edit. Value channels for the reason above.
    ch_hba_segments = Channel.value(file("${projectDir}/assets/hba_segments.bed",
                                         checkIfExists: true))
    ch_hba_panel    = Channel.value(file("${projectDir}/assets/hba_pathogenic_sites.tsv",
                                         checkIfExists: true))
    ch_hba_alleles  = Channel.value(file("${projectDir}/assets/hba_deletion_alleles.tsv",
                                         checkIfExists: true))

    SVCALLER(
        ch_input, ch_fasta, ch_fai, ch_bwt_index, ch_bwa_index,
        ch_dict, ch_pon, ch_intervals, ch_annotsv,
        ch_cytobands, ch_catalog, ch_trait_regions,
        ch_hba_segments, ch_hba_panel, ch_hba_alleles,
    )
}

// Event handlers must live in the main script, not nextflow.config — in the
// config `workflow` is a ConfigObject and `onComplete` is rejected at parse time.
workflow.onComplete {
    // Replace the start-of-run stub with the full document (see write_provenance()).
    write_provenance()
    if (workflow.success && params.auto_cleanup) {
        def workDir = new File(workflow.workDir.toString())
        if (workDir.exists()) {
            log.info "auto_cleanup: removing work dir ${workDir}"
            workDir.deleteDir()
        }
    }
    if (workflow.success) {
        log.info "Pipeline complete. Results: ${params.outdir}"
        if (!params.auto_cleanup) {
            log.info "Tip: run 'bash bin/nf-cleanup.sh <sampleId>' to remove intermediates."
        }
    }
}
