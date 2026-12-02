// Measure the short same-strand read-pair rate and, only above params.inv_pair_threshold, drop those pairs from the BAM that
// the Delly INV step reads (bin/inv_pair_filter.sh; why: docs/CHANGES.md 2026-12-01). Every other SV type keeps the full BAM.
// Below the threshold, and with a threshold of 0 (measure only), the output BAM is a symlink to the input. The record carries this
// run's session id so provenance can reject a stale one. The filtered BAM is a work-folder intermediate (-l 1), never published. Always writes <id>.inv_filter.{json,tsv}.
process INV_PAIR_FILTER {
    tag "${meta.id}"
    label 'process_medium'
    // The record says what was measured, the threshold, whether the INV input was filtered, and that inversions
    // under about 1 kb are then not assessed. provenance.json carries the same block.
    publishDir "${params.outdir}/${meta.id}", mode: 'copy', pattern: "*.inv_filter.{json,tsv}"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.inv_input.bam"), path("${meta.id}.inv_input.bam.{bai,csi}"), emit: bam
    tuple val(meta), path("${meta.id}.inv_filter.json"), path("${meta.id}.inv_filter.tsv"), emit: record

    script:
    """
    INV_RUN_ID=${workflow.sessionId} inv_pair_filter.sh ${meta.id} ${bam} ${meta.id}.inv_input.bam ${params.inv_pair_threshold} ${task.cpus}
    """
}
