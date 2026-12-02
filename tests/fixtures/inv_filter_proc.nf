// Process-level harness for tests/test_inv_pair_filter.py: runs INV_PAIR_FILTER alone under Nextflow.
nextflow.enable.dsl = 2
include { INV_PAIR_FILTER } from '../../modules/delly/inv_filter'
workflow {
    INV_PAIR_FILTER(Channel.of([[id: 'S1'], file(params.bam), file(params.bam + params.idx)]))
    INV_PAIR_FILTER.out.bam.view { meta, b, i -> "OUT ${b.name} ${i.name} ${b.isLink() ? 'link' : 'file'}" }
}
