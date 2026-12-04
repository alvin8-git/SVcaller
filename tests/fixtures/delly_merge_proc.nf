// Process-level harness for tests/test_delly_merge_fail_loud.py: runs DELLY_MERGE alone under Nextflow.
nextflow.enable.dsl = 2
include { DELLY_MERGE } from '../../modules/delly/merge'
workflow {
    DELLY_MERGE(Channel.of([[id: 'S1'], ['DEL', 'INS', 'INV', 'DUP', 'BND'].collect { file("${params.dir}/S1.delly.${it}.vcf") }]))
    DELLY_MERGE.out.vcf.view { meta, v -> "OUT ${v.name}" }
}
