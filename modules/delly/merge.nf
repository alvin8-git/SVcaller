process DELLY_MERGE {
    tag "${meta.id}"
    label 'process_single'
    // pipefail: a failing `bcftools concat` in the pipe below once could leave an empty or partial merged VCF behind unnoticed
    shell '/bin/bash', '-euo', 'pipefail'

    input:
    tuple val(meta), path(vcfs)

    output:
    tuple val(meta), path("${meta.id}.delly.sv.vcf.gz"),     emit: vcf
    tuple val(meta), path("${meta.id}.delly.sv.vcf.gz.tbi"), emit: tbi
    path "versions.yml",                                       emit: versions

    script:
    """
    # Delly outputs BCF (BGZF binary) even with .vcf extension; bcftools reads by magic.
    # --allow-overlaps requires index files which are not staged; index each file first.
    for vcf in ${meta.id}.delly.DEL.vcf ${meta.id}.delly.INS.vcf \
                ${meta.id}.delly.INV.vcf ${meta.id}.delly.DUP.vcf \
                ${meta.id}.delly.BND.vcf; do
        bcftools index "\$vcf"
    done
    bcftools concat -a --allow-overlaps \\
        ${meta.id}.delly.DEL.vcf \\
        ${meta.id}.delly.INS.vcf \\
        ${meta.id}.delly.INV.vcf \\
        ${meta.id}.delly.DUP.vcf \\
        ${meta.id}.delly.BND.vcf | \\
    bcftools sort -O z -o ${meta.id}.delly.sv.vcf.gz
    tabix -p vcf ${meta.id}.delly.sv.vcf.gz

    # The merge must keep every record: sum of the five inputs = records in the output.
    n_in=0
    for vcf in ${meta.id}.delly.DEL.vcf ${meta.id}.delly.INS.vcf \
                ${meta.id}.delly.INV.vcf ${meta.id}.delly.DUP.vcf \
                ${meta.id}.delly.BND.vcf; do
        n_in=\$(( n_in + \$(bcftools view -H "\$vcf" | wc -l) ))
    done
    n_out=\$(bcftools view -H ${meta.id}.delly.sv.vcf.gz | wc -l)
    [ "\$n_in" -eq "\$n_out" ] || { echo "ERROR: DELLY_MERGE input records \$n_in, output records \$n_out" >&2; exit 1; }

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -1 | awk '{print \$2}')
    END_VERSIONS
    """
}
