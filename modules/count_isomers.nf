// Reads spanning an IR copy, per isomer (ISO-01, ISO-02):
// bin/count_isomers.py, published in isomers/. Without a PAF (an IR-less
// plastome has no isomers to map to) every count is zero.

process COUNT_ISOMERS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/count_isomers.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/isomers" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(layout), path(paf)

    output:
    tuple val(meta), path("${meta.id}.isomers.tsv"), path("${meta.id}.isomer_reads.tsv"), emit: counts
    path 'versions.tsv', emit: versions

    script:
    """
    count_isomers.py --paf ${paf ?: '/dev/null'} --layout ${layout} \\
        --min-anchor ${params.iso_min_anchor} \\
        --counts ${meta.id}.isomers.tsv --reads ${meta.id}.isomer_reads.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf 'isomer\\tirb_spanning\\tira_spanning\\nA\\t0\\t0\\nB\\t0\\t0\\n' > ${meta.id}.isomers.tsv
    printf 'read\\tisomer\\tcopy\\n' > ${meta.id}.isomer_reads.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
