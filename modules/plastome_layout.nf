// Lay out candidate plastomes from an assembler's graph (LAY-01, LAY-02,
// LAY-04): bin/plastome_layout.py. The table is published beside the
// assembly.

process PLASTOME_LAYOUT {
    tag "${meta.id}:${assembler}"
    label 'process_single'

    conda "${moduleDir}/envs/plastome_layout.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/assembly" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.layout.tsv') ? name : null }

    input:
    tuple val(meta), path(gfa), val(assembler)

    output:
    tuple val(meta), path("${meta.id}.${assembler}.candidates.fasta"), path("${meta.id}.${assembler}.layout.tsv"), emit: candidates
    path 'versions.tsv', emit: versions

    script:
    """
    plastome_layout.py --gfa ${gfa} --assembler ${assembler} \\
        --min-length ${params.plastome_min_length} \\
        --max-length ${params.plastome_max_length} \\
        --fasta ${meta.id}.${assembler}.candidates.fasta \\
        --table ${meta.id}.${assembler}.layout.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf '>%s:component_1\\nACGT\\n' '${assembler}' > ${meta.id}.${assembler}.candidates.fasta
    printf 'component\\tsegments\\tlayout\\tlsc\\tir\\tssc\\tlength\\tcandidate\\n%s:component_1\\ts1,s2,s3\\ttripartite\\t2\\t1\\t0\\t4\\tyes\\n' '${assembler}' > ${meta.id}.${assembler}.layout.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
