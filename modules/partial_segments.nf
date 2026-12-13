// Partial result of a sample with no candidate plastome (ASM-03, D08):
// bin/partial_segments.py on the graphs of every assembler. Published in
// <outdir>/<sample>/partial/; SAMPLE_FAILED then fails the sample.

process PARTIAL_SEGMENTS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/partial_segments.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/partial" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(graphs, stageAs: 'graphs/*'), val(assemblers)

    output:
    tuple val(meta), path("${meta.id}.partial.fasta"), path("${meta.id}.partial.tsv"), emit: partial
    path 'versions.tsv', emit: versions

    script:
    def gfa_args = [assemblers, graphs instanceof List ? graphs : [graphs]].transpose()
        .collect { assembler, gfa -> "--gfa ${assembler}=${gfa}" }.join(' ')
    """
    partial_segments.py ${gfa_args} \\
        --fasta ${meta.id}.partial.fasta --table ${meta.id}.partial.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf '>%s:edge_1\\nACGT\\n' '${assemblers[0]}' > ${meta.id}.partial.fasta
    printf 'segment\\tlength\\tdepth\\tlinks\\n%s:edge_1\\t4\\t\\t0\\n' '${assemblers[0]}' > ${meta.id}.partial.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
