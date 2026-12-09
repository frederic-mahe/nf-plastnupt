// Find the IR of a candidate from its self-alignment and write it from the
// middle of the LSC (LAY-03, LAY-05): bin/find_inverted_repeat.py.

process FIND_INVERTED_REPEAT {
    tag "${meta.id}:${meta.candidate}"
    label 'process_single'

    conda "${moduleDir}/envs/find_inverted_repeat.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(paf)

    output:
    tuple val(meta), path("${meta.candidate_file}.fasta"), path("${meta.candidate_file}.coords.tsv"), emit: candidate
    path 'versions.tsv', emit: versions

    script:
    """
    find_inverted_repeat.py --fasta ${fasta} --paf ${paf} \\
        --min-ir-length ${params.ir_min_length} \\
        --out ${meta.candidate_file}.fasta \\
        --coords ${meta.candidate_file}.coords.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf '>%s\\nACGT\\n' '${meta.candidate}' > ${meta.candidate_file}.fasta
    printf 'name\\tlength\\tlsc\\tir\\tssc\\tirb_start\\tirb_end\\tira_start\\tira_end\\tir_source\\n%s\\t4\\t2\\t1\\t0\\t2\\t2\\t4\\t4\\tsequence\\n' '${meta.candidate}' > ${meta.candidate_file}.coords.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
