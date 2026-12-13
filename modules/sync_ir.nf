// Make the IR copies of the polished plastome identical (POL-03, D16):
// bin/sync_ir.py on the polished sequence and its self-alignment.

process SYNC_IR {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/sync_ir.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/polish" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.ir_sync.tsv') ? name : null }

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(paf)

    output:
    tuple val(meta), path("${meta.id}.synced.fasta"), path("${meta.id}.synced.coords.tsv"), path("${meta.id}.ir_sync.tsv"), emit: synced
    path 'versions.tsv', emit: versions

    script:
    """
    sync_ir.py --fasta ${fasta} --paf ${paf} \\
        --min-ir-length ${params.ir_min_length} \\
        --out ${meta.id}.synced.fasta --coords ${meta.id}.synced.coords.tsv \\
        --differences ${meta.id}.ir_sync.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    cp ${fasta} ${meta.id}.synced.fasta
    printf 'name\\tlength\\tlsc\\tir\\tssc\\tirb_start\\tirb_end\\tira_start\\tira_end\\tir_source\\npt\\t4\\t2\\t1\\t0\\t2\\t2\\t4\\t4\\tsequence\\n' > ${meta.id}.synced.coords.tsv
    printf 'position\\ttype\\tirb\\tira\\n' > ${meta.id}.ir_sync.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
