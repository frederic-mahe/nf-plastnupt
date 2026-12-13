// Cut the uncovered ends of the NUPT_like reads (NPT-03):
// bin/extract_flanks.py.

process EXTRACT_FLANKS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/extract_flanks.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(reads), path(classes)

    output:
    tuple val(meta), path("${meta.id}.flanks.fasta"), emit: flanks
    path 'versions.tsv', emit: versions

    script:
    """
    extract_flanks.py --reads ${reads} --classes ${classes} \\
        --min-flank ${params.nupt_min_flank} --out ${meta.id}.flanks.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf '>r1:left\\nACGT\\n' > ${meta.id}.flanks.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
