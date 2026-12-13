// The two IR/SSC isomers of the final plastome, doubled (ISO-01):
// bin/make_isomers.py; empty for an IR-less plastome.

process MAKE_ISOMERS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/make_isomers.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(fasta), path(layout)

    output:
    tuple val(meta), path("${meta.id}.isomers.fasta"), emit: isomers
    path 'versions.tsv', emit: versions

    script:
    """
    make_isomers.py --fasta ${fasta} --layout ${layout} --out ${meta.id}.isomers.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf '>A\\nACGTACGT\\n>B\\nACGTACGT\\n' > ${meta.id}.isomers.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
