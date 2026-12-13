// Write the draft twice, end to end (POL-04), so reads across the circle
// junction align over their whole length in the polishing-read selection.
//
// Standard-library Python (bin/double_sequence.py) and no external tool:
// exempt from the stub requirement (STB-01).

process DOUBLE_SEQUENCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/double_sequence.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.id}.x2.fasta"), emit: doubled
    path 'versions.tsv', emit: versions

    script:
    """
    double_sequence.py ${fasta} > ${meta.id}.x2.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
