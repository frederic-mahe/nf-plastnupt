// Depth of each NUPT flank in the non-plastid reads (NPT-03, D10):
// bin/flank_depth.py. Without a PAF (no flank to map to) the table has
// its header only.

process FLANK_DEPTH {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/flank_depth.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(flanks), path(paf)

    output:
    tuple val(meta), path("${meta.id}.flank_depths.tsv"), emit: depths
    path 'versions.tsv', emit: versions

    script:
    """
    flank_depth.py --flanks ${flanks} --paf ${paf ?: '/dev/null'} --out ${meta.id}.flank_depths.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf 'read\\tside\\tdepth\\n' > ${meta.id}.flank_depths.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
