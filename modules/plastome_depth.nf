// Depth of the final plastome (RPT-03, D24): bin/plastome_depth.py, from
// the final mapping (CLS-01) of the reads classified plastid (CLS-04).
// Not published: its mean, median and minimum go into the sample summary
// (RPT-01).
//
// Standard-library Python: it runs for real under -stub-run (STB-01
// exempt), on the stubs' tables.

process PLASTOME_DEPTH {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/plastome_depth.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(paf), path(classes), path(layout)

    output:
    tuple val(meta), path("${meta.id}.depth.tsv"), emit: depth
    path 'versions.tsv', emit: versions

    script:
    """
    plastome_depth.py --paf ${paf} --classes ${classes} --layout ${layout} --out ${meta.id}.depth.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    plastome_depth.py --paf ${paf} --classes ${classes} --layout ${layout} --out ${meta.id}.depth.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
