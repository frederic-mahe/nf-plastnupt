// NUPT junction reads and candidate insertion ends (NPT-01, NPT-02,
// NPT-04): bin/nupt_junctions.py, published in nupt/.

process NUPT_JUNCTIONS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/nupt_junctions.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/nupt" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(classes), path(paf), path(layout), path(depths)

    output:
    tuple val(meta), path("${meta.id}.nupt_junctions.tsv"), path("${meta.id}.nupt_candidates.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    nupt_junctions.py --classes ${classes} --paf ${paf} --layout ${layout} \\
        --depths ${depths} --min-flank ${params.nupt_min_flank} \\
        --cluster-distance ${params.nupt_cluster_distance} \\
        --junctions ${meta.id}.nupt_junctions.tsv \\
        --candidates ${meta.id}.nupt_candidates.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf 'read\\tside\\tbreakpoint\\tstrand\\tflank_length\\tidentity\\tin_ir\\tir_position\\tflank_depth\\n' > ${meta.id}.nupt_junctions.tsv
    printf 'id\\tbreakpoint\\tstrand\\tside\\treads\\tflank_length\\tflank_depth\\tin_ir\\n' > ${meta.id}.nupt_candidates.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
