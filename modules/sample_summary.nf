// One summary row per sample with a final plastome (RPT-01, D24):
// bin/sample_summary.py, published as <outdir>/<sample>/<sample>.summary.tsv.
// Every table but the plastome is optional (an empty list): the short path
// has none of the long path's tables, annotation may be skipped.
//
// Standard-library Python: it runs for real under -stub-run (STB-01
// exempt), on the stubs' tables.

process SAMPLE_SUMMARY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/sample_summary.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(plastome, stageAs: 'in/plastome/*'),
          path(layout, stageAs: 'in/layout/*'), path(nanoq, stageAs: 'in/nanoq/*'),
          path(classes, stageAs: 'in/classes/*'), path(depth, stageAs: 'in/depth/*'),
          path(junctions, stageAs: 'in/junctions/*'),
          path(candidates, stageAs: 'in/candidates/*'), path(isomers, stageAs: 'in/isomers/*'),
          path(gff, stageAs: 'in/gff/*'), path(trnascan, stageAs: 'in/trnascan/*')

    output:
    tuple val(meta), path("${meta.id}.summary.tsv"), emit: summary
    path 'versions.tsv', emit: versions

    script:
    """
    sample_summary.py --sample ${meta.id} --platform ${meta.platform} --plastome ${plastome} \\
        ${layout ? "--layout ${layout}" : ''} ${nanoq ? "--nanoq ${nanoq}" : ''} \\
        ${classes ? "--classes ${classes}" : ''} ${depth ? "--depth ${depth}" : ''} ${junctions ? "--junctions ${junctions}" : ''} \\
        ${candidates ? "--candidates ${candidates}" : ''} ${isomers ? "--isomers ${isomers}" : ''} \\
        ${gff ? "--gff ${gff}" : ''} ${trnascan ? "--trnascan ${trnascan}" : ''} \\
        --out ${meta.id}.summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    sample_summary.py --sample ${meta.id} --platform ${meta.platform} --plastome ${plastome} \\
        ${layout ? "--layout ${layout}" : ''} ${nanoq ? "--nanoq ${nanoq}" : ''} \\
        ${classes ? "--classes ${classes}" : ''} ${depth ? "--depth ${depth}" : ''} ${junctions ? "--junctions ${junctions}" : ''} \\
        ${candidates ? "--candidates ${candidates}" : ''} ${isomers ? "--isomers ${isomers}" : ''} \\
        ${gff ? "--gff ${gff}" : ''} ${trnascan ? "--trnascan ${trnascan}" : ''} \\
        --out ${meta.id}.summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
