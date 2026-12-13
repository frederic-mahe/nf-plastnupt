// Gather every task's versions.tsv into pipeline_info/software_versions.yml
// (PRV-01), with the pipeline and Nextflow versions.
//
// Standard-library Python and no external tool: exempt from the stub
// requirement (STB-01), so it runs for real under -stub-run and the stub
// run checks a real file.

process COLLECT_VERSIONS {
    tag 'versions'
    label 'process_single'

    conda "${moduleDir}/envs/collect_versions.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir "${params.outdir}/pipeline_info", mode: params.publish_mode, overwrite: true

    input:
    // Every fragment is named versions.tsv: stageAs numbers them apart.
    path fragments, stageAs: 'versions_*.tsv'

    output:
    path 'software_versions.yml', emit: yml

    script:
    """
    collect_versions.py \\
        --workflow '${workflow.manifest.name}=${workflow.manifest.version}' \\
        --workflow 'nextflow=${workflow.nextflow.version}' \\
        ${fragments} > software_versions.yml
    """
}
