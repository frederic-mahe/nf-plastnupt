// Publish the final sequence as <outdir>/<sample>/<sample>.plastome.fa
// (OUT-02).
//
// Adapted from nf-mitonumt's FINALIZE_MITOGENOME (its commit 689fcbf).
// Its own step because the final sequence comes from a different process
// depending on the polisher and on short-read polishing; this is the one
// place that names and publishes it. Orientation (ORI, M1) will precede
// it.
//
// No external tool, only `cp`: it runs the same under -stub-run (STB-01
// exempt); the stub: block is there so the stub-run checks see one.

process FINALIZE_PLASTOME {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/finalize_plastome.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(draft, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.id}.plastome.fa"), emit: plastome
    path 'versions.tsv', emit: versions

    script:
    """
    cp ${draft} ${meta.id}.plastome.fa
    : > versions.tsv
    """

    stub:
    """
    cp ${draft} ${meta.id}.plastome.fa
    : > versions.tsv
    """
}
