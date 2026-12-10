// nanoq: read statistics (reads, bases, N50, mean quality), before and
// after filtering (QC-02). `stage` names the read set (raw, filtered) and
// the output file, published in <outdir>/<sample>/qc/.
//
// The command line is built by nanoq_stats_command(), shared by script:
// and stub:.

def nanoq_stats_command(meta, reads, stage) {
    "nanoq -i ${reads} -s -vv > ${meta.id}.${stage}.nanoq.txt"
}

process NANOQ_STATS {
    tag "${meta.id}:${stage}"
    label 'process_single'

    conda "${moduleDir}/envs/nanoq_stats.yml"
    container 'quay.io/biocontainers/nanoq:0.10.0--hc1c3326_4'
    ext command: { nanoq_stats_command(meta, reads, stage) }

    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(reads), val(stage)

    output:
    tuple val(meta), path("${meta.id}.${stage}.nanoq.txt"), emit: stats
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'nanoq' "\$(nanoq --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'Number of reads:      1\\nNumber of bases:      4\\n' > ${meta.id}.${stage}.nanoq.txt
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'nanoq' 'n/a' > versions.tsv
    """
}
