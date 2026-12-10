// Recruit the reads whose bait hits pass the cut-offs (RCR-02):
// bin/filter_bait_hits.py on the sorted bait PAF. The reads-in count comes
// from the nanoq statistics of the filtered reads (QC-03).

process FILTER_BAIT_HITS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/filter_bait_hits.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(paf), path(stats)

    output:
    tuple val(meta), path("${meta.id}.recruited.txt"), emit: ids
    path "${meta.id}.recruitment.tsv", emit: counts
    path 'versions.tsv', emit: versions

    script:
    """
    filter_bait_hits.py --paf ${paf} --ids ${meta.id}.recruited.txt \\
        --counts ${meta.id}.recruitment.tsv --reads-in \$(sed -nE 's/^Number of reads:[[:space:]]+([0-9]+).*/\\1/p' ${stats} | head -n 1) \\
        --min-aligned-fraction ${params.bait_min_aligned_fraction} \\
        --min-identity ${params.bait_min_identity}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf 'r1\\n' > ${meta.id}.recruited.txt
    printf 'reads_in\\treads_hit\\treads_kept\\n1\\t1\\t1\\n' > ${meta.id}.recruitment.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
