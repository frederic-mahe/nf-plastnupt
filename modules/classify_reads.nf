// Classify reads against the doubled plastome (CLS-02..CLS-04):
// bin/classify_reads.py. `stage` is draft (polishing reads; table in
// polish/) or final (published in reads/).

process CLASSIFY_READS {
    tag "${meta.id}:${stage}"
    label 'process_single'

    conda "${moduleDir}/envs/classify_reads.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/${stage == 'draft' ? 'polish' : 'reads'}" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.tsv') && name != 'versions.tsv' ? name : null }

    input:
    tuple val(meta), path(paf), path(stats)
    val stage

    output:
    tuple val(meta), path("${meta.id}.${stage == 'draft' ? 'draft_' : ''}read_classes.tsv"), path("${meta.id}.${stage}.plastid_ids.txt"), emit: classes
    path "${meta.id}.${stage == 'draft' ? 'draft_' : ''}read_class_counts.tsv", emit: counts
    path 'versions.tsv', emit: versions

    script:
    """
    classify_reads.py --paf ${paf} \\
        --min-identity ${meta.plastid_min_identity} \\
        --min-aligned-fraction ${params.plastid_min_aligned_fraction} \\
        --nupt-min-flank ${params.nupt_min_flank} \\
        --nupt-min-plastid ${params.nupt_min_plastid} \\
        --reads-in \$(sed -nE 's/^Number of reads:[[:space:]]+([0-9]+).*/\\1/p' ${stats} | awk '{ n += \$1 } END { print n + 0 }') \\
        --table ${meta.id}.${stage == 'draft' ? 'draft_' : ''}read_classes.tsv \\
        --plastid-ids ${meta.id}.${stage}.plastid_ids.txt \\
        --counts ${meta.id}.${stage == 'draft' ? 'draft_' : ''}read_class_counts.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf 'read\\tlength\\tcovered_bp\\tcovered_fraction\\tmatches\\tidentity\\tleft_uncovered\\tright_uncovered\\tclass\\n' > ${meta.id}.${stage == 'draft' ? 'draft_' : ''}read_classes.tsv
    printf 'r1\\n' > ${meta.id}.${stage}.plastid_ids.txt
    printf 'class\\treads\\n' > ${meta.id}.${stage == 'draft' ? 'draft_' : ''}read_class_counts.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
