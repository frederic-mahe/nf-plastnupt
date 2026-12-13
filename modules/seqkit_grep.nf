// seqkit grep: extract the reads whose IDs are listed (POL-01: the
// polishing reads; the recruited reads, RCR-02). `label` names the read
// set (recruited, plastid). One read file in: the long-read path has one
// per sample.
//
// Output order is the input file's order. Gzipped output, without a time
// stamp. The command line is built by seqkit_grep_command(), shared by
// script: and stub:. Adapted from nf-mitonumt's module (several files,
// numbered outputs).

def seqkit_grep_command(meta, reads, ids, label, cpus) {
    "seqkit grep -j ${cpus} -f ${ids} ${reads} | gzip -n > ${meta.id}.${label}.fastq.gz"
}

process SEQKIT_GREP {
    tag "${meta.id}:${label}"
    label 'process_low'

    conda "${moduleDir}/envs/seqkit_grep.yml"
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    ext command: { seqkit_grep_command(meta, reads, ids, label, task.cpus) }

    input:
    tuple val(meta), path(reads, stageAs: 'in/*'), path(ids)
    val label

    output:
    tuple val(meta), path("${meta.id}.${label}.fastq.gz"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    """
    set -o pipefail
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' "\$(seqkit version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.${label}.fastq.gz
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' 'n/a' > versions.tsv
    """
}
