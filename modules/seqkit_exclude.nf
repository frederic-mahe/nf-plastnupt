// seqkit grep -v: the reads whose IDs are not listed (NPT-03: the
// filtered reads not classified plastid, mapped to the NUPT flanks).
// Gzipped output without a time stamp. The command line is built by
// seqkit_exclude_command(), shared by script: and stub:.
def seqkit_exclude_command(meta, reads, ids, cpus) {
    "seqkit grep -v -j ${cpus} -f ${ids} ${reads} | gzip -n > ${meta.id}.not_plastid.fastq.gz"
}

process SEQKIT_EXCLUDE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/envs/seqkit_exclude.yml"
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    ext command: { seqkit_exclude_command(meta, reads, ids, task.cpus) }

    input:
    tuple val(meta), path(reads, stageAs: 'in/*'), path(ids)

    output:
    tuple val(meta), path("${meta.id}.not_plastid.fastq.gz"), emit: reads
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
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.not_plastid.fastq.gz
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' 'n/a' > versions.tsv
    """
}
