// The reads that can span an IR copy (ISO-01): the plastid reads of the
// final classification longer than the IR plus twice --iso_min_anchor.
// The IR length is read from the layout table (column ir; 'none' or 0 for
// an IR-less plastome, whose isomers are not mapped). Gzipped output
// without a time stamp. The command line is built by
// seqkit_isomer_reads_command(), shared by script: and stub:.
def seqkit_isomer_reads_command(meta, reads, ids, layout, cpus) {
    "ir=\$(awk -F'\\t' 'NR == 2 { print (\$4 ~ /^[0-9]+\$/ ? \$4 : 0) }' ${layout}) && seqkit grep -j ${cpus} -f ${ids} ${reads} | seqkit seq -j ${cpus} -m \$((ir + 2 * ${params.iso_min_anchor} + 1)) | gzip -n > ${meta.id}.isomer_reads.fastq.gz"
}

process SEQKIT_ISOMER_READS {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/envs/seqkit_isomer_reads.yml"
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    ext command: { seqkit_isomer_reads_command(meta, reads, ids, layout, task.cpus) }

    input:
    tuple val(meta), path(reads, stageAs: 'in/*'), path(ids), path(layout)

    output:
    tuple val(meta), path("${meta.id}.isomer_reads.fastq.gz"), emit: reads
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
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.isomer_reads.fastq.gz
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' 'n/a' > versions.tsv
    """
}
