// seqkit seq: drop reads shorter than --min_read_length (QC-04), for
// platforms whose preprocess.filter is `length` (PacBio CLR).
//
// No quality cut-off: CLR reads from the SRA often carry no base qualities
// (every quality character `!`; Magnan proposal §11.2: "length filter
// only"). No maximum length (§4.0). One thread, so the read order is the
// input's. Gzipped without a time stamp. The command line is built by
// seqkit_length_filter_command(), shared by script: and stub:.

def seqkit_length_filter_command(meta, reads) {
    "seqkit seq -j 1 -m ${params.min_read_length} ${reads} | gzip -n > ${meta.id}.filtered.fastq.gz"
}

process SEQKIT_LENGTH_FILTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/seqkit_length_filter.yml"
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'
    ext command: { seqkit_length_filter_command(meta, reads) }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.filtered.fastq.gz"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' "\$(seqkit version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.filtered.fastq.gz
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' 'n/a' > versions.tsv
    """
}
