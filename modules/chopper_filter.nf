// chopper: drop reads below a mean quality or a length (QC-01).
//
// No maximum length: long reads carry the NUMT flanks (Magnan proposal
// §4.0). One thread: with several, chopper writes the same reads in an
// order that changes from run to run (seed audit, DECISIONS.md D03), and
// read order reaches the subsampling and the assemblers. The output is
// gzipped without a time stamp, so it is byte-identical across runs. The
// command line is built by
// chopper_filter_command(), shared by script: and stub: (RPR-02 and the
// QC tests read it in .command.sh).

def chopper_filter_command(meta, reads) {
    "chopper -q ${params.min_read_quality} -l ${params.min_read_length} -t 1 -i ${reads} | gzip -n > ${meta.id}.filtered.fastq.gz"
}

process CHOPPER_FILTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/chopper_filter.yml"
    container 'quay.io/biocontainers/chopper:0.15.0--h7f49ad2_0'
    ext command: { chopper_filter_command(meta, reads) }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.filtered.fastq.gz"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'chopper' "\$(chopper --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.filtered.fastq.gz
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'chopper' 'n/a' > versions.tsv
    """
}
