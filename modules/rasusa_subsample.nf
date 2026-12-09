// rasusa: a seeded subsample of one read file to --target_coverage of
// --plastome_size (SUB-01: before assembly; SUB-03: the polishing reads).
// `label` names the use (assembly, polish) and the output file. Reads
// holding less than the target are all kept: rasusa says so on stderr.
//
// Adapted from nf-mitonumt's module (there --num reads, several files).
// The command line is built by rasusa_subsample_command(), shared by
// script: and stub: (RPR-02 reads it in .command.sh).
def rasusa_subsample_command(meta, reads, label) {
    "rasusa reads --coverage ${params.target_coverage} --genome-size ${params.plastome_size} --seed ${params.seed} -O g -o ${meta.id}.${label}.fastq.gz ${reads}"
}

process RASUSA_SUBSAMPLE {
    tag "${meta.id}:${label}"
    label 'process_single'

    conda "${moduleDir}/envs/rasusa_subsample.yml"
    container 'quay.io/biocontainers/rasusa:5.1.0--hfa8f182_0'
    ext command: { rasusa_subsample_command(meta, reads, label) }

    input:
    tuple val(meta), path(reads)
    val label

    output:
    tuple val(meta), path("${meta.id}.${label}.fastq.gz"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'rasusa' "\$(rasusa --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.${label}.fastq.gz
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'rasusa' 'n/a' > versions.tsv
    """
}
