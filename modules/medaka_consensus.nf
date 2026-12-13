// Medaka: polish a draft with the selected long reads.
//
// Medaka 2 picks its model from the read headers (samtools fastq -T '*').
// Kept in its own environment: its pins clash with the rest (ENV-02).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// medaka_consensus_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def medaka_consensus_command(meta, draft, reads, cpus) {
    "medaka_consensus -i ${reads} -d ${draft} -o medaka_out -t ${cpus}"
}

process MEDAKA_CONSENSUS {
    tag "${meta.id}"
    label 'polisher'

    conda "${moduleDir}/envs/medaka_consensus.yml"
    container 'quay.io/biocontainers/medaka:2.2.2--py312h3050eb1_0'
    ext command: { medaka_consensus_command(meta, draft, reads, task.cpus) }

    input:
    tuple val(meta), path(draft), path(reads)

    output:
    tuple val(meta), path("${meta.id}.medaka.fasta"), emit: polished
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    cp medaka_out/consensus.fasta ${meta.id}.medaka.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'medaka' "\$(medaka --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '>%s\\nACGT\\n' '${meta.id}.medaka' > ${meta.id}.medaka.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'medaka' 'n/a' > versions.tsv
    """
}
