// Racon: one polishing round (draft + reads + their PAF).
//
// Called twice (two rounds, PLT-01 pacbio_clr); `round` keeps the two
// rounds' outputs apart.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// racon_polish_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def racon_polish_command(meta, draft, reads, paf, round, cpus) {
    "racon -t ${cpus} ${reads} ${paf} ${draft} > ${meta.id}.racon${round}.fasta"
}

process RACON_POLISH {
    tag "${meta.id}:${round}"
    label 'polisher'

    conda "${moduleDir}/envs/racon_polish.yml"
    container 'quay.io/biocontainers/racon:1.5.0--h077b44d_8'
    ext command: { racon_polish_command(meta, draft, reads, paf, round, task.cpus) }

    input:
    tuple val(meta), path(draft), path(reads), path(paf)
    val round

    output:
    tuple val(meta), path("${meta.id}.racon${round}.fasta"), emit: polished
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'racon' "\$(racon --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '>%s\\nACGT\\n' '${meta.id}.racon${round}' > ${meta.id}.racon${round}.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'racon' 'n/a' > versions.tsv
    """
}
