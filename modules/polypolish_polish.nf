// Polypolish: polish a draft with all-alignment short-read SAMs.
//
// Paired: insert-size filter first (polypolish filter), then polish.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// polypolish_polish_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def polypolish_polish_command(meta, draft, sams) {
    def files = [sams].flatten().sort { it.name }
    files.size() == 2
        ? "polypolish filter --in1 ${files[0]} --in2 ${files[1]} --out1 filtered_1.sam --out2 filtered_2.sam && polypolish polish ${draft} filtered_1.sam filtered_2.sam > ${meta.id}.polypolish.fasta"
        : "polypolish polish ${draft} ${files[0]} > ${meta.id}.polypolish.fasta"
}

process POLYPOLISH_POLISH {
    tag "${meta.id}"
    label 'polisher'

    conda "${moduleDir}/envs/polypolish_polish.yml"
    container 'quay.io/biocontainers/polypolish:0.7.1--hec9b1f2_0'
    ext command: { polypolish_polish_command(meta, draft, sams) }

    input:
    tuple val(meta), path(draft), path(reads), path(sams)

    output:
    tuple val(meta), path("${meta.id}.polypolish.fasta"), emit: polished
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'polypolish' "\$(polypolish --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '>%s\\nACGT\\n' '${meta.id}.polypolish' > ${meta.id}.polypolish.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'polypolish' 'n/a' > versions.tsv
    """
}
