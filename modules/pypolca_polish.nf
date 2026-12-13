// pypolca: final short-read polish (--careful).
//
// pypolca runs its own aligner and variant caller inside its environment.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// pypolca_polish_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def pypolca_polish_command(meta, draft, reads, cpus) {
    def files = [reads].flatten()
    def input = files.size() == 2 ? "-1 ${files[0]} -2 ${files[1]}" : "-1 ${files[0]}"
    "pypolca run -a ${draft} ${input} -t ${cpus} -o pypolca_out --careful"
}

process PYPOLCA_POLISH {
    tag "${meta.id}"
    label 'polisher'

    conda "${moduleDir}/envs/pypolca_polish.yml"
    container 'quay.io/biocontainers/pypolca:0.5.0--pyhdfd78af_0'
    ext command: { pypolca_polish_command(meta, draft, reads, task.cpus) }

    input:
    tuple val(meta), path(draft), path(reads)

    output:
    tuple val(meta), path("${meta.id}.pypolca.fasta"), emit: polished
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    cp pypolca_out/pypolca_corrected.fasta ${meta.id}.pypolca.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'pypolca' "\$(pypolca --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '>%s\\nACGT\\n' '${meta.id}.pypolca' > ${meta.id}.pypolca.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'pypolca' 'n/a' > versions.tsv
    """
}
