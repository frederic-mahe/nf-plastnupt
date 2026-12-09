// GetOrganelle: assemble one sample's short reads (embplant_pt).
//
// Adapted from nf-mitonumt's module (its commit 689fcbf): the plant
// plastid database (-F embplant_pt), one assembly per sample, no recruited
// reads output, GetOrganelle's default database location (its setup:
// `get_organelle_config.py -a embplant_pt`; a database option comes with
// the Illumina path, M3). Seeded with --random-seed (RPR-02).
//
// M0: the script: block is a draft that no test runs yet; it is exercised
// for real from M3. The M0 suite runs the stub:, which records the same
// command line, built by getorganelle_command(), so the two cannot drift
// (RPR-02 reads it in .command.sh).
def getorganelle_command(meta, reads, cpus) {
    def files = [reads].flatten()
    def input = files.size() == 2 ? "-1 ${files[0]} -2 ${files[1]}" : "-u ${files[0]}"
    "get_organelle_from_reads.py ${input} -o getorganelle_out -F embplant_pt -t ${cpus} --random-seed ${params.seed}"
}

process GETORGANELLE_ASSEMBLE {
    tag "${meta.id}"
    label 'assembler'

    conda "${moduleDir}/envs/getorganelle_assemble.yml"
    container 'quay.io/biocontainers/getorganelle:1.7.7.1--pyhdfd78af_0'
    ext command: { getorganelle_command(meta, reads, task.cpus) }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.getorganelle.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    cat getorganelle_out/*.path_sequence.fasta > ${meta.id}.getorganelle.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' "\$(get_organelle_from_reads.py --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '>%s\\nACGT\\n' '${meta.id}.getorganelle' > ${meta.id}.getorganelle.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' 'n/a' > versions.tsv
    """
}
