// bwa-mem2: align short reads to a draft, every mate on its own (-a).
//
// Polypolish wants all alignments of each mate, in one SAM per mate.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// bwamem2_align_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def bwamem2_align_command(meta, draft, reads, cpus) {
    def files = [reads].flatten()
    def mates = (1..files.size()).collect { i -> "bwa-mem2 mem -t ${cpus} -a ${draft} ${files[i - 1]} > ${meta.id}_${i}.sam" }
    "bwa-mem2 index ${draft} && " + mates.join(' && ')
}

process BWAMEM2_ALIGN {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/bwamem2_align.yml"
    container 'quay.io/biocontainers/bwa-mem2:2.3--he70b90d_0'
    ext command: { bwamem2_align_command(meta, draft, reads, task.cpus) }

    input:
    tuple val(meta), path(draft), path(reads)

    output:
    tuple val(meta), path("${meta.id}_*.sam"), emit: sam
    path 'versions.tsv', emit: versions

    script:
    def files = [reads].flatten()
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'bwa-mem2' "\$(bwa-mem2 version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def files = [reads].flatten()
    """
    # stub of: ${task.ext.command}
    for i in \$(seq 1 ${files.size()}) ; do touch ${meta.id}_\${i}.sam ; done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'bwa-mem2' 'n/a' > versions.tsv
    """
}
