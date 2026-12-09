// minimap2: map reads to a draft (PAF), sorted.
//
// Preset from the platform entry (mapping_preset). The PAF is sorted
// (LC_ALL=C, by read, target, position) because minimap2's record order
// depends on the thread count (RPR-04). `label` names the use (select,
// racon1, racon2) so the outputs of the aliased calls do not collide.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// minimap2_align_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def minimap2_align_command(meta, draft, reads, label, cpus) {
    def files = [reads].flatten().join(' ')
    "minimap2 -x ${meta.mapping_preset} -c --secondary=no -t ${cpus} ${draft} ${files} | LC_ALL=C sort -k1,1 -k6,6 -k8,8n -k3,3n > ${meta.id}.${label}.paf"
}

process MINIMAP2_ALIGN {
    tag "${meta.id}:${label}"
    label 'mapper'

    conda "${moduleDir}/envs/minimap2_align.yml"
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    ext command: { minimap2_align_command(meta, draft, reads, label, task.cpus) }

    input:
    tuple val(meta), path(draft), path(reads)
    val label

    output:
    tuple val(meta), path("${meta.id}.${label}.paf"), emit: paf
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'minimap2' "\$(minimap2 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.${label}.paf
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'minimap2' 'n/a' > versions.tsv
    """
}
