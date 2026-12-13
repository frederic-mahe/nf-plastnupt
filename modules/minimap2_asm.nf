// minimap2 between assembled sequences: a sequence against itself
// (LAY-03, POL-03: `-c --cs -x asm5`, no -X, which would drop the self
// hits) or candidates against the bait plastomes (ASM-02: `-c -x asm20`).
// `options` carries the preset and tags, `label` names the use and the
// output file. The PAF is sorted (RPR-04).
//
// Target and query are staged apart, so one file can be both. The
// command line is built by minimap2_asm_command(), shared by script: and
// stub:.
def minimap2_asm_command(meta, target, query, options, label, cpus) {
    def queries = [query].flatten().join(' ')
    "minimap2 ${options} -t ${cpus} ${target} ${queries} | LC_ALL=C sort -k1,1 -k6,6 -k8,8n -k3,3n > ${meta.id}.${label}.paf"
}

process MINIMAP2_ASM {
    tag "${meta.candidate ? meta.id + ':' + meta.candidate : meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/minimap2_asm.yml"
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    ext command: { minimap2_asm_command(meta, target, query, options, label, task.cpus) }

    input:
    tuple val(meta), path(target, stageAs: 'target/*'), path(query, stageAs: 'query/*')
    val options
    val label

    output:
    tuple val(meta), path("${meta.id}.${label}.paf"), emit: paf
    path 'versions.tsv', emit: versions

    script:
    """
    set -o pipefail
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
