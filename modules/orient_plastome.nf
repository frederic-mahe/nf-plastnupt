// Standard orientation and the final layout table (ORI-02..ORI-05,
// LAY-06): bin/orient_plastome.py. The IR source (LAY-06) is read here:
// none when the IR was not found after polishing, graph when the selected
// candidate came from a tripartite graph component, sequence otherwise.

process ORIENT_PLASTOME {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/orient_plastome.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/layout" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.layout.tsv') ? name : null }

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(coords), path(differences), path(hits), path(selection), path(layouts, stageAs: 'layouts/*')

    output:
    tuple val(meta), path("${meta.id}.oriented.fasta"), path("${meta.id}.layout.tsv"), emit: plastome
    path 'versions.tsv', emit: versions

    script:
    // An IR-less plastome skipped the IR step (POL-03): no coordinates,
    // no differences.
    def irless = !coords
    def coords_arg = irless ? '' : "--coords ${coords}"
    def differences_arg = differences ? "--differences ${differences}" : ''
    """
    chosen=\$(awk -F'\\t' '\$7 == "yes" { print \$1 }' ${selection})
    shape=\$(awk -F'\\t' -v c="\$chosen" '\$1 == c { print \$3 }' ${layouts ? 'layouts/*' : '/dev/null'})
    source=sequence
    if ${irless} || awk -F'\\t' 'NR == 2 && \$10 == "none" { found = 1 } END { exit !found }' ${coords} ; then
        source=none
    elif [ "\$shape" = tripartite ] ; then
        source=graph
    fi
    orient_plastome.py --fasta ${fasta} ${coords_arg} --hits ${hits} \\
        --sample ${meta.id} --ir-source "\$source" \\
        ${differences_arg} \\
        --out ${meta.id}.oriented.fasta --layout ${meta.id}.layout.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    printf '>%s length=4 layout=LSC:2,IRb:1,SSC:0,IRa:1 topology=circular strand=psbA ssc=ycf1\\nACGT\\n' '${meta.id}' > ${meta.id}.oriented.fasta
    printf 'sample\\tlength\\tlsc\\tir\\tssc\\tjlb\\tjsb\\tjsa\\tjla\\tir_source\\tir_differences\\tstrand\\tssc_marker\\n%s\\t4\\t2\\t1\\t0\\t3\\t4\\t4\\t1\\tgraph\\t0\\tpsbA\\tycf1\\n' '${meta.id}' > ${meta.id}.layout.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
