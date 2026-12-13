// tRNAscan-SE 2 in organellar mode (-O): the second opinion on the tRNAs
// Chloë calls (ANN-02). Published in <outdir>/<sample>/annotation/trnascan/.
//
// Adapted from nf-mitonumt's TRNASCAN_SE (its commit 09dc376): the input
// is the final plastome.
//
// The command line is built by trnascan_se_command(), shared by script:
// and stub:.

def trnascan_se_command(meta, fasta, cpus) {
    "tRNAscan-SE -O -q --thread ${cpus} -o ${meta.id}.trnascan.txt -f ${meta.id}.trnascan.ss ${fasta}"
}

process TRNASCAN_SE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/envs/trnascan_se.yml"
    container 'quay.io/biocontainers/trnascan-se:2.0.13--pl5321hab16a5f_0'
    ext command: { trnascan_se_command(meta, fasta, task.cpus) }

    publishDir { "${params.outdir}/${meta.id}/annotation/trnascan" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.trnascan.txt"), path("${meta.id}.trnascan.ss"), emit: trnas
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'trnascan-se' "\$(tRNAscan-SE -h 2>&1 | grep -m 1 -o 'tRNAscan-SE [0-9.]*' || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.trnascan.txt ${meta.id}.trnascan.ss
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'trnascan-se' 'n/a' > versions.tsv
    """
}
