// DIAMOND blastx of the plastome against the marker proteins (ORI-01):
// psbA, ycf1, ndhF of the bait records (assets/baits/markers.faa). DIAMOND
// reads the FASTA as its database. --max-target-seqs 0 keeps a hit for
// every marker. Standard 12-column table, sorted (LC_ALL=C, whole line):
// DIAMOND's record order depends on the thread count (RPR-04).
//
// Adapted from nf-mitonumt's diamond_blastx module. The command line is
// built by diamond_markers_command(), shared by script: and stub:.
def diamond_markers_command(meta, query, markers, cpus) {
    "diamond blastx -d ${markers} -q ${query} --max-target-seqs 0 --threads ${cpus} --outfmt 6 | LC_ALL=C sort > ${meta.id}.markers.tsv"
}

process DIAMOND_MARKERS {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/diamond_markers.yml"
    container 'quay.io/biocontainers/diamond:2.2.9--he361c42_0'
    ext command: { diamond_markers_command(meta, query, markers, task.cpus) }

    input:
    tuple val(meta), path(query, stageAs: 'input/*')
    path markers

    output:
    tuple val(meta), path("${meta.id}.markers.tsv"), emit: hits
    path 'versions.tsv', emit: versions

    script:
    """
    set -o pipefail
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'diamond' "\$(diamond version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.markers.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'diamond' 'n/a' > versions.tsv
    """
}
