// Chloë on the final plastome (ANN-01, D05): GFF3, published in
// <outdir>/<sample>/annotation/chloe/. --no-transform: the plastome is
// already oriented (ORI), Chloë must keep its coordinates.
//
// Container only: Chloë has no conda package. The image is built from
// containers/chloe/ (pinned source, Manifest.toml, determinism patch) and
// pinned here by digest. Under the conda profile this step is skipped
// (ANN-04, D22). The command line is built by chloe_annotate_command(),
// shared by script: and stub:.

def chloe_annotate_command(fasta) {
    "chloe annotate --no-transform -o . ${fasta}"
}

process CHLOE_ANNOTATE {
    tag "${meta.id}"
    label 'process_single'

    container 'ghcr.io/frederic-mahe/nf-plastnupt/chloe:0.1.18-1@sha256:5a294b22fdd54a58e8448a030b842260db818bddbf549558acd2c21097373b01'
    ext command: { chloe_annotate_command(fasta) }

    publishDir { "${params.outdir}/${meta.id}/annotation/chloe" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.chloe.gff"), emit: gff
    path 'versions.tsv', emit: versions

    // Chloë names its output after the FASTA file's stem:
    // <sample>.plastome.fa -> <sample>.plastome.chloe.gff.
    script:
    """
    ${task.ext.command}
    mv ${meta.id}.plastome.chloe.gff ${meta.id}.chloe.gff
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'chloe' '0.1.18 (nf-plastnupt image chloe:0.1.18-1)' > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '##gff-version 3\\n%s\\t.\\tgene\\t1\\t4\\t.\\t+\\t.\\tID=g1;gene=psbA;name=psbA\\n' '${meta.id}' > ${meta.id}.chloe.gff
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'chloe' 'n/a' > versions.tsv
    """
}
