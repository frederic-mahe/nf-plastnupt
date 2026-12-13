// The GenBank file of the final plastome, from Chloë's GFF3
// (ANN-03, D23): bin/gff_to_genbank.py, published beside the plastome as
// <outdir>/<sample>/<sample>.plastome.gbk. `date` is the run's start date
// (UTC, DD-MMM-YYYY), GenBank's LOCUS date.

process GFF_TO_GENBANK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/gff_to_genbank.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(gff)
    val date

    output:
    tuple val(meta), path("${meta.id}.plastome.gbk"), emit: genbank
    path 'versions.tsv', emit: versions

    script:
    """
    gff_to_genbank.py --fasta ${fasta} --gff ${gff} --date ${date} --out ${meta.id}.plastome.gbk
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: gff_to_genbank.py --fasta ${fasta} --gff ${gff} --date ${date} --out ${meta.id}.plastome.gbk
    printf 'LOCUS       %s\\n//\\n' '${meta.id}' > ${meta.id}.plastome.gbk
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
