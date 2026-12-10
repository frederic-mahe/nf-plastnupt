// Select one candidate plastome per sample (ASM-02, D06):
// bin/select_plastome.py. The candidate table is built here from the
// coordinates of each candidate (find_inverted_repeat.py): its assembler is
// the name's prefix, its layout tripartite or irless.

process SELECT_PLASTOME {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/select_plastome.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/assembly" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.candidates.tsv') ? name : null }

    input:
    tuple val(meta), path(fastas, stageAs: 'candidates/*'), path(coords, stageAs: 'coords/*'), path(paf)

    output:
    tuple val(meta), path("${meta.id}.draft.fasta"), path("${meta.id}.candidates.tsv"), emit: draft
    tuple val(meta), path("${meta.id}.draft.coords.tsv"), emit: coords
    path 'versions.tsv', emit: versions

    script:
    """
    printf 'name\\tassembler\\tlayout\\tlength\\n' > pool.tsv
    for c in coords/* ; do
        awk -F'\\t' 'NR == 2 { split(\$1, a, ":") ; print \$1 "\\t" a[1] "\\t" (\$10 == "none" ? "irless" : "tripartite") "\\t" \$2 }' "\$c" >> pool.tsv
    done
    cat candidates/* > pool.fasta
    select_plastome.py --candidates pool.tsv --fasta pool.fasta --paf ${paf} \\
        --plastome-size ${params.plastome_size} \\
        --assemblers ${meta.assemblers.join(',')} \\
        --out selected.fasta --table ${meta.id}.candidates.tsv
    # The draft is named after the sample: a candidate name carries a
    # colon, which medaka reads as a region (ASM-02).
    sed '1s/^>.*/>${meta.id}/' selected.fasta > ${meta.id}.draft.fasta
    # The selected candidate's IR coordinates (LAY-03), for the draft's
    # isomers (D21).
    chosen=\$(awk -F'\\t' 'NR > 1 && \$7 == "yes" { print \$1 }' ${meta.id}.candidates.tsv)
    for c in coords/* ; do
        if awk -F'\\t' -v n="\$chosen" 'NR == 2 && \$1 == n { f = 1 } END { exit !f }' "\$c" ; then
            cp "\$c" ${meta.id}.draft.coords.tsv
        fi
    done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    cat candidates/* | sed '1s/^>.*/>${meta.id}/' > ${meta.id}.draft.fasta
    set -- coords/*
    cp "\$1" ${meta.id}.draft.coords.tsv
    printf 'name\\tassembler\\tlayout\\tlength\\tbait\\tbait_coverage\\tselected\\nflye:component_1\\tflye\\ttripartite\\t4\\t\\t0.0000\\tyes\\n' > ${meta.id}.candidates.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
