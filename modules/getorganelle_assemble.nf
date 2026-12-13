// GetOrganelle on an Illumina sample's reads (SRP-03, D25), and its
// result: the candidate plastome or the partial result (SRP-06, SRP-07,
// bin/getorganelle_candidate.py), its graph, paths and log (published in
// <outdir>/<sample>/assembly/), and the reads it recruited, which polish
// the candidate (SRP-08, D26).
//
// db is the --getorganelle_db directory, staged and exported as
// GETORG_PATH (SRP-04). The command line is built by getorganelle_command(),
// shared by script: and stub: (RPR-02 reads it in .command.sh).

def getorganelle_command(meta, reads, cpus) {
    def files = [reads].flatten()
    def input = files.size() == 2 ? "-1 ${files[0]} -2 ${files[1]}" : "-u ${files[0]}"
    "GETORG_PATH=\"\$PWD/getorganelle_db\" get_organelle_from_reads.py ${input} -o getorganelle_out" +
        " -F embplant_pt -R 15 -k 21,45,65,85,105 -t ${cpus}" +
        " --reduce-reads-for-coverage ${params.getorganelle_coverage} --random-seed ${params.seed}"
}

// The candidate or the partial result (SRP-06, SRP-07).
def getorganelle_candidate_command(meta) {
    "getorganelle_candidate.py --dir getorganelle_out --min-length ${params.plastome_min_length}" +
        " --max-length ${params.plastome_max_length}" +
        " --candidate ${meta.id}.getorganelle.candidate.fasta --partial ${meta.id}.partial.fasta"
}

// The reads GetOrganelle recruited (its extended_*.fq): the two mates
// when the input is paired, else one file.
def getorganelle_reads_command(meta, reads) {
    def prefix = "${meta.id}.getorganelle_reads"
    [reads].flatten().size() == 2
        ? "gzip -nc getorganelle_out/extended_1_paired.fq > ${prefix}_1.fastq.gz && gzip -nc getorganelle_out/extended_2_paired.fq > ${prefix}_2.fastq.gz"
        : "cat getorganelle_out/extended_*.fq | gzip -n > ${prefix}_1.fastq.gz"
}

process GETORGANELLE_ASSEMBLE {
    tag "${meta.id}"
    label 'assembler'

    conda "${moduleDir}/envs/getorganelle_assemble.yml"
    container 'quay.io/biocontainers/getorganelle:1.7.7.1--pyhdfd78af_0'
    ext command: { getorganelle_command(meta, reads, task.cpus) },
        candidate: { getorganelle_candidate_command(meta) },
        recruited: { getorganelle_reads_command(meta, reads) }

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name ->
                   name.endsWith('.partial.fasta') ? "partial/${name}"
                   : name ==~ /.*\.getorganelle\.(gfa|fasta|log\.txt)/ ? "assembly/${name}"
                   : null
               }

    input:
    tuple val(meta), path(reads)
    path db, stageAs: 'getorganelle_db'

    output:
    tuple val(meta), path("${meta.id}.getorganelle.candidate.fasta"), emit: candidate, optional: true
    tuple val(meta), path("${meta.id}.partial.fasta"), emit: partial, optional: true
    tuple val(meta), path("${meta.id}.getorganelle_reads_*.fastq.gz"), emit: recruited
    tuple val(meta), path("${meta.id}.getorganelle.gfa"), path("${meta.id}.getorganelle.fasta"), path("${meta.id}.getorganelle.log.txt"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    ${task.ext.candidate}
    ${task.ext.recruited}
    cat getorganelle_out/*.path_sequence.fasta > ${meta.id}.getorganelle.fasta 2> /dev/null || true
    cat getorganelle_out/*.selected_graph.gfa > ${meta.id}.getorganelle.gfa 2> /dev/null || true
    cp getorganelle_out/get_org.log.txt ${meta.id}.getorganelle.log.txt
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' "\$(get_organelle_from_reads.py --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def mates = [reads].flatten().size()
    """
    # stub of: ${task.ext.command}
    # stub of: ${task.ext.candidate}
    # stub of: ${task.ext.recruited}
    printf '>getorganelle:graph1.1\\nACGT\\n' > ${meta.id}.getorganelle.candidate.fasta
    for i in \$(seq 1 ${mates}) ; do
        printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.getorganelle_reads_\$i.fastq.gz
    done
    printf 'S\\t1\\tACGT\\n' > ${meta.id}.getorganelle.gfa
    printf '>getorganelle:graph1.1\\nACGT\\n' > ${meta.id}.getorganelle.fasta
    printf 'stub\\n' > ${meta.id}.getorganelle.log.txt
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' 'n/a' > versions.tsv
    """
}
