// Flye: assemble one sample's long reads.
//
// Adapted from nf-mitonumt's module (its commit 689fcbf): one assembly
// per sample (no subsets), --genome-size from --plastome_size (PRM-07).
// Read type from the platform entry (read_type_args.flye); --deterministic
// unless --flye_deterministic false (RPR-03).
//
// M0: the script: block is a draft that no test runs yet; it is exercised
// for real from M1. The M0 suite runs the stub:, which records the same
// command line, built by flye_command(), so the two cannot drift (RPR-02
// reads it in .command.sh).
def flye_command(meta, reads, cpus) {
    def mode = meta.read_type_args.flye ?: '--nano-hq'
    def deterministic = "${params.flye_deterministic}" == 'true' ? ' --deterministic' : ''
    "flye ${mode} ${reads} --genome-size ${params.plastome_size} --out-dir flye_out --threads ${cpus}${deterministic}"
}

// The assembly graph is kept beside the FASTA (ASM-01): its layout gives
// the plastome candidates (LAY-01), and it is published in assembly/.

// Flye records circularity in assembly_info.txt (column 4, Y/N), not in
// the FASTA: circular contigs get circular=true in their header. Shared
// by script: and stub:.
def flye_mark_circular(meta) {
    "awk 'NR == FNR { if (\$4 == \"Y\") c[\$1] = 1 ; next } /^>/ { n = substr(\$1, 2) ; if (n in c) \$0 = \$0 \" circular=true\" } 1' flye_out/assembly_info.txt flye_out/assembly.fasta > ${meta.id}.flye.fasta"
}

process FLYE_ASSEMBLE {
    tag "${meta.id}"
    label 'assembler'

    conda "${moduleDir}/envs/flye_assemble.yml"
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'

    publishDir { "${params.outdir}/${meta.id}/assembly" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.gfa') ? name : null }
    ext command: { flye_command(meta, reads, task.cpus) },
        mark: { flye_mark_circular(meta) }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.flye.fasta"), emit: assembly
    tuple val(meta), path("${meta.id}.flye.gfa"), emit: graph
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    ${task.ext.mark}
    cp flye_out/assembly_graph.gfa ${meta.id}.flye.gfa
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'flye' "\$(flye --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    mkdir -p flye_out
    printf '>contig_1\\nACGT\\n' > flye_out/assembly.fasta
    printf '#seq_name\\tlength\\tcov.\\tcirc.\\n' > flye_out/assembly_info.txt
    printf 'contig_1\\t4\\t30\\tY\\tN\\t1\\t*\\t1\\n' >> flye_out/assembly_info.txt
    ${task.ext.mark}
    printf 'S\\tcontig_1\\tACGT\\tdp:i:30\\n' > ${meta.id}.flye.gfa
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'flye' 'n/a' > versions.tsv
    """
}
