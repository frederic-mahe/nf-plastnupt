// Short path only (PLT-05; the long path assembles in LONG_DRAFT):
// assemble each sample's reads with its platform's assemblers, then keep
// one draft per sample.
//
// Every assembler of the sample's entry runs once on all the reads;
// consensus 'first' keeps the first listed assembler's output (D13).
// M3 (SRP) revisits the short path.
//
// A sample whose assembler failed is dropped here: its group never
// reaches the expected size, and groupTuple discards incomplete groups
// (WF-05). The failure itself makes the run exit non-zero (WF-04).

include { FLYE_ASSEMBLE         } from '../modules/flye_assemble'
include { GETORGANELLE_ASSEMBLE } from '../modules/getorganelle_assemble'

workflow ASSEMBLE {
    take:
    samples   // [meta, reads]

    main:
    FLYE_ASSEMBLE(samples.filter { meta, reads -> 'flye' in meta.assemblers })
    GETORGANELLE_ASSEMBLE(samples.filter { meta, reads -> 'getorganelle' in meta.assemblers })

    def assemblies = FLYE_ASSEMBLE.out.assembly
        .map { meta, fasta -> [meta, 'flye', fasta] }
        .mix(GETORGANELLE_ASSEMBLE.out.assembly
            .map { meta, fasta -> [meta, 'getorganelle', fasta] })

    def drafts = assemblies
        .map { meta, name, fasta -> [groupKey(meta.id, meta.assemblers.size()), meta, name, fasta] }
        .groupTuple()
        .map { id, metas, names, fastas ->
            def meta = metas[0]
            def first = names.indexOf(meta.assemblers[0])
            [meta, fastas[first]]
        }

    emit:
    draft    = drafts
    versions = FLYE_ASSEMBLE.out.versions.mix(GETORGANELLE_ASSEMBLE.out.versions)
}
