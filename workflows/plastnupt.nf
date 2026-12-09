// The per-sample analysis: assemble -> polish -> final plastome. main.nf
// validates the parameters, reads the samplesheet and builds the sample
// tuples; everything here reads each sample's resolved platform entry
// from its meta map (conf/platforms.config, PLT-*).
//
// M0 placeholder steps (D13): M1 adds recruitment, subsampling, layout,
// read classification, orientation and the NUPT report.

include { ASSEMBLE          } from '../subworkflows/assemble'
include { POLISH            } from '../subworkflows/polish'
include { FINALIZE_PLASTOME } from '../modules/finalize_plastome'

workflow PLASTNUPT {
    take:
    samples   // [meta, reads, sr_reads]: sr_reads is [] unless long+short

    main:
    ASSEMBLE(samples.map { meta, reads, sr_reads -> [meta, reads] })

    // Back to the full tuple, keyed by sample id: the drafts come out of a
    // groupTuple, so their order is not the samples' order.
    def drafts = ASSEMBLE.out.draft
        .map { meta, draft -> [meta.id, draft] }
        .join(samples.map { meta, reads, sr_reads -> [meta.id, meta, reads, sr_reads] })
        .map { id, draft, meta, reads, sr_reads -> [meta, draft, reads, sr_reads] }

    POLISH(drafts)

    FINALIZE_PLASTOME(POLISH.out.polished)

    emit:
    plastome = FINALIZE_PLASTOME.out.plastome
    versions = ASSEMBLE.out.versions
        .mix(POLISH.out.versions)
        .mix(FINALIZE_PLASTOME.out.versions)
}
