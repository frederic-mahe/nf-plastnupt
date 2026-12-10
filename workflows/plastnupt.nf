// The per-sample analysis: assemble -> polish -> final plastome. main.nf
// validates the parameters, reads the samplesheet and builds the sample
// tuples; everything here reads each sample's resolved platform entry
// from its meta map (conf/platforms.config, PLT-*).
//
// Each sample takes its platform's path (PLT-05):
//   long   LONG_DRAFT (QC, recruitment, subsampling, Flye, layout,
//          selection, classification) -> POLISH -> LONG_ORIENT (IR step,
//          orientation) -> FINALIZE_PLASTOME -> LONG_REPORT (final
//          classification, NUPT report, isomers)
//   short  ASSEMBLE (every assembler on all the reads, consensus 'first',
//          D13) -> POLISH -> FINALIZE_PLASTOME, until M3 (SRP)
// POLISH serves both; a long+short sample takes the long path and is
// polished with its short reads too (POL-04).

include { ASSEMBLE          } from '../subworkflows/assemble'
include { LONG_DRAFT        } from '../subworkflows/long_draft'
include { LONG_ORIENT       } from '../subworkflows/long_orient'
include { LONG_REPORT       } from '../subworkflows/long_report'
include { POLISH            } from '../subworkflows/polish'
include { FINALIZE_PLASTOME } from '../modules/finalize_plastome'
include { ANNOTATE          } from '../subworkflows/annotate'
include { chloe_runs; coerce_bool; genbank_date } from '../modules/local/functions'

workflow PLASTNUPT {
    take:
    samples   // [meta, reads, sr_reads]: sr_reads is [] unless long+short

    main:
    def by_path = samples.branch { meta, reads, sr_reads ->
        on_long : meta.path == 'long'
        on_short: true
    }
    def bait = channel.value(file(params.bait_nucleotides != null
        ? "${params.bait_nucleotides}"
        : "${projectDir}/assets/baits/plastomes.fasta.gz", checkIfExists: true))
    def markers = channel.value(file("${projectDir}/assets/baits/markers.faa", checkIfExists: true))

    LONG_DRAFT(by_path.on_long, bait)

    ASSEMBLE(by_path.on_short.map { meta, reads, sr_reads -> [meta, reads] })

    // Back to the full tuple, keyed by sample id: the drafts come out of a
    // groupTuple, so their order is not the samples' order.
    def drafts = ASSEMBLE.out.draft
        .map { meta, draft -> [meta.id, draft] }
        .join(by_path.on_short.map { meta, reads, sr_reads -> [meta.id, meta, reads, sr_reads] })
        .map { id, draft, meta, reads, sr_reads -> [meta, draft, reads, sr_reads] }

    POLISH(drafts.mix(LONG_DRAFT.out.to_polish))

    def polished = POLISH.out.polished.branch { meta, fasta ->
        on_long : meta.path == 'long'
        on_short: true
    }
    LONG_ORIENT(polished.on_long, LONG_DRAFT.out.selection, LONG_DRAFT.out.layouts, markers)

    FINALIZE_PLASTOME(polished.on_short.mix(LONG_ORIENT.out.plastome))

    LONG_REPORT(FINALIZE_PLASTOME.out.plastome.filter { meta, fasta -> meta.path == 'long' },
                LONG_ORIENT.out.layout, LONG_DRAFT.out.filtered, LONG_DRAFT.out.stats)

    // Annotation of every final plastome, both paths (ANN, M2).
    def annotation_versions = channel.empty()
    if (!coerce_bool(params.skip_annotation)) {
        ANNOTATE(FINALIZE_PLASTOME.out.plastome, chloe_runs(), genbank_date())
        annotation_versions = ANNOTATE.out.versions
    }

    emit:
    plastome = FINALIZE_PLASTOME.out.plastome
    versions = ASSEMBLE.out.versions
        .mix(POLISH.out.versions)
        .mix(FINALIZE_PLASTOME.out.versions)
        .mix(LONG_DRAFT.out.versions, LONG_ORIENT.out.versions)
        .mix(LONG_REPORT.out.versions)
        .mix(annotation_versions)
}
