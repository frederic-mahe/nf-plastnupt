// The per-sample analysis: assemble -> polish -> final plastome. main.nf
// validates the parameters, reads the samplesheet and builds the sample
// tuples; everything here reads each sample's resolved platform entry
// from its meta map (conf/platforms.config, PLT-*).
//
// Each sample takes its platform's path (PLT-05):
//   long   LONG_DRAFT (QC, recruitment, subsampling, Flye, layout,
//          selection, classification) -> POLISH -> LONG_ORIENT (IR step,
//          orientation) -> FINALIZE_PLASTOME -> LONG_REPORT (final
//          classification, depth, NUPT report, isomers)
//   short  ASSEMBLE (every assembler on all the reads, consensus 'first',
//          D13) -> POLISH -> FINALIZE_PLASTOME, until M3 (SRP)
// POLISH serves both; a long+short sample takes the long path and is
// polished with its short reads too (POL-04).
// Then, on both paths: ANNOTATE (Chloë, tRNAscan-SE, GenBank file; ANN,
// unless --skip_annotation) -> SAMPLE_SUMMARY (RPT-01, from whatever
// tables the sample's path made) -> RUN_SUMMARY (RPT-02, one row per
// samplesheet sample, failed ones included).

include { ASSEMBLE          } from '../subworkflows/assemble'
include { LONG_DRAFT        } from '../subworkflows/long_draft'
include { LONG_ORIENT       } from '../subworkflows/long_orient'
include { LONG_REPORT       } from '../subworkflows/long_report'
include { POLISH            } from '../subworkflows/polish'
include { FINALIZE_PLASTOME } from '../modules/finalize_plastome'
include { ANNOTATE          } from '../subworkflows/annotate'
include { SAMPLE_SUMMARY    } from '../modules/sample_summary'
include { RUN_SUMMARY       } from '../modules/run_summary'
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
    def chloe_gff = channel.empty()
    def trnascan = channel.empty()
    if (!coerce_bool(params.skip_annotation)) {
        ANNOTATE(FINALIZE_PLASTOME.out.plastome, chloe_runs(), genbank_date())
        annotation_versions = ANNOTATE.out.versions
        chloe_gff = ANNOTATE.out.gff.map { meta, gff -> [meta.id, gff] }
        trnascan = ANNOTATE.out.trnas.map { meta, table, structures -> [meta.id, table] }
    }

    // Summaries (RPT-01, RPT-02). Every table a sample lacks (short path,
    // annotation skipped) becomes []: a remainder join fills it with null.
    // A long-path sample that failed has tables but no plastome: its rows
    // have no meta and are dropped; the run summary lists it as failed.
    SAMPLE_SUMMARY(FINALIZE_PLASTOME.out.plastome
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(LONG_ORIENT.out.layout, remainder: true)
        .join(LONG_DRAFT.out.stats, remainder: true)
        .join(LONG_REPORT.out.class_counts, remainder: true)
        .join(LONG_REPORT.out.depth, remainder: true)
        .join(LONG_REPORT.out.nupt_report, remainder: true)
        .join(LONG_REPORT.out.isomer_counts, remainder: true)
        .join(chloe_gff, remainder: true)
        .join(trnascan, remainder: true)
        .filter { row -> row[1] != null }
        .map { id, meta, fasta, layout, stats, counts, depth, nupt, isomers, gff, trnas ->
            [meta, fasta, layout ?: [], stats ?: [], counts ?: [], depth ?: [],
             nupt ? nupt[0] : [], nupt ? nupt[1] : [], isomers ?: [], gff ?: [], trnas ?: []]
        })
    RUN_SUMMARY(samples
            .map { meta, reads, sr_reads -> "${meta.id}\t${meta.platform}\n" }
            .collectFile(name: 'samples.tsv', sort: true),
        SAMPLE_SUMMARY.out.summary.map { meta, summary -> summary }.collect().ifEmpty([]))

    emit:
    plastome = FINALIZE_PLASTOME.out.plastome
    versions = ASSEMBLE.out.versions
        .mix(POLISH.out.versions)
        .mix(FINALIZE_PLASTOME.out.versions)
        .mix(LONG_DRAFT.out.versions, LONG_ORIENT.out.versions)
        .mix(LONG_REPORT.out.versions)
        .mix(annotation_versions)
        .mix(SAMPLE_SUMMARY.out.versions, RUN_SUMMARY.out.versions)
}
