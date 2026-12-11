// Long-read path, after the final plastome: every filtered read classified
// against it (CLS-01, CLS-04) -> depth of the plastid reads (RPT-03) ->
// NUPT junctions and candidates (NPT-01..NPT-04) -> isomer support
// (ISO-01, ISO-02).
//
// An empty flank file (no NUPT_like read) or an empty isomer file (IR-less
// plastome) is not mapped: the next step gets no PAF and writes its
// header, or zero counts.

include { DOUBLE_SEQUENCE as DOUBLE_FINAL           } from '../modules/double_sequence'
include { MINIMAP2_ALIGN as MINIMAP2_CLASSIFY_FINAL } from '../modules/minimap2_align'
include { CLASSIFY_READS as CLASSIFY_FINAL          } from '../modules/classify_reads'
include { EXTRACT_FLANKS                            } from '../modules/extract_flanks'
include { SEQKIT_EXCLUDE                            } from '../modules/seqkit_exclude'
include { MINIMAP2_ALIGN as MINIMAP2_FLANKS         } from '../modules/minimap2_align'
include { FLANK_DEPTH                               } from '../modules/flank_depth'
include { NUPT_JUNCTIONS                            } from '../modules/nupt_junctions'
include { MAKE_ISOMERS                              } from '../modules/make_isomers'
include { SEQKIT_ISOMER_READS                       } from '../modules/seqkit_isomer_reads'
include { MINIMAP2_ALIGN as MINIMAP2_ISOMERS        } from '../modules/minimap2_align'
include { COUNT_ISOMERS                             } from '../modules/count_isomers'
include { PLASTOME_DEPTH                            } from '../modules/plastome_depth'
include { classification_target                     } from '../modules/local/classification'

workflow LONG_REPORT {
    take:
    plastome   // [meta, final plastome]
    layout     // [id, layout table]
    filtered   // [id, filtered reads]
    stats      // [id, nanoq statistics of the filtered reads]

    main:
    // ---- final classification (CLS-01, CLS-04) ------------------------------
    // Against both isomers, each doubled (D21; ISO-01's MAKE_ISOMERS); an
    // IR-less plastome against itself, doubled.
    DOUBLE_FINAL(plastome)
    MAKE_ISOMERS(plastome
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(layout)
        .map { id, meta, fasta, lay -> [meta, fasta, lay] })
    MINIMAP2_CLASSIFY_FINAL(classification_target(DOUBLE_FINAL.out.doubled, MAKE_ISOMERS.out.isomers)
        .map { meta, x2 -> [meta.id, meta, x2] }
        .join(filtered)
        .map { id, meta, x2, reads -> [meta, x2, reads] }, 'classify_final')
    def final_paf = MINIMAP2_CLASSIFY_FINAL.out.paf.map { meta, paf -> [meta.id, paf] }
    CLASSIFY_FINAL(MINIMAP2_CLASSIFY_FINAL.out.paf
        .map { meta, paf -> [meta.id, meta, paf] }
        .join(stats)
        .map { id, meta, paf, file -> [meta, paf, file] }, 'final')
    def classes = CLASSIFY_FINAL.out.classes.map { meta, table, ids -> [meta.id, meta, table, ids] }
    // A short read can neither show a NUPT junction nor span an IR copy:
    // the NUPT report and the isomers are the long path's (SRP-01).
    def long_classes = classes.filter { id, meta, table, ids -> meta.path == 'long' }

    // ---- depth of the final plastome (RPT-03) ---------------------------------
    PLASTOME_DEPTH(classes
        .join(final_paf)
        .join(layout)
        .map { id, meta, table, ids, paf, lay -> [meta, paf, table, lay] })

    // ---- NUPT report (NPT-01..NPT-04) -----------------------------------------
    EXTRACT_FLANKS(long_classes
        .join(filtered)
        .map { id, meta, table, ids, reads -> [meta, reads, table] })
    SEQKIT_EXCLUDE(long_classes
        .join(filtered)
        .map { id, meta, table, ids, reads -> [meta, reads, ids] })
    def flanks = EXTRACT_FLANKS.out.flanks
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(SEQKIT_EXCLUDE.out.reads.map { meta, reads -> [meta.id, reads] })
        .branch { id, meta, fasta, reads ->
            some: fasta.size() > 0
            none: true
        }
    MINIMAP2_FLANKS(flanks.some.map { id, meta, fasta, reads -> [meta, fasta, reads] }, 'flanks')
    FLANK_DEPTH(flanks.some
        .map { id, meta, fasta, reads -> [id, meta, fasta] }
        .join(MINIMAP2_FLANKS.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, fasta, paf -> [meta, fasta, paf] }
        .mix(flanks.none.map { id, meta, fasta, reads -> [meta, fasta, []] }))
    NUPT_JUNCTIONS(long_classes
        .join(final_paf)
        .join(layout)
        .join(FLANK_DEPTH.out.depths.map { meta, depths -> [meta.id, depths] })
        .map { id, meta, table, ids, paf, lay, depths -> [meta, table, paf, lay, depths] })

    // ---- isomers (ISO-01, ISO-02) ---------------------------------------------
    SEQKIT_ISOMER_READS(long_classes
        .join(filtered)
        .join(layout)
        .map { id, meta, table, ids, reads, lay -> [meta, reads, ids, lay] })
    def isomers = MAKE_ISOMERS.out.isomers
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(SEQKIT_ISOMER_READS.out.reads.map { meta, reads -> [meta.id, reads] })
        .branch { id, meta, fasta, reads ->
            some: fasta.size() > 0
            none: true
        }
    MINIMAP2_ISOMERS(isomers.some.map { id, meta, fasta, reads -> [meta, fasta, reads] }, 'isomers')
    COUNT_ISOMERS(isomers.some
        .map { id, meta, fasta, reads -> [id, meta] }
        .join(MINIMAP2_ISOMERS.out.paf.map { meta, paf -> [meta.id, paf] })
        .mix(isomers.none.map { id, meta, fasta, reads -> [id, meta, []] })
        .join(layout)
        .map { id, meta, paf, lay -> [meta, lay, paf] })

    emit:
    // For the sample summary (RPT-01), keyed by sample id.
    depth         = PLASTOME_DEPTH.out.depth.map { meta, table -> [meta.id, table] }
    class_counts  = CLASSIFY_FINAL.out.counts.map { f -> [f.name - ~/\.read_class_counts\.tsv$/, f] }
    nupt_report   = NUPT_JUNCTIONS.out.report.map { meta, junctions, candidates -> [meta.id, [junctions, candidates]] }
    isomer_counts = COUNT_ISOMERS.out.counts.map { meta, counts, reads -> [meta.id, counts] }
    versions = DOUBLE_FINAL.out.versions
        .mix(MINIMAP2_CLASSIFY_FINAL.out.versions, CLASSIFY_FINAL.out.versions)
        .mix(EXTRACT_FLANKS.out.versions, SEQKIT_EXCLUDE.out.versions)
        .mix(MINIMAP2_FLANKS.out.versions, FLANK_DEPTH.out.versions)
        .mix(NUPT_JUNCTIONS.out.versions, MAKE_ISOMERS.out.versions)
        .mix(SEQKIT_ISOMER_READS.out.versions, MINIMAP2_ISOMERS.out.versions)
        .mix(COUNT_ISOMERS.out.versions, PLASTOME_DEPTH.out.versions)
}
