// Polish each sample's draft with its platform's polisher, then with its
// short reads when it has some.
//
// The reads a polisher gets depend on the path: on the long path, the
// subsampled plastid reads of the draft classification (POL-01, SUB-03);
// on the short path, all the sample's reads (D13).
//
//   medaka              MEDAKA_CONSENSUS
//   racon               two rounds of minimap2 + Racon
//   none                the draft as is
//   polypolish_pypolca  bwa-mem2 -> Polypolish -> pypolca, on the reads
//
// Short reads: an Illumina sample (polisher polypolish_pypolca) is
// polished with its own reads; a long+short sample (SS-05) is polished by
// its long-read polisher, then with its short reads, by the same three
// steps.

include { MEDAKA_CONSENSUS                  } from '../modules/medaka_consensus'
include { MINIMAP2_ALIGN as MINIMAP2_RACON1 } from '../modules/minimap2_align'
include { MINIMAP2_ALIGN as MINIMAP2_RACON2 } from '../modules/minimap2_align'
include { RACON_POLISH as RACON_POLISH1     } from '../modules/racon_polish'
include { RACON_POLISH as RACON_POLISH2     } from '../modules/racon_polish'
include { BWAMEM2_ALIGN                     } from '../modules/bwamem2_align'
include { POLYPOLISH_POLISH                 } from '../modules/polypolish_polish'
include { PYPOLCA_POLISH                    } from '../modules/pypolca_polish'

workflow POLISH {
    take:
    drafts   // [meta, draft, reads, sr_reads]: sr_reads is [] unless long+short

    main:
    def by_polisher = drafts.branch { meta, draft, reads, sr_reads ->
        medaka: meta.polisher == 'medaka'
        racon : meta.polisher == 'racon'
        other : true
    }

    // ---- long-read polishing ----------------------------------------------
    MEDAKA_CONSENSUS(by_polisher.medaka.map { meta, draft, reads, sr_reads -> [meta, draft, reads] })

    def racon_in = by_polisher.racon.map { meta, draft, reads, sr_reads -> [meta, draft, reads] }
    MINIMAP2_RACON1(racon_in, 'racon1')
    def round1 = racon_in
        .map { meta, draft, reads -> [meta.id, meta, draft, reads] }
        .join(MINIMAP2_RACON1.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, draft, reads, paf -> [meta, draft, reads, paf] }
    RACON_POLISH1(round1, 1)
    def racon2_in = RACON_POLISH1.out.polished
        .map { meta, polished -> [meta.id, polished] }
        .join(racon_in.map { meta, draft, reads -> [meta.id, meta, reads] })
        .map { id, polished, meta, reads -> [meta, polished, reads] }
    MINIMAP2_RACON2(racon2_in, 'racon2')
    def round2 = racon2_in
        .map { meta, draft, reads -> [meta.id, meta, draft, reads] }
        .join(MINIMAP2_RACON2.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, draft, reads, paf -> [meta, draft, reads, paf] }
    RACON_POLISH2(round2, 2)

    def long_polished = MEDAKA_CONSENSUS.out.polished
        .mix(RACON_POLISH2.out.polished)
        .mix(by_polisher.other.map { meta, draft, reads, sr_reads -> [meta, draft] })

    // ---- short-read polishing -----------------------------------------------
    // The short reads of a sample: its own reads for an Illumina sample, its
    // short-read row's for a long+short sample, none otherwise.
    def short_reads = drafts.map { meta, draft, reads, sr_reads ->
        [meta.id, meta.polisher == 'polypolish_pypolca' ? reads : sr_reads]
    }
    def by_short = long_polished
        .map { meta, polished -> [meta.id, meta, polished] }
        .join(short_reads)
        .branch { id, meta, polished, sr ->
            yes: sr
            no : true
        }

    def short_in = by_short.yes.map { id, meta, polished, sr -> [meta, polished, sr] }
    BWAMEM2_ALIGN(short_in)
    def polypolish_in = short_in
        .map { meta, polished, sr -> [meta.id, meta, polished, sr] }
        .join(BWAMEM2_ALIGN.out.sam.map { meta, sams -> [meta.id, sams] })
        .map { id, meta, polished, sr, sams -> [meta, polished, sr, sams] }
    POLYPOLISH_POLISH(polypolish_in)
    def pypolca_in = POLYPOLISH_POLISH.out.polished
        .map { meta, polished -> [meta.id, polished] }
        .join(short_in.map { meta, polished, sr -> [meta.id, meta, sr] })
        .map { id, polished, meta, sr -> [meta, polished, sr] }
    PYPOLCA_POLISH(pypolca_in)

    def ch_polished = PYPOLCA_POLISH.out.polished
        .mix(by_short.no.map { id, meta, polished, sr -> [meta, polished] })

    def ch_versions = MEDAKA_CONSENSUS.out.versions
        .mix(MINIMAP2_RACON1.out.versions, RACON_POLISH1.out.versions)
        .mix(MINIMAP2_RACON2.out.versions, RACON_POLISH2.out.versions)
        .mix(BWAMEM2_ALIGN.out.versions, POLYPOLISH_POLISH.out.versions)
        .mix(PYPOLCA_POLISH.out.versions)

    emit:
    polished = ch_polished
    versions = ch_versions
}
