// Long-read path, from the reads to the draft and its polishing reads
// (M1, SPECIFICATIONS §12): filter (QC) -> recruit with the bait (RCR)
// -> subsample (SUB-01) -> assemble (ASM-01) -> lay out each graph
// (LAY-01..LAY-05) -> select one candidate (ASM-02) -> classify every
// filtered read against the draft (CLS-01, CLS-04) -> the subsampled
// plastid reads (POL-01, SUB-03).
//
// Joins are keyed by sample id: every step emits in its own order.

include { NANOQ_STATS                              } from '../modules/nanoq_stats'
include { NANOQ_STATS as NANOQ_RECRUITED           } from '../modules/nanoq_stats'
include { CHOPPER_FILTER                           } from '../modules/chopper_filter'
include { SEQKIT_LENGTH_FILTER                     } from '../modules/seqkit_length_filter'
include { MINIMAP2_ALIGN as MINIMAP2_BAIT          } from '../modules/minimap2_align'
include { FILTER_BAIT_HITS                         } from '../modules/filter_bait_hits'
include { SEQKIT_GREP as SEQKIT_GREP_RECRUITED     } from '../modules/seqkit_grep'
include { RASUSA_SUBSAMPLE as RASUSA_ASSEMBLY      } from '../modules/rasusa_subsample'
include { FLYE_ASSEMBLE                            } from '../modules/flye_assemble'
include { PLASTOME_LAYOUT                          } from '../modules/plastome_layout'
include { MINIMAP2_ASM as MINIMAP2_SELF            } from '../modules/minimap2_asm'
include { FIND_INVERTED_REPEAT                     } from '../modules/find_inverted_repeat'
include { MINIMAP2_ASM as MINIMAP2_CANDIDATES      } from '../modules/minimap2_asm'
include { SELECT_PLASTOME                          } from '../modules/select_plastome'
include { DOUBLE_SEQUENCE as DOUBLE_DRAFT          } from '../modules/double_sequence'
include { MAKE_ISOMERS as DRAFT_ISOMERS            } from '../modules/make_isomers'
include { MINIMAP2_ALIGN as MINIMAP2_CLASSIFY_DRAFT } from '../modules/minimap2_align'
include { CLASSIFY_READS as CLASSIFY_DRAFT         } from '../modules/classify_reads'
include { SEQKIT_GREP as SEQKIT_GREP_PLASTID       } from '../modules/seqkit_grep'
include { RASUSA_SUBSAMPLE as RASUSA_POLISH        } from '../modules/rasusa_subsample'
include { PARTIAL_SEGMENTS                         } from '../modules/partial_segments'
include { classification_target                    } from '../modules/local/classification'
include { SAMPLE_FAILED                            } from '../modules/sample_failed'

workflow LONG_DRAFT {
    take:
    samples   // [meta, reads, sr_reads]: long-path samples only
    bait      // the bait plastomes (FASTA)

    main:
    def raw = samples.map { meta, reads, sr_reads -> [meta, reads] }

    // ---- read QC (QC-01..QC-03) -------------------------------------------
    def by_filter = raw.branch { meta, reads ->
        chopper: meta.filter == 'chopper'
        length : meta.filter == 'length'
        none   : true
    }
    CHOPPER_FILTER(by_filter.chopper)
    SEQKIT_LENGTH_FILTER(by_filter.length)
    def filtered_only = CHOPPER_FILTER.out.reads.mix(SEQKIT_LENGTH_FILTER.out.reads)
    def ch_filtered = filtered_only.mix(by_filter.none)

    NANOQ_STATS(raw.map { meta, reads -> [meta, reads, 'raw'] }
        .mix(filtered_only.map { meta, reads -> [meta, reads, 'filtered'] }))
    // The statistics of the reads that go on: filtered, or raw with
    // filter none.
    def ch_stats = NANOQ_STATS.out.stats
        .filter { meta, file -> file.name.endsWith('.filtered.nanoq.txt') || meta.filter == 'none' }
        .map { meta, file -> [meta.id, file] }

    // ---- recruitment (RCR-01, RCR-02) ---------------------------------------
    MINIMAP2_BAIT(ch_filtered.combine(bait).map { meta, reads, b -> [meta, b, reads] }, 'bait')
    FILTER_BAIT_HITS(MINIMAP2_BAIT.out.paf
        .map { meta, paf -> [meta.id, meta, paf] }
        .join(ch_stats)
        .map { id, meta, paf, file -> [meta, paf, file] })
    // A sample with no recruited read stops here (RCR-05).
    def recruited = FILTER_BAIT_HITS.out.ids.branch { meta, ids ->
        none: ids.size() == 0
        some: true
    }
    def filtered_by_id = ch_filtered.map { meta, reads -> [meta.id, meta, reads] }
    SEQKIT_GREP_RECRUITED(filtered_by_id
        .join(recruited.some.map { meta, ids -> [meta.id, ids] })
        .map { id, meta, reads, ids -> [meta, reads, ids] }, 'recruited')

    // ---- subsampling and assembly (SUB-01, ASM-01; Flye only, D15) ------
    // The recruited reads' statistics (QC-03) give the coverage they reach:
    // below the target, rasusa keeps them all and the run warns (SUB-01).
    NANOQ_RECRUITED(SEQKIT_GREP_RECRUITED.out.reads.map { meta, reads -> [meta, reads, 'recruited'] })
    NANOQ_RECRUITED.out.stats.subscribe { meta, file -> warn_low_coverage(meta, file) }
    RASUSA_ASSEMBLY(SEQKIT_GREP_RECRUITED.out.reads, 'assembly')
    FLYE_ASSEMBLE(RASUSA_ASSEMBLY.out.reads.filter { meta, reads -> 'flye' in meta.assemblers })
    def graphs = FLYE_ASSEMBLE.out.graph.map { meta, gfa -> [meta, gfa, 'flye'] }

    // ---- layout (LAY-01..LAY-05) ----------------------------------------------
    PLASTOME_LAYOUT(graphs)
    def counted = PLASTOME_LAYOUT.out.candidates
        .map { meta, fasta, table -> [meta, fasta, table, fasta.countFasta()] }
    // Candidates per sample, over all its assemblers.
    def totals = counted
        .map { meta, fasta, table, n -> [groupKey(meta.id, meta.assemblers.size()), n] }
        .groupTuple()
        .map { id, ns -> [id.toString(), ns.sum() as int] }
    def ch_layouts = counted
        .map { meta, fasta, table, n -> [groupKey(meta.id, meta.assemblers.size()), table] }
        .groupTuple()
        .map { id, tables -> [id.toString(), tables] }

    // No candidate over all its assemblers: the sample's graph segments
    // are its partial result, then it fails (ASM-03).
    PARTIAL_SEGMENTS(graphs
        .map { meta, gfa, name -> [groupKey(meta.id, meta.assemblers.size()), meta, gfa, name] }
        .groupTuple()
        .map { id, metas, gfas, names -> [id.toString(), metas[0], gfas, names] }
        .join(totals.filter { id, n -> n == 0 })
        .map { id, meta, gfas, names, n -> [meta, gfas, names] })

    SAMPLE_FAILED(recruited.none
        .map { meta, ids -> [meta, 'no read recruited by the bait'] }
        .mix(PARTIAL_SEGMENTS.out.partial.map { meta, fasta, table ->
            [meta, 'no candidate plastome in the assembly graph; partial result in partial/'] }))

    // One task per candidate; meta.candidate is its name (ASSEMBLER:
    // component_K), meta.candidate_file a file-name-safe form.
    def singles = counted
        .filter { meta, fasta, table, n -> n > 0 }
        .map { meta, fasta, table, n -> [meta, fasta] }
        .splitFasta(by: 1, file: true, elem: 1)
        .map { meta, chunk ->
            def name = chunk.withReader { it.readLine() }.substring(1).tokenize()[0]
            [meta + [candidate: name, candidate_file: "${meta.id}.${name.replace(':', '_')}".toString()], chunk]
        }
    MINIMAP2_SELF(singles.map { meta, fasta -> [meta, fasta, fasta] }, '-c --cs -x asm5 -P', 'self')
    FIND_INVERTED_REPEAT(singles
        .map { meta, fasta -> [meta.candidate_file, meta, fasta] }
        .join(MINIMAP2_SELF.out.paf.map { meta, paf -> [meta.candidate_file, paf] })
        .map { key, meta, fasta, paf -> [meta, fasta, paf] })

    // ---- selection (ASM-02) ---------------------------------------------------
    def pooled = FIND_INVERTED_REPEAT.out.candidate
        .map { meta, fasta, coords -> [meta.id, meta, fasta, coords] }
        .combine(totals, by: 0)
        .map { id, meta, fasta, coords, n -> [groupKey(id, n as int), meta, fasta, coords] }
        .groupTuple()
        .map { id, metas, fastas, coords ->
            [metas[0].findAll { k, v -> !(k in ['candidate', 'candidate_file']) }, fastas, coords]
        }
    MINIMAP2_CANDIDATES(pooled.combine(bait).map { meta, fastas, coords, b -> [meta, b, fastas] },
                        '-c -x asm20', 'candidates')
    SELECT_PLASTOME(pooled
        .map { meta, fastas, coords -> [meta.id, meta, fastas, coords] }
        .join(MINIMAP2_CANDIDATES.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, fastas, coords, paf -> [meta, fastas, coords, paf] })
    def drafts = SELECT_PLASTOME.out.draft.map { meta, draft, table -> [meta, draft] }

    // ---- classification against the draft (CLS-01, CLS-04) -----------------
    // Against both isomers of the draft, each doubled (D21); an IR-less
    // draft has none: against itself, doubled.
    DOUBLE_DRAFT(drafts)
    DRAFT_ISOMERS(drafts
        .map { meta, draft -> [meta.id, meta, draft] }
        .join(SELECT_PLASTOME.out.coords.map { meta, coords -> [meta.id, coords] })
        .map { id, meta, draft, coords -> [meta, draft, coords] })
    MINIMAP2_CLASSIFY_DRAFT(classification_target(DOUBLE_DRAFT.out.doubled, DRAFT_ISOMERS.out.isomers)
        .map { meta, x2 -> [meta.id, meta, x2] }
        .join(filtered_by_id.map { id, meta, reads -> [id, reads] })
        .map { id, meta, x2, reads -> [meta, x2, reads] }, 'classify_draft')
    CLASSIFY_DRAFT(MINIMAP2_CLASSIFY_DRAFT.out.paf
        .map { meta, paf -> [meta.id, meta, paf] }
        .join(ch_stats)
        .map { id, meta, paf, file -> [meta, paf, file] }, 'draft')

    // ---- polishing reads (POL-01, SUB-03) -------------------------------------
    SEQKIT_GREP_PLASTID(filtered_by_id
        .join(CLASSIFY_DRAFT.out.classes.map { meta, table, ids -> [meta.id, ids] })
        .map { id, meta, reads, ids -> [meta, reads, ids] }, 'plastid')
    RASUSA_POLISH(SEQKIT_GREP_PLASTID.out.reads, 'polish')

    // [meta, draft, polishing reads, sr_reads], the input of POLISH.
    def ch_to_polish = drafts
        .map { meta, draft -> [meta.id, meta, draft] }
        .join(RASUSA_POLISH.out.reads.map { meta, reads -> [meta.id, reads] })
        .join(samples.map { meta, reads, sr_reads -> [meta.id, sr_reads] })
        .map { id, meta, draft, reads, sr_reads -> [meta, draft, reads, sr_reads] }

    def ch_versions = CHOPPER_FILTER.out.versions
        .mix(SEQKIT_LENGTH_FILTER.out.versions, NANOQ_STATS.out.versions)
        .mix(MINIMAP2_BAIT.out.versions, FILTER_BAIT_HITS.out.versions)
        .mix(SEQKIT_GREP_RECRUITED.out.versions, NANOQ_RECRUITED.out.versions)
        .mix(RASUSA_ASSEMBLY.out.versions)
        .mix(FLYE_ASSEMBLE.out.versions, PLASTOME_LAYOUT.out.versions)
        .mix(MINIMAP2_SELF.out.versions, FIND_INVERTED_REPEAT.out.versions)
        .mix(MINIMAP2_CANDIDATES.out.versions, SELECT_PLASTOME.out.versions)
        .mix(DOUBLE_DRAFT.out.versions, DRAFT_ISOMERS.out.versions)
        .mix(MINIMAP2_CLASSIFY_DRAFT.out.versions)
        .mix(CLASSIFY_DRAFT.out.versions, SEQKIT_GREP_PLASTID.out.versions)
        .mix(RASUSA_POLISH.out.versions, PARTIAL_SEGMENTS.out.versions)

    emit:
    to_polish = ch_to_polish                                   // [meta, draft, reads, sr_reads]
    filtered  = filtered_by_id.map { id, meta, reads -> [id, reads] }   // [id, reads]
    stats     = ch_stats                                       // [id, nanoq stats]
    selection = SELECT_PLASTOME.out.draft.map { meta, draft, table -> [meta.id, table] }
    layouts   = ch_layouts                                     // [id, [layout tables]]
    versions  = ch_versions
}

// SUB-01: warn when the recruited reads (nanoq's "Number of bases:") hold
// less than --target_coverage of --plastome_size.
def warn_low_coverage(meta, stats) {
    def line = stats.readLines().find { it.startsWith('Number of bases:') }
    def bases = line ? line.replaceAll(/[^0-9]/, '').toBigInteger() : 0G
    def size = "${params.plastome_size}".toBigInteger()
    def target = "${params.target_coverage}".toBigInteger()
    if (bases < target * size) {
        def reached = String.format(Locale.ROOT, '%.1f', (bases / size) as double)
        log.warn "${meta.id}: the recruited reads give ${reached}x of the ${target}x target coverage; all of them go on to assembly (SUB-01)"
    }
}
