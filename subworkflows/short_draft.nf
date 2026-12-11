// Illumina path, from the reads to the draft and its polishing reads (M3,
// SPECIFICATIONS §16): read statistics (SRP-02) -> GetOrganelle and its
// candidate (SRP-03, SRP-06; a partial result fails the sample, SRP-07)
// -> the candidate's IR from its sequence (LAY-03) -> the bait-coverage
// table of ASM-02 (one candidate) -> [draft, recruited reads] for POLISH
// (SRP-08).
//
// Its outputs have the shapes of LONG_DRAFT's, so that LONG_ORIENT,
// LONG_REPORT and the summary take both paths. Joins are keyed by sample
// id: every step emits in its own order.

include { NANOQ_STATS                     } from '../modules/nanoq_stats'
include { GETORGANELLE_ASSEMBLE           } from '../modules/getorganelle_assemble'
include { MINIMAP2_ASM as MINIMAP2_SELF   } from '../modules/minimap2_asm'
include { FIND_INVERTED_REPEAT            } from '../modules/find_inverted_repeat'
include { MINIMAP2_ASM as MINIMAP2_CANDIDATES } from '../modules/minimap2_asm'
include { SELECT_PLASTOME                 } from '../modules/select_plastome'
include { SAMPLE_FAILED                   } from '../modules/sample_failed'

workflow SHORT_DRAFT {
    take:
    samples   // [meta, reads, sr_reads]: short-path samples only
    bait      // the bait plastomes (FASTA)
    db        // the GetOrganelle database directory (SRP-04)

    main:
    def raw = samples.map { meta, reads, sr_reads -> [meta, reads] }

    // ---- read statistics (SRP-02): one table per read file ----------------
    NANOQ_STATS(raw.flatMap { meta, reads ->
        def files = [reads].flatten()
        (1..files.size()).collect { i -> [meta, files[i - 1], "raw_${i}".toString()] }
    })
    // [id, [raw_1, raw_2]]: grouped by the sample's number of read files.
    def n_files = raw.map { meta, reads -> [meta.id, [reads].flatten().size()] }
    def ch_stats = NANOQ_STATS.out.stats
        .map { meta, file -> [meta.id, file] }
        .combine(n_files, by: 0)
        .map { id, file, n -> [groupKey(id, n), file] }
        .groupTuple()
        .map { id, files -> [id.toString(), files.sort { it.name }] }

    // ---- GetOrganelle (SRP-03, SRP-06, SRP-07) ------------------------------
    GETORGANELLE_ASSEMBLE(raw, db)
    SAMPLE_FAILED(GETORGANELLE_ASSEMBLE.out.partial.map { meta, fasta ->
        [meta, 'no complete GetOrganelle path within the length bounds; partial result in partial/'] })

    // ---- the candidate's IR (LAY-03..LAY-05) -----------------------------------
    def singles = GETORGANELLE_ASSEMBLE.out.candidate.map { meta, fasta ->
        [meta + [candidate: 'getorganelle:graph1.1', candidate_file: "${meta.id}.getorganelle_graph1.1".toString()], fasta]
    }
    MINIMAP2_SELF(singles.map { meta, fasta -> [meta, fasta, fasta] }, '-c --cs -x asm5 -P', 'self')
    FIND_INVERTED_REPEAT(singles
        .map { meta, fasta -> [meta.candidate_file, meta, fasta] }
        .join(MINIMAP2_SELF.out.paf.map { meta, paf -> [meta.candidate_file, paf] })
        .map { key, meta, fasta, paf -> [meta, fasta, paf] })

    // ---- the candidates table (ASM-02, one candidate) ---------------------
    def pooled = FIND_INVERTED_REPEAT.out.candidate.map { meta, fasta, coords ->
        [meta.findAll { k, v -> !(k in ['candidate', 'candidate_file']) }, [fasta], [coords]]
    }
    MINIMAP2_CANDIDATES(pooled.combine(bait).map { meta, fastas, coords, b -> [meta, b, fastas] },
                        '-c -x asm20', 'candidates')
    SELECT_PLASTOME(pooled
        .map { meta, fastas, coords -> [meta.id, meta, fastas, coords] }
        .join(MINIMAP2_CANDIDATES.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, fastas, coords, paf -> [meta, fastas, coords, paf] })

    // [meta, draft, polishing reads, sr_reads], the input of POLISH.
    def ch_to_polish = SELECT_PLASTOME.out.draft
        .map { meta, draft, table -> [meta.id, meta, draft] }
        .join(GETORGANELLE_ASSEMBLE.out.recruited.map { meta, reads -> [meta.id, reads] })
        .map { id, meta, draft, reads -> [meta, draft, reads, []] }

    emit:
    to_polish = ch_to_polish                                   // [meta, draft, reads, sr_reads]
    filtered  = raw.map { meta, reads -> [meta.id, reads] }    // [id, reads]: all of them (SRP-10)
    stats     = ch_stats                                       // [id, [nanoq statistics]]
    selection = SELECT_PLASTOME.out.draft.map { meta, draft, table -> [meta.id, table] }
    layouts   = SELECT_PLASTOME.out.draft.map { meta, draft, table -> [meta.id, []] }   // no graph layout
    versions  = NANOQ_STATS.out.versions
        .mix(GETORGANELLE_ASSEMBLE.out.versions, MINIMAP2_SELF.out.versions)
        .mix(FIND_INVERTED_REPEAT.out.versions, MINIMAP2_CANDIDATES.out.versions)
        .mix(SELECT_PLASTOME.out.versions)
}
