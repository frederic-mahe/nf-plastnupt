// Long-read path, from the polished sequence to the oriented plastome:
// the IR copies made identical (POL-03) -> marker search (ORI-01) ->
// orientation and the layout table (ORI-02..ORI-05, LAY-06).

include { MINIMAP2_ASM as MINIMAP2_SELF_POLISHED } from '../modules/minimap2_asm'
include { SYNC_IR                                } from '../modules/sync_ir'
include { DIAMOND_MARKERS                        } from '../modules/diamond_markers'
include { ORIENT_PLASTOME                        } from '../modules/orient_plastome'

workflow LONG_ORIENT {
    take:
    polished    // [meta, polished]
    selection   // [id, candidates table] (SELECT_PLASTOME)
    layouts     // [id, [layout tables]] (PLASTOME_LAYOUT)
    markers     // the marker proteins (FASTA)

    main:
    // An IR-less plastome skips the IR step (POL-03): its selected
    // candidate (SELECT_PLASTOME's table) has the irless layout.
    def by_layout = polished
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(selection)
        .branch { id, meta, fasta, table ->
            irless    : selected_layout(table) == 'irless'
            tripartite: true
        }
    def with_ir = by_layout.tripartite.map { id, meta, fasta, table -> [meta, fasta] }

    MINIMAP2_SELF_POLISHED(with_ir.map { meta, fasta -> [meta, fasta, fasta] },
                           '-c --cs -x asm5 -P', 'self_polished')
    SYNC_IR(with_ir
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(MINIMAP2_SELF_POLISHED.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, fasta, paf -> [meta, fasta, paf] })

    // [meta, fasta, coords, differences]: no tables for an IR-less plastome.
    def synced = SYNC_IR.out.synced
        .mix(by_layout.irless.map { id, meta, fasta, table -> [meta, fasta, [], []] })

    DIAMOND_MARKERS(synced.map { meta, fasta, coords, diffs -> [meta, fasta] }, markers)

    ORIENT_PLASTOME(synced
        .map { meta, fasta, coords, diffs -> [meta.id, meta, fasta, coords, diffs] }
        .join(DIAMOND_MARKERS.out.hits.map { meta, hits -> [meta.id, hits] })
        .join(selection)
        .join(layouts)
        .map { id, meta, fasta, coords, diffs, hits, table, tables -> [meta, fasta, coords, diffs, hits, table, tables] })

    emit:
    plastome = ORIENT_PLASTOME.out.plastome.map { meta, fasta, layout -> [meta, fasta] }
    layout   = ORIENT_PLASTOME.out.plastome.map { meta, fasta, layout -> [meta.id, layout] }
    versions = MINIMAP2_SELF_POLISHED.out.versions
        .mix(SYNC_IR.out.versions, DIAMOND_MARKERS.out.versions)
        .mix(ORIENT_PLASTOME.out.versions)
}

// The layout (tripartite, irless) of the candidate SELECT_PLASTOME chose:
// the row whose `selected` column is `yes`.
def selected_layout(table) {
    def rows = table.readLines().collect { line -> line.split('\t', -1) as List }
    def header = rows[0]
    def chosen = rows.drop(1).find { row -> row[header.indexOf('selected')] == 'yes' }
    chosen ? chosen[header.indexOf('layout')] : null
}
