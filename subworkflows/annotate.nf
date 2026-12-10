// Annotation of every final plastome (ANN-01..ANN-04): Chloë (GFF3) and
// the GenBank file built from it, tRNAscan-SE as the second opinion on
// tRNAs. Not called with --skip_annotation; `chloe` false (the conda
// profile, D22) leaves out Chloë and the GenBank file.

include { CHLOE_ANNOTATE } from '../modules/chloe_annotate'
include { TRNASCAN_SE    } from '../modules/trnascan_se'
include { GFF_TO_GENBANK } from '../modules/gff_to_genbank'

workflow ANNOTATE {
    take:
    plastome   // [meta, final plastome]
    chloe      // boolean: Chloë can run
    date       // GenBank LOCUS date

    main:
    TRNASCAN_SE(plastome)
    def all_versions = TRNASCAN_SE.out.versions
    def chloe_gff = channel.empty()
    if (chloe) {
        CHLOE_ANNOTATE(plastome)
        GFF_TO_GENBANK(plastome
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(CHLOE_ANNOTATE.out.gff.map { meta, g -> [meta.id, g] })
            .map { id, meta, fasta, g -> [meta, fasta, g] }, date)
        chloe_gff = CHLOE_ANNOTATE.out.gff
        all_versions = all_versions.mix(CHLOE_ANNOTATE.out.versions, GFF_TO_GENBANK.out.versions)
    }

    emit:
    gff      = chloe_gff               // [meta, Chloë GFF3]
    trnas    = TRNASCAN_SE.out.trnas   // [meta, table, structures]
    versions = all_versions
}
