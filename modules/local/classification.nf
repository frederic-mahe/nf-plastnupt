// The reference a classification maps the reads to (CLS-01, D21): both
// isomers of the plastome, each doubled, so that a read from either
// isomer aligns whole; an IR-less plastome has no isomer (empty file),
// and the reads go to the plastome itself, doubled.
//
//   doubled  [meta, plastome doubled]   (DOUBLE_SEQUENCE)
//   isomers  [meta, isomers A and B]    (MAKE_ISOMERS; empty when IR-less)
// gives [meta, reference], keyed by sample id.

def classification_target(doubled, isomers) {
    doubled
        .map { meta, x2 -> [meta.id, meta, x2] }
        .join(isomers.map { meta, fasta -> [meta.id, fasta] })
        .map { id, meta, x2, fasta -> [meta, fasta.size() > 0 ? fasta : x2] }
}
