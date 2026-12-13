# Open questions / blocked spec items

Each entry is a decision the workflow cannot make for itself. While a
question is `open`, the spec IDs it lists cannot have a green test —
they show as `blocked` in [`tests/COVERAGE.md`](tests/COVERAGE.md).

When a decision lands, record the resolution **inline** (do not delete
the entry) and update the matching IDs in
[`SPECIFICATIONS.md`](SPECIFICATIONS.md) in the same commit.

| Status | |
|--------|---|
| `open` | nobody has answered yet |
| `proposed` | a draft answer exists, awaiting confirmation |
| `resolved` | answer is final; spec and tests reflect it |

---

## Resolved at kick-off (developer, 2026-12-09)

| Topic | Resolution |
|---|---|
| Scope | plant plastomes and NUPTs; plant mitochondria out of scope |
| Name | `nf-plastnupt` |
| Repository | a repository of its own, separate from nf-mitonumt (one pipeline per repository: own `nextflow.config`, versions, DOI, README) |
| Sharing with nf-mitonumt | files copied, each listed in `shared/manifest.tsv` with its source commit and mode (`copy`, `adapted`); `tests/check-shared.sh` reports drift on either side. A shared components repository (git subtree) only if the shared part grows |
| Conventions | nf-mitonumt's, copied and adapted: `CLAUDE.md`, test layers, `FAM-NN` IDs, coverage gate, `tests/run_all.sh`, stub run, demo apart from fixtures |

---

## D01 — Conventions inherited from nf-mitonumt

**Affects:** `WF-02`, `WF-04`, `WF-05`, `PRM-01`..`PRM-04`, `ENV-*`,
`CLU-*`
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed:
the table below holds. The GitHub repository was created by the
developer (public); `main` and `dev` hold the initial commit only.

Proposed: take over nf-mitonumt's resolved decisions as they stand at its
commit 689fcbf:

| Topic | nf-mitonumt | Proposed here |
|---|---|---|
| Licence, owner | GPL-3, `github.com/frederic-mahe` | GPL-3 (`LICENSE` copied); `github.com/frederic-mahe/nf-plastnupt` |
| Parameter validation | by hand, no nf-schema (its D02) | same |
| Containers | prebuilt pinned images per module, conda files for `-profile conda` (its D04) | same |
| Oldest Nextflow | 25.10.x; 26.10 recommended because of the 25.10/26.04 local-executor stall (its D05, D36) | same; superseded by D30 (26.10) |
| Per-sample isolation | `errorStrategy 'ignore'` + `workflow.failOnIgnore = true` (its D08) | same |
| Python tests | pytest | same |

## D02 — Platforms of milestone M1

**Affects:** every M1 family (`QC`, `RCR`, `SUB`, `ASM`, `LAY`, `CLS`,
`POL`, `ORI`, `NPT`, `ISO`), `DEM-02`
**Status:** `resolved` (developer, 2026-12-09) — (a): M1 covers ONT and
PacBio HiFi; Illumina waits for M3. PacBio CLR keeps its M0 dispatch
entry; its M1 handling is decided when M1 reaches it.

- (a) **Long reads first (ONT + PacBio HiFi), Illumina in M3.**
  Recommended: the NUPT report needs reads longer than the insertion
  junctions, and the ONT tooling (chopper, Flye, Medaka, badread for the
  demo) exists in nf-mitonumt.
- (b) Illumina first: most public plant data are genome skims, and
  GetOrganelle is the reference tool for them; no NUPT junctions from
  short reads.
- (c) Both at once.

## D03 — Demo dataset

**Affects:** `DEM-01`..`DEM-05`, `RPR-05`
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed:
simulated ONT reads from *A. thaliana* NC_000932.1, with a nuclear-like
background and NUPT-like reads; the accession and the 10-minute budget
are checked when the demo is built.

Proposed: simulated ONT reads (badread, seeded) from the *Arabidopsis
thaliana* plastome (RefSeq NC_000932.1, about 154 kb, a well-curated
reference), about 50× plastid coverage, a nuclear-like random
background, and NUPT-like reads: plastid segments of a few kb joined to
background sequence at both ends or one end. To confirm: the accession,
the platform (follows D02), and that the demo fits DEM-04 (10 minutes,
4 CPUs).

## D04 — No `genetic_code` column

**Affects:** `SS-*`, `ANN` (M2), `CUR` (M3)
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed.

Plastids use NCBI translation table 11 throughout land plants and green
algae. Proposed: no per-sample column and no `--genetic_code` parameter;
annotation and the frame check use 11. A column can be added later if a
user brings a lineage that needs another table.

## D05 — Annotator

**Affects:** `ANN` (M2), `ENV-02`, `RPR-05`
**Status:** `resolved` (developer, 2026-12-10) — **Chloë**, image
`ghcr.io/frederic-mahe/nf-plastnupt/chloe:0.1.18-1` (digest
`sha256:5a294b22fdd54a58e8448a030b842260db818bddbf549558acd2c21097373b01`),
GFF3 output, run with `--no-transform` (the plastome is already
oriented, ORI). tRNAscan-SE `-O` stays as a second opinion on tRNAs. The
PGA image stays in `containers/` but no module uses it. Chloë has no
conda package: under `-profile conda` the annotation step needs its own
answer when M2 starts.

Candidates with a command line: Chloë (Julia; plastid-specific), PGA
(Perl; transfers annotation from a reference GenBank file). GeSeq,
CPGAVAS2 and PMGA are web services: out, the pipeline must run offline.
Before choosing: check that the candidate is packaged (bioconda or a
container), can be pinned, runs offline, and gives a deterministic
output. tRNAscan-SE `-O` stays as second opinion on tRNAs in any case.

Evaluation (2026-12-10, on the demo plastome, NC_000932.1):

- **PGA** (github.com/quxiaojian/PGA, last commit 0683a0e, 2020-10-29;
  GPL-3.0; no tag, no bioconda or conda-forge package). Needs Perl 5 and
  BLAST+ (run with blastn 2.17.0+); offline, references are GenBank
  files (two bundled: Amborella, Zamia). Output GenBank only (no GFF3);
  annotates CDS, tRNA, rRNA and the IRs (115 of 122 reference genes,
  4 s). Two defects:
  1. temporary file names are random characters, `$` included, passed
     unquoted to the shell: when a `$` is drawn, BLAST finds no input,
     and PGA writes an annotation with 0 genes and **exits 0** (2 of 6
     clean runs). It also writes these files into the reference and
     target directories.
  2. between successful runs the output differs (a CDS end near *ycf1*,
     122011..123192 vs ..123219; the order of warnings), following
     Perl's hash order; `PERL_HASH_SEED=0` does not remove defect 1.
  Usable only with a patched copy (quoted, fixed temporary names; sorted
  hash iteration), which we would then maintain.
- **Chloë** (github.com/ian-small/Chloe.jl, version 0.1.18 in
  Project.toml, last push 2025-06-09). No tag, no licence file, no
  bioconda or conda-forge package, not in the Julia General registry, no
  container. No Manifest.toml is committed, so `instantiate` resolves the
  dependency versions (XGBoost among them) at install time: not
  pinnable as shipped. References: github.com/ian-small/chloe_references,
  tagged (v1.0.1, 2024-10-16). Optimised for angiosperms. Output GFF3 or
  `.sff`. Not run: installing Julia packages needs pkg.julialang.org,
  which this sandbox does not reach.

Neither candidate meets "packaged, pinned" as is. Paths forward: package
one ourselves (a container built from a fixed commit; for Chloë with a
committed Manifest.toml), or ask the authors for a bioconda recipe.

Packaging (developer, 2026-12-10: GitHub Actions to ghcr.io). Both are
packaged in [`containers/`](containers/README.md), each from a pinned,
checksummed source and a patch:

- PGA: the four defects above fixed (fixed temporary prefix, sorted
  hash iteration, BLAST failures and empty annotations stop the run);
  5 hash seeds give byte-identical output, 136 genes on NC_000932.1.
  PGA also annotates genes on random sequence (33 on 20 kb).
- Chloë: Zenodo 10.5281/zenodo.18194040 (version 0.1.18, MIT, the same
  code as the GitHub repository), Julia 1.10.14, a committed
  Manifest.toml; the only run-to-run difference, random feature IDs, is
  seeded. Byte-identical output at 1 and 4 threads, 131 genes on
  NC_000932.1 (45 tRNA, 8 rRNA), 12 s.

The choice between them is still open.

## D06 — Consensus of several assemblers

**Affects:** `ASM` (M1)
**Status:** `resolved` (developer, 2026-12-09) — (a) selection.

The inverted repeat is collapsed in most assembly graphs, and the two
isomers can lead assemblers to different but equally right paths.
Autocycler may treat them as a conflict.

- (a) **Selection** (as nf-mitonumt's consensus `select`): each
  assembler runs once on the subsampled reads, the drafts are pooled and
  one is chosen (complete layout first, then the expected gene content,
  then length closest to `--plastome_size`). Recommended for M1.
- (b) Autocycler, after testing it on plastid data with an IR.

## D07 — Standard orientation

**Affects:** `ORI` (M1), `RPR-05`
**Status:** `resolved` (developer, 2026-12-09) — marker *ycf1*, then *ndhF*; neither found: published as assembled, with a warning.

Convention to adopt: the sequence starts at the LSC start (right after
IRa), runs LSC → IRb → SSC → IRa. The SSC orientation needs a marker gene
on a fixed strand: *ndhF* (near the IRb/SSC junction in most
angiosperms) is lost in orchids, parasitic plants and some conifers;
*ycf1* (spans the SSC/IRa junction) is more widespread. To decide: the
marker(s), and the fallback when none is found (publish as assembled,
with a warning, as nf-mitonumt FIN-03 does).

## D08 — Atypical layouts

**Affects:** `LAY` (M1)
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed.

Plastomes without an IR (part of the legumes, IR-lacking clade; some
conifers), with very short or expanded IRs, or with large inversions.
Proposed: a plastome without an IR is accepted, flagged in the layout
table, and oriented on the LSC start alone; any other layout the script
cannot read fails the sample with a partial result (the draft's
contigs, published), as nf-mitonumt ASM-12.

## D09 — NUPT scope

**Affects:** `NPT` (M1)
**Status:** `resolved` (developer, 2026-12-09) — (a) reads only; (b) may follow.

- (a) **Reads only**: junction reads and clustered breakpoints on the
  plastome, with read support. Recommended for M1.
- (b) Also placement on a nuclear assembly (`--nuclear_assembly`): the
  flanks are mapped and each insertion gets chromosome coordinates. Can
  be added after (a) without changing it.

## D10 — Plastid DNA in the mitochondrion (MTPTs)

**Affects:** `NPT` (M1)
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed.

A read joining plastid sequence to mitochondrial sequence looks like a
NUPT junction read, and without a mitochondrial reference the two cannot
be told apart by sequence. Mitochondrial flanks are usually 10–100×
deeper than nuclear ones. Proposed: the report gives each flank's depth
in the read set and calls the reads `NUPT_like`, never `nuclear`; the
README explains the MTPT case.

## D11 — Recruitment bait

**Affects:** `RCR` (M1)
**Status:** `resolved` (developer, 2026-12-09) — (a) nucleotide bait by default; cut-offs and accession list still to set with the RCR specs.

- (a) **Nucleotide bait by default**: minimap2 against a shipped set of
  RefSeq plastomes covering the main land-plant lineages (built by a
  helper script from a committed accession list, as nf-mitonumt's
  baits), overridable with `--bait_nucleotides`. Recommended: plastomes
  are conserved enough for long reads to map across a family.
- (b) Protein bait (DIAMOND on plastid proteins) by default, as
  nf-mitonumt.
- (c) Both, union of the hits.

Open in all cases: the identity and aligned-fraction cut-offs (more
permissive than nf-mitonumt's, the reference being only related), and
the accession list.

## D12 — Subsampling to a target coverage

**Affects:** `SUB` (M1), `PRM-07`
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed
(`--target_coverage 100`, `--plastome_size 160000`); whether polishing
reads are subsampled is settled with POL.

Plastid coverage in a plant WGS run is often several thousand-fold.
Proposed: the recruited reads go through `rasusa reads --coverage
<target_coverage> --genome-size <plastome_size> --seed <seed>` before
assembly; defaults `--target_coverage 100`, `--plastome_size 160000`;
classification and polishing still use all filtered reads (polishers
subsample themselves, or a second rasusa step: to settle with POL).

## D13 — M0 placeholder steps

**Affects:** `PLT-01`, `PLT-03`, `STB-05`, `OUT-02`, `WF-05`
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed.

M0 needs a pipeline graph to test dispatch, seeds, provenance and the
stub run before any M1 family has IDs. Proposed, as nf-mitonumt's M0:
per sample, the platform's assemblers run on all the reads (Flye for the
long-read platforms, GetOrganelle `embplant_pt` for Illumina); the first
assembler's output is the draft (`consensus: 'first'`); the platform's
polisher runs on it with all the reads (Medaka for ONT, two Racon rounds
for PacBio CLR, none for HiFi, Polypolish + pypolca for Illumina); a
long+short sample is then polished with its short reads (Polypolish +
pypolca); the result is published as `<sample>.plastome.fa`. No
recruitment, layout, classification or orientation yet: M1 replaces
these steps. `plastid_min_identity` is in every platform entry (PLT-01)
and recorded in `params.json`, but no M0 step reads it. No demo profile
until D03 is settled: `STB-02` and `PRV-03` stay blocked.

## D14 — M1 default thresholds

**Affects:** `QC-01`, `RCR-02`, `LAY-02`, `LAY-03`, `CLS-02`, `NPT-02`,
`ISO-01`
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed.

Every value is a parameter, checked at startup; these are the defaults.

| Parameter | Default | Why |
|---|---|---|
| `--min_read_quality` (ONT) | 10 | as nf-mitonumt |
| `--min_read_length` | 1,000 | nf-mitonumt uses 300; a read shorter than 1 kb cannot carry a 500 bp NUPT flank plus 500 bp of plastid, and adds nothing to the layout |
| `--bait_min_identity` | 0.7 | the bait is a related plastome, not the sample's own: ONT error plus divergence within an order |
| `--bait_min_aligned_fraction` | 0.5 | inclusive: a few NUPT or MTPT reads in the assembly input do no harm at 100× plastid depth |
| `--plastome_min_length`, `--plastome_max_length` | 100,000; 250,000 | most land plants; parasitic plants (< 100 kb) and *Pelargonium*-like expansions need an override |
| `--ir_min_length` | 1,000 | below that, an IR-less plastome (D08) |
| `--plastid_min_aligned_fraction` | 0.9 | a plastid read aligns almost whole |
| `--nupt_min_flank`, `--nupt_min_plastid` | 500; 500 | past ONT end noise (tens of bases), short enough to keep young insertions' junction reads |
| `--nupt_cluster_distance` | 100 | spread of alignment ends at one junction in ONT reads |
| `--iso_min_anchor` | 1,000 | a read is placed on both sides of the IR unambiguously |

The platform's `plastid_min_identity` (PLT-01) stays per platform:
ONT 0.95, CLR 0.85, HiFi 0.99.

## D15 — Assemblers of M1

**Affects:** `ASM-01`, `ASM-02`
**Status:** `resolved` (developer, 2026-12-09) — (a) Flye only in M1.

- (a) **Flye only in M1**, for ONT and HiFi; the selection (D06) is
  written and tested for any number of assemblers, so a second one is
  a new module, a list entry and its tests. Recommended: one assembler
  is enough to finish the path end to end.
- (b) Add Oatk for HiFi in M1 (needs the OatkDB plastid HMM database,
  a new `--oatk_db` parameter).
- (c) Add ptGAUL for ONT in M1 (needs a reference plastome: the best
  bait hit could serve).

## D16 — Which IR copy wins

**Affects:** `POL-03`, `LAY-06`
**Status:** `resolved` (developer, 2026-12-09) — IRb kept, differences published.

After polishing, the two IR copies can differ at a few bases (each copy
gets about half the IR reads). Proposed: IRb is kept and IRa replaced
by its reverse complement; each difference is published, so a user can
see when the choice mattered. Alternative: per difference, keep the
base with more read support (needs a pileup step: later, if the
published differences show it matters).

## D17 — Strand of the plastome

**Affects:** `ORI-02`, `ORI-03`
**Status:** `resolved` (developer, 2026-12-09) — *psbA* in the first half of the LSC.

D07 fixes the start (LSC start, after IRa) and the SSC orientation, not
the strand. Proposed: the strand puts *psbA* in the first half of the
LSC (it sits next to JLA in nearly all land plants: GenBank's usual
orientation). Without a *psbA* hit, the strand stays as assembled, with
a warning. For an IR-less plastome, the start is the 3′ end of *psbA*.

## D18 — PacBio CLR in M1

**Affects:** `PLT-05`, `QC-02`
**Status:** `resolved` (developer, 2026-12-09) — CLR takes the long-read path (length filter, two Racon rounds).

D02 left CLR's M1 handling open. Proposed: CLR takes the long-read path
with a length-only filter (`seqkit seq -m`, as nf-mitonumt QC-04: SRA
CLR reads often have no base qualities) and its M0 polisher (two Racon
rounds). Alternative: CLR keeps the M0 steps until a later milestone,
which means two graphs for long reads.

## D19 — Bait accession list

**Affects:** `RCR-03`
**Status:** `resolved` (developer, 2026-12-09) — accepted, with the lab's study plants added (*Citrus*, carob, sugarcane; the lab studies others too, which can be added the same way). Every accession was checked on NCBI on 2026-12-09.

One RefSeq plastome per main land-plant lineage. *A. thaliana* is left
out on purpose, so the demo (D03) tests recruitment across species
(*Brassica* is in). Each accession is checked by `build_baits.py` when
the bait is built (the GenBank record's organism must match the list).

| Accession | Species | Lineage | IR |
|---|---|---|---|
| NC_001319.1 | *Marchantia paleacea* (NCBI's current name for this record) | liverworts | yes |
| NC_005087.2 | *Physcomitrium patens* | mosses | yes |
| NC_016986.1 | *Ginkgo biloba* | gymnosperms | yes |
| NC_001631.1 | *Pinus thunbergii* | conifers | reduced |
| NC_005086.1 | *Amborella trichopoda* | basal angiosperms | yes |
| NC_001320.1 | *Oryza sativa* | monocots, Poaceae (no *ycf1*) | yes |
| NC_001666.2 | *Zea mays* | monocots, Poaceae | yes |
| NC_035224.1 | *Saccharum officinarum* (sugarcane) | monocots, Poaceae | yes |
| NC_007957.1 | *Vitis vinifera* | rosids | yes |
| NC_003119.8 | *Medicago truncatula* | rosids, IR-lacking clade | no |
| NC_026678.1 | *Ceratonia siliqua* (carob) | rosids, Fabaceae, Caesalpinioideae | yes |
| NC_016734.1 | *Brassica napus* | rosids, Brassicaceae | yes |
| NC_008334.1 | *Citrus sinensis* | rosids, Sapindales | yes |
| NC_002202.1 | *Spinacia oleracea* | Caryophyllales | yes |
| NC_001879.2 | *Nicotiana tabacum* | asterids | yes |

## D20 — Demo dataset

**Affects:** `DEM-02`, `DEM-04`, `DEM-06`
**Status:** `resolved` (developer, 2026-12-09) — accepted as proposed.

Following D03: `assets/demo/make_demo.sh` (seeded) simulates ONT reads
with badread from NC_000932.1 (154,478 bp), at 60× (a committed file
of a few MB; 60× is below `--target_coverage`, so subsampling keeps
everything), half from each isomer; a nuclear-like background of 1 Mb
of seeded random sequence at 5×; three insertions of plastid DNA (3, 5
and 8 kb, from the LSC, the SSC and across an IR junction) placed in
the background, so their junction reads come at nuclear depth. Read
lengths: badread's default distribution, mean about 15 kb, so that
some reads span the 26 kb IR with anchors.

Amended (developer, 2026-12-10): the reads come to 15 MB, not a few MB;
they are not committed. `make_demo.sh` builds them (badread 0.4.2) and
the repository keeps their MD5 (DEM-01..DEM-03).

## D21 — Reads from the other isomer look like NUPT junctions

**Affects:** `CLS-01`..`CLS-04`, `NPT-01`, `NPT-02`
**Status:** `resolved` (developer, 2026-12-10) — option 1, classify
against both isomers. As implemented, the read's isomer is the target of
its primary hit with the most matches (minimap2 `--secondary=no` gives
one primary per read across both targets), which is the isomer covering
more of it in practice; NPT-01 gives breakpoints on isomer A. On the
demo, every isomer-B read that is not a simulated chimera is now
`plastid` or `low_identity`, and no junction lies at JSB or JSA.

Reads are classified against the final plastome, which is one isomer (A).
A read from the other isomer (B, the SSC reversed) that crosses an
IR/SSC junction aligns to A only up to that junction: the rest is left
uncovered, the read is called `NUPT_like`, and its uncovered end gives a
junction at JSB or JSA. On the demo (half the reads from each isomer), 4
of the 21 `NUPT_like` reads come from isomer B and add false candidates
at the IR/SSC junctions; they are also kept out of polishing.

Options:

1. **Classify against both isomers** (recommended). The reads are mapped
   to isomer A and isomer B, each doubled (`make_isomers.py` already
   writes them, ISO-01); a read's class comes from the isomer that covers
   more of it. An isomer-B read is then `plastid`. Cost: one more
   minimap2 run against a 2 × 155 kb target, in both classifications.
2. **Flag junctions at the IR/SSC junctions.** Breakpoints within
   `--nupt_cluster_distance` of JSB or JSA are reported with a flag and
   left out of the candidates. Cheaper, but a real NUPT ending there
   would be hidden too, and the reads stay out of polishing.
3. **Leave as is** and document it in the README: the false candidates
   sit at known positions.

## D22 — Annotation under the conda profile

**Affects:** `ANN-04`
**Status:** `resolved` (developer, 2026-12-11) — accepted as implemented
(skip with a warning).

Chloë has no conda package (D05): its image is the only pinned way to
run it. Implemented: under a profile that enables conda and no container
engine, Chloë (ANN-01) and the GenBank file built from its GFF3 (ANN-03)
are skipped with a startup warning naming the image; tRNAscan-SE
(ANN-02) has a conda environment and runs. With no engine at all (tools
on the host PATH, as under `-stub-run`), Chloë runs and needs `chloe` on
the PATH.

Alternatives: (2) fail at startup under conda unless
`--skip_annotation`; (3) a conda environment with Julia from conda-forge
in which the module installs Chloë from `containers/chloe/` at first
use (network at run time, slow first run).

## D23 — GenBank output built from Chloë's GFF3

**Affects:** `ANN-03`
**Status:** `resolved` (developer, 2026-12-11) — accepted as implemented
(run-date LOCUS line; no `/organism`, locus tags or `/translation`).

Chloë's own GenBank (`--gbk`) reports `0 bp` on the LOCUS line, uses
UUIDs as locus tags and carries no organelle or genetic-code
information. Implemented: `bin/gff_to_genbank.py` writes the GenBank
file from the final plastome and Chloë's GFF3, with no locus tags and no
`/translation` (submission tools add them). The LOCUS date is the run's
start date (UTC): GenBank requires one (Biopython rejects a LOCUS line
without it), so two runs on different days differ on that line only
(RPR-05 compares runs of the same day), and the GenBank task reruns under
`-resume` on another day. Checked on NC_000932.1: Biopython reads the
file and the 84 CDS translate with code 11 (start, single final stop),
both trans-spliced *rps12* copies included. Open points: an `/organism`
(the samplesheet has no species column), and translations.

## D24 — Summary columns

**Affects:** `RPT-01`, `RPT-02`, `RPT-03`
**Status:** `resolved` (developer, 2026-12-11) — accepted, with depth
added now: long path only, from the final mapping (no new alignment),
as mean, median and minimum (RPT-03); no per-base table published.
Short-path samples have empty depth columns until M3 (SRP).

The §13 sketch listed lengths, junctions, IR identity, read classes,
depth, isomer support and NUPT counts. Implemented: the columns of
RPT-01, read from the published tables; IR identity is given as the
number of IR differences (LAY-06); depth is left out (no published
per-base depth yet). A failed sample has a row in the run summary only
(RPT-02), with its platform and status `failed`.

## D25 — GetOrganelle's database

**Affects:** `SRP-03`, `SRP-04`
**Status:** `resolved` (developer, 2026-12-11) — option 2:
`--getorganelle_db` is required whenever the samplesheet has an
Illumina sample; the user builds the database with the pipeline's own
GetOrganelle environment or image, so that its BLAST reads it (SRP-04).

GetOrganelle needs its `embplant_pt` seed and label databases, which the
bioconda package and its image do not hold (`get_organelle_config.py -a
embplant_pt` downloads them). nf-mitonumt met a trap here: its
GetOrganelle environment resolves BLAST 2.5.0, which cannot read a
database built with a newer BLAST. Options: (1) an image of our own
(`containers/getorganelle/`, built and pushed like Chloë's) with the
database pinned in it, and `--getorganelle_db` for the conda profile
(startup fails without it when the samplesheet has an Illumina sample);
(2) `--getorganelle_db` always required, built by the user with the
pipeline's GetOrganelle environment (nf-mitonumt's PRM-07); (3) a step
that downloads the database at run time (network on the compute node).

## D26 — Which reads polish, which reads are classified

**Affects:** `SRP-08`, `SRP-10`, `SRP-11`
**Status:** `resolved` (developer, 2026-12-11) — option 1: GetOrganelle's
recruited reads polish; every read is classified, which gives the true
depth.

GetOrganelle recruits the plastid reads itself, up to
`--getorganelle_coverage` (`extended_*.fq`). Options: (1) GetOrganelle's
recruited reads polish; all the reads are classified (SRP-10), so the
depth is the true plastid depth (one more `minimap2 -x sr` pass over the
whole dataset); (2) the recruited reads for both: cheap, but the depth
reflects GetOrganelle's cap, not the sample; (3) all the reads for both
(the most expensive; Polypolish then also sees the NUPT-like reads that
GetOrganelle left out).

## D27 — Short-read trimming

**Affects:** `SRP-02`
**Status:** `resolved` (developer, 2026-12-11) — option 1: no trimming.

Options: (1) none, as M0: GetOrganelle tolerates adapters, bwa-mem2 and
minimap2 soft-clip them, and Polypolish ignores clipped bases; (2)
`fastp` (adapter detection, quality trimming) before GetOrganelle, with
its output order and thread count checked for determinism (RPR-06), and
its report in `qc/`.

## D28 — Illumina demo data

**Affects:** `SRP-14`, `SRP-15`
**Status:** `resolved` (developer, 2026-12-11) — option 1: a simulated
Illumina sample in the demo. With D25, the demo needs a database:
`make_demo.sh` builds it next to the reads and the `demo` profile points
`--getorganelle_db` at it, so the demo still runs with no other flag
(developer, 2026-12-11).

The demo has one ONT sample. Options: (1) add a simulated Illumina
sample (`wgsim`, seeded, from the same isomers and nuclear background;
the reads are built locally like the ONT ones, DEM-02), which also gives
SRP-15 its data; (2) no Illumina demo: an acceptance test on public
*Arabidopsis* Illumina reads (`tests/acceptance/`, never in CI) checks
the path, and SRP-15 runs there; (3) both.

## D29 — The GetOrganelle database also needs embplant_mt

**Affects:** `SRP-04`, `SRP-14`
**Status:** `resolved` (developer, 2026-12-11) — option 1: a plastid and
mitochondrial database.

Found while running the Illumina demo sample: GetOrganelle 1.7.7.1 with
`-F embplant_pt` stops ("default embplant_mt,embplant_pt database not
added yet") unless its database also holds embplant_mt, which it uses to
flag mitochondrial contigs. Options: (1) the database holds both
(`get_organelle_config.py -a embplant_pt,embplant_mt`, 77 MB at database
version 0.0.1); startup checks that `SeedDatabase` and `LabelDatabase`
each hold `embplant_pt.fasta` and `embplant_mt.fasta`; (2) a plastid-only
database, with GetOrganelle given its seed and label files explicitly and
no mitochondrial flagging. With (1), the demo's Illumina sample assembles
in 81 s on 4 CPUs into NC_000932.1 exactly.

## D30 — Oldest supported Nextflow: 26.10

**Affects:** `WF-02`, `CLU-02` (replaces D01's oldest-Nextflow row)
**Status:** `resolved` (developer, 2026-12-13) — 26.10 is the oldest
supported version; the 25.10.2 CI job is dropped.

Every completed `dev` run of the 25.10.2 `config-and-stub` job failed
from 2026-12-10 on. Some failed on PLT-05a's `-flat` output (fixed by
test patch 19); the others stalled, each at a different place
(`declared_params.bats` PRM-03b on 2026-12-10, then, in five of the six
runs since the M2 merge, `exit_status.bats` WF-04a twice, `summary.bats`
RPT-02f, `coverage_warning.bats` and layer 3 of `check-stub-run.sh`):
nf-mitonumt's D36, a lost update in 25.10/26.04's
`LocalPollingMonitor` that leaks CPUs or memory until no queued task
fits. Not reproduced locally (9 runs of layer 3 under 25.10.2, 4 CPUs,
15.3 GB). No 25.10.x patch up to 25.10.9 fixes it; 26.10 replaced the
accounting. Since M2 and M3 the suite makes enough Nextflow runs that a
job almost always meets one stall, so D36's "rerun the job by hand" no
longer gets it green.

Options were: give the local executor headroom in that CI job only; make
26.10 the oldest supported version; leave CI as it was. The developer
chose the second: `manifest.nextflowVersion = '>=26.10.0'`, the README
asks for 26.10, and CI runs `config-and-stub` on the latest stable only
(26.10.8 today), which covers the oldest supported line until 27.04 is
out; a pinned 26.10.x entry is added then. The code and tests that cope
with 25.10 (empty path options as `true`, the `Submitted process` log
line, `-flat` printing a map on one line, block-form engine scopes in
site files) are left in place: harmless, and removed only if the
developer asks.
