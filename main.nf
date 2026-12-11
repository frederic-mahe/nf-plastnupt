#!/usr/bin/env nextflow

// Adapted from nf-mitonumt's main.nf (its commit 689fcbf).

include { PLASTNUPT              } from './workflows/plastnupt'
include { COLLECT_VERSIONS       } from './modules/collect_versions'
include { coerce_bool            } from './modules/local/functions'
include { valid_bool             } from './modules/local/functions'
include { valid_memory           } from './modules/local/functions'
include { known_params           } from './modules/local/functions'
include { nearest_param          } from './modules/local/functions'
include { platform_keys          } from './modules/local/functions'
include { implemented_assemblers } from './modules/local/functions'
include { implemented_polishers  } from './modules/local/functions'
include { implemented_consensus  } from './modules/local/functions'
include { mapping_presets        } from './modules/local/functions'
include { split_list             } from './modules/local/functions'
include { valid_identity         } from './modules/local/functions'
include { resolve_platforms      } from './modules/local/functions'
include { parse_samplesheet      } from './modules/local/functions'
include { suitable_errors        } from './modules/local/functions'
include { unsuitable_overrides   } from './modules/local/functions'
include { no_value               } from './modules/local/functions'
include { implemented_paths      } from './modules/local/functions'
include { implemented_filters    } from './modules/local/functions'
include { positive_int           } from './modules/local/functions'
include { non_negative_int       } from './modules/local/functions'
include { non_negative_number    } from './modules/local/functions'
include { chloe_runs             } from './modules/local/functions'
include { chloe_image            } from './modules/local/functions'
include { getorganelle_db_errors } from './modules/local/functions'


// Hand-written help (WF-01). Kept in sync with the params block in
// nextflow.config and with the validation below; tests/config/help.bats
// checks that every user-facing parameter is mentioned.
def helpMessage() {
    """
    ${workflow.manifest.name} ${workflow.manifest.version}
    ${workflow.manifest.description}

    Usage:

      nextflow run main.nf -profile <engine> --input samplesheet.csv \\
          --outdir results

    A parameter this pipeline does not declare is rejected at startup, with
    the nearest declared name suggested.

    Required:
      --input              Samplesheet, CSV or TSV, with the columns
                           sample, biosample, platform, reads_1 and,
                           optionally, reads_2. platform is ont,
                           pacbio_clr, pacbio_hifi or illumina. Two rows of
                           one sample (one long-read, one short-read, same
                           biosample) make a long+short sample. Relative
                           paths resolve against the samplesheet's
                           directory.
      --outdir             Output directory.

    Samplesheet:
      --force_combine      Combine a long-read and a short-read row of one
                           sample even when their biosample differs
                           (default: ${params.force_combine}).

    Reproducibility:
      --seed               Seed given to every tool that takes one
                           (default: ${params.seed}).
      --flye_deterministic Run Flye with --deterministic
                           (default: ${params.flye_deterministic}).

    Plastome:
      --plastome_size      Expected plastome length in bp
                           (default: ${params.plastome_size}).
      --plastome_min_length, --plastome_max_length
                           Length bounds of a candidate plastome
                           (default: ${params.plastome_min_length}, ${params.plastome_max_length}).
      --ir_min_length      Shortest inverted repeat; below it, a plastome
                           is IR-less (default: ${params.ir_min_length}).

    Long-read path:
      --min_read_quality   chopper's mean-quality cut-off, ONT
                           (default: ${params.min_read_quality}).
      --min_read_length    Shortest read kept, ONT and PacBio CLR
                           (default: ${params.min_read_length}).
      --bait_nucleotides   FASTA of related plastomes that recruit the
                           plastid reads (default: the shipped bait).
      --bait_min_identity, --bait_min_aligned_fraction
                           Cut-offs of a recruiting hit
                           (default: ${params.bait_min_identity}, ${params.bait_min_aligned_fraction}).
      --target_coverage    Coverage the reads are subsampled to, before
                           assembly and polishing (default: ${params.target_coverage}).
      --plastid_min_aligned_fraction
                           Share of a plastid read covered by the plastome
                           (default: ${params.plastid_min_aligned_fraction}).
      --nupt_min_flank, --nupt_min_plastid
                           A NUPT-like read: an uncovered end this long, and
                           this many plastid bases (default: ${params.nupt_min_flank}, ${params.nupt_min_plastid}).
      --nupt_cluster_distance
                           Junctions this close form one candidate
                           insertion end (default: ${params.nupt_cluster_distance}).
      --iso_min_anchor     Bases a read needs on each side of an IR copy to
                           support an isomer (default: ${params.iso_min_anchor}).

    Annotation:
      --skip_annotation    Run no annotation step (Chloë, tRNAscan-SE,
                           GenBank file) (default: ${params.skip_annotation}).

    Illumina path:
      --getorganelle_db    GetOrganelle database directory (SeedDatabase,
                           LabelDatabase), built with the pipeline's own
                           GetOrganelle: get_organelle_config.py -a
                           embplant_pt. Required with an Illumina sample.
      --getorganelle_coverage
                           Plastome coverage GetOrganelle reads up to
                           (default: ${params.getorganelle_coverage}).

    Per-platform settings (conf/platforms.config). Each override applies to
    every sample of the run, and must suit every platform in the samplesheet
    (the `suitable` lists of conf/platforms.config):
      --mapping_preset     minimap2 preset for reads -> draft
                           (${mapping_presets().join(', ')}).
      --plastid_min_identity
                           Identity cut-off below which a read is not a
                           plastid read (0 < x <= 1).
      --assemblers         Comma-separated assemblers
                           (${implemented_assemblers().join(', ')}).
      --polisher           ${implemented_polishers().join(', ')}.

    Output and resources:
      --publish_mode       copy, link, symlink or rellink (default: ${params.publish_mode}).
      --max_cpus           Ceiling on any task's cpus (default: ${params.max_cpus}).
      --max_memory         Ceiling on any task's memory (default: ${params.max_memory}).
      --max_time           Ceiling on any task's walltime (default: ${params.max_time}).
      --help               Show this message and exit.

    Profiles (-profile):
      standard             Local executor (default).
      docker, podman,      Run each step in its pinned prebuilt image.
      apptainer, singularity
      conda                Build each step's pinned conda environment.
      slurm                SLURM executor (--slurm_queue, --slurm_account).
      abims, genotoul,     Institutional clusters; each implies slurm.
      ifb_core, meso, saga
    """.stripIndent()
}


// Effective parameters as JSON, for pipeline_info/params.json (PRV-02).
// An explicit record rather than a dump of `params`: booleans coerced,
// per-platform values after the overrides, and a stable shape across
// releases.
def paramsJson(Map platforms) {
    def record = [
        pipeline: "${workflow.manifest.name} ${workflow.manifest.version}",
        nextflow: "${workflow.nextflow.version}",
        revision: "${workflow.revision ?: 'n/a'}",
        commitId: "${workflow.commitId ?: 'n/a'}",
        profile : "${workflow.profile}",
        params  : [
            input               : "${params.input}",
            outdir              : "${params.outdir}",
            publish_mode        : "${params.publish_mode}",
            force_combine       : coerce_bool(params.force_combine),
            seed                : "${params.seed}".toBigInteger(),
            flye_deterministic  : coerce_bool(params.flye_deterministic),
            plastome_size       : "${params.plastome_size}".toBigInteger(),
            min_read_quality    : "${params.min_read_quality}".toBigDecimal(),
            min_read_length     : "${params.min_read_length}".toBigInteger(),
            bait_nucleotides    : params.bait_nucleotides != null ? "${params.bait_nucleotides}" : null,
            bait_min_identity   : "${params.bait_min_identity}".toBigDecimal(),
            bait_min_aligned_fraction: "${params.bait_min_aligned_fraction}".toBigDecimal(),
            target_coverage     : "${params.target_coverage}".toBigInteger(),
            plastome_min_length : "${params.plastome_min_length}".toBigInteger(),
            plastome_max_length : "${params.plastome_max_length}".toBigInteger(),
            ir_min_length       : "${params.ir_min_length}".toBigInteger(),
            plastid_min_aligned_fraction: "${params.plastid_min_aligned_fraction}".toBigDecimal(),
            nupt_min_flank      : "${params.nupt_min_flank}".toBigInteger(),
            nupt_min_plastid    : "${params.nupt_min_plastid}".toBigInteger(),
            nupt_cluster_distance: "${params.nupt_cluster_distance}".toBigInteger(),
            iso_min_anchor      : "${params.iso_min_anchor}".toBigInteger(),
            skip_annotation     : coerce_bool(params.skip_annotation),
            getorganelle_db     : no_value(params.getorganelle_db) ? null : "${params.getorganelle_db}",
            getorganelle_coverage: "${params.getorganelle_coverage}".toBigInteger(),
            mapping_preset      : params.mapping_preset != null ? "${params.mapping_preset}" : null,
            plastid_min_identity: params.plastid_min_identity != null ? "${params.plastid_min_identity}".toBigDecimal() : null,
            assemblers          : params.assemblers != null ? split_list(params.assemblers) : null,
            polisher            : params.polisher != null ? "${params.polisher}" : null,
            max_cpus            : "${params.max_cpus}" as int,
            max_memory          : "${params.max_memory}",
            max_time            : "${params.max_time}",
        ],
        platforms: platforms,
    ]
    groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(record)) + '\n'
}


// One-screen record of what this run does (RPR-07), for the run log.
def runSummary(List samples, Map platforms) {
    def rows = [
        'input'           : "${params.input}",
        'samples'         : samples.collect { s ->
                                "${s.sample} (${s.platform}" + (s.sr_reads_1 ? " + ${s.sr_platform}" : '') + ')'
                            }.join(', '),
        'outdir'          : "${params.outdir}",
        'seed'            : "${params.seed}",
        'flye'            : coerce_bool(params.flye_deterministic) ? '--deterministic' : 'non-deterministic mode',
        'plastome size'   : "${params.plastome_size} bp",
        'annotation'      : coerce_bool(params.skip_annotation) ? 'skipped' :
                            (chloe_runs() ? 'Chloë, tRNAscan-SE' : 'tRNAscan-SE only (conda profile: no Chloë)'),
        'publish_mode'    : "${params.publish_mode}",
        'resource ceiling': "${params.max_cpus} cpus / ${params.max_memory} / ${params.max_time}",
    ]
    samples.collect { s -> s.platform }.unique().each { name ->
        def p = platforms[name]
        rows["platform ${name}"] = "preset ${p.mapping_preset}, min identity ${p.plastid_min_identity}, " +
                                   "assemblers ${p.assemblers.join(',')} -> ${p.consensus}, polisher ${p.polisher}"
    }
    def width = rows.keySet()*.length().max()
    def body = rows.collect { key, value -> "  ${key.padRight(width)} : ${value}" }.join('\n')
    "${workflow.manifest.name} ${workflow.manifest.version}\n${body}\n"
}


// Startup validation (WF-03): every problem goes into one list, reported
// once, before any channel or process exists.
def validateParams() {
    def errors = []

    // Undeclared names first: if a name is wrong, the complaints after it
    // may be about values the user did not mean to set (PRM-01).
    params.keySet().sort().each { name ->
        if (!("${name}".toString() in known_params())) {
            def suggestion = nearest_param("${name}", known_params())
            errors << "  - unknown parameter '${name}'." +
                      (suggestion ? " Did you mean '${suggestion}'?" : '') +
                      " Run with --help for the full list."
        }
    }

    // Booleans (PRM-04).
    ['force_combine', 'flye_deterministic', 'skip_annotation', 'help'].each { name ->
        if (!valid_bool(params[name]))
            errors << "  - '${name}' must be true or false (got: '${params[name]}')."
    }

    // WF-03c, PRM-05, PRM-06
    if (no_value(params.input))
        errors << "  - 'input' is required (the samplesheet)."
    if (no_value(params.outdir))
        errors << "  - 'outdir' is required (the output directory)."

    // RPR-01. A CLI value arrives as a String, a config value as an Integer:
    // match the string form of both.
    if (!("${params.seed}" ==~ /\d+/))
        errors << "  - 'seed' must be a non-negative integer (got: '${params.seed}')."

    // PRM-07
    if (!("${params.plastome_size}" ==~ /[1-9]\d*/))
        errors << "  - 'plastome_size' must be a positive integer (got: '${params.plastome_size}')."

    // M1 parameters (QC-04, RCR-04, SUB-02, LAY-07, CLS-05, NPT-05, ISO-03)
    ['min_read_length', 'target_coverage', 'plastome_min_length',
     'plastome_max_length', 'ir_min_length', 'nupt_min_flank',
     'nupt_min_plastid', 'iso_min_anchor'].each { name ->
        if (!positive_int(params[name]))
            errors << "  - '${name}' must be a positive integer (got: '${params[name]}')."
    }
    if (!non_negative_number(params.min_read_quality))
        errors << "  - 'min_read_quality' must be a non-negative number (got: '${params.min_read_quality}')."
    if (!non_negative_int(params.nupt_cluster_distance))
        errors << "  - 'nupt_cluster_distance' must be a non-negative integer (got: '${params.nupt_cluster_distance}')."
    ['bait_min_identity', 'bait_min_aligned_fraction',
     'plastid_min_aligned_fraction'].each { name ->
        if (!valid_identity(params[name]))
            errors << "  - '${name}' must be a number in (0, 1] (got: '${params[name]}')."
    }
    if (positive_int(params.plastome_min_length) && positive_int(params.plastome_max_length)
            && "${params.plastome_min_length}".toBigInteger() > "${params.plastome_max_length}".toBigInteger())
        errors << "  - 'plastome_min_length' (${params.plastome_min_length}) must not exceed 'plastome_max_length' (${params.plastome_max_length})."
    if (params.bait_nucleotides != null) {
        if (no_value(params.bait_nucleotides) || !file("${params.bait_nucleotides}").exists())
            errors << "  - 'bait_nucleotides' file not found: '${params.bait_nucleotides}'."
    }

    // SRP-05
    if (!("${params.getorganelle_coverage}" ==~ /\d+/) || "${params.getorganelle_coverage}".toBigInteger() < 10)
        errors << "  - 'getorganelle_coverage' must be an integer of at least 10 (got: '${params.getorganelle_coverage}')."

    // OUT-03
    def modes = ['copy', 'link', 'symlink', 'rellink']
    if (!("${params.publish_mode}".toString() in modes))
        errors << "  - 'publish_mode' must be one of ${modes.join(', ')} (got: '${params.publish_mode}')."

    // Per-platform table and its overrides (PLT-01, PLT-02, PLT-04).
    if (!(params.platforms instanceof Map)) {
        errors << "  - 'platforms' is the per-platform table of conf/platforms.config, not a command-line option."
    }
    else {
        params.platforms.each { name, entry ->
            def missing = platform_keys().findAll { key -> !(entry instanceof Map) || !entry.containsKey(key) }
            if (missing)
                errors << "  - platform '${name}' in conf/platforms.config lacks ${missing.join(', ')}."
            errors += suitable_errors("${name}".toString(), entry)
        }
    }
    if (params.mapping_preset != null && !("${params.mapping_preset}".toString() in mapping_presets()))
        errors << "  - 'mapping_preset' must be one of ${mapping_presets().join(', ')} (got: '${params.mapping_preset}')."
    if (params.plastid_min_identity != null && !valid_identity(params.plastid_min_identity))
        errors << "  - 'plastid_min_identity' must be a number in (0, 1] (got: '${params.plastid_min_identity}')."
    if (params.assemblers != null) {
        def names = split_list(params.assemblers)
        def unknown = names.findAll { !(it in implemented_assemblers()) }
        if (!names || unknown)
            errors << "  - 'assemblers' must list one or more of ${implemented_assemblers().join(', ')} (got: '${params.assemblers}')."
    }
    if (params.polisher != null && !("${params.polisher}".toString() in implemented_polishers()))
        errors << "  - 'polisher' must be one of ${implemented_polishers().join(', ')} (got: '${params.polisher}')."
    if (params.platforms instanceof Map) {
        params.platforms.each { name, entry ->
            if (!(entry instanceof Map))
                return
            def unknown = (entry.assemblers ?: []).findAll { !(it in implemented_assemblers()) }
            if (unknown)
                errors << "  - platform '${name}' in conf/platforms.config names unknown assembler(s) ${unknown.join(', ')} (valid: ${implemented_assemblers().join(', ')})."
            if (entry.polisher != null && !(entry.polisher in implemented_polishers()))
                errors << "  - platform '${name}' in conf/platforms.config names unknown polisher '${entry.polisher}'."
            if (entry.consensus != null && !(entry.consensus in implemented_consensus()))
                errors << "  - platform '${name}' in conf/platforms.config names unknown consensus '${entry.consensus}'."
            if (entry.path != null && !(entry.path in implemented_paths()))
                errors << "  - platform '${name}' in conf/platforms.config names unknown path '${entry.path}' (valid: ${implemented_paths().join(', ')})."
            if (entry.filter != null && !(entry.filter in implemented_filters()))
                errors << "  - platform '${name}' in conf/platforms.config names unknown filter '${entry.filter}' (valid: ${implemented_filters().join(', ')})."
        }
    }

    // Resources.
    if (!("${params.max_cpus}" ==~ /[1-9]\d*/))
        errors << "  - 'max_cpus' must be a positive integer (got: '${params.max_cpus}')."
    if (!valid_memory(params.max_memory))
        errors << "  - 'max_memory' must be a positive memory size such as '32.GB' (got: '${params.max_memory}')."
    if (coerce_bool(params.require_slurm_account ?: false) && !params.slurm_account)
        errors << "  - 'slurm_account' is required on this cluster (the profile sets require_slurm_account)."

    errors
}


workflow {

    // --help short-circuits with if/else: Nextflow 26.10+ rejects `return`
    // in a workflow body (WF-02b).
    if (coerce_bool(params.help)) {
        println helpMessage()
    }
    else {
        def errors = validateParams()

        // The samplesheet is read here, on the launch host, so its errors
        // join the same report (WF-03). Only when the inputs to the parser
        // are themselves valid, or it would report noise.
        def sheet = [rows: [], errors: [], warnings: []]
        if (!no_value(params.input) && valid_bool(params.force_combine)) {
            sheet = parse_samplesheet("${projectDir}/bin/parse_samplesheet.py",
                                      "${params.input}",
                                      coerce_bool(params.force_combine))
            errors += sheet.errors.collect { "  - samplesheet: ${it}" }
        }

        // PLT-02: an override must suit every platform in the samplesheet.
        // Checked only on override values that are valid in themselves.
        if (params.platforms instanceof Map && sheet.rows) {
            def assemblers = params.assemblers != null ? split_list(params.assemblers) : null
            def polisher = params.polisher != null ? "${params.polisher}".toString() : null
            def preset = params.mapping_preset != null ? "${params.mapping_preset}".toString() : null
            errors += unsuitable_overrides(params.platforms, [
                assemblers    : assemblers && assemblers.every { it in implemented_assemblers() } ? assemblers : null,
                polisher      : polisher in implemented_polishers() ? polisher : null,
                mapping_preset: preset in mapping_presets() ? preset : null,
            ], sheet.rows)
        }

        // SRP-04: the database, once the samplesheet says who needs it.
        errors += getorganelle_db_errors(params.getorganelle_db, sheet.rows, params.platforms)

        if (errors)
            error "Parameter validation failed:\n${errors.join('\n')}\nRun with --help for the full parameter list."

        sheet.warnings.each { log.warn "samplesheet: ${it}" }

        def platforms = resolve_platforms(params.platforms, [
            mapping_preset      : params.mapping_preset,
            plastid_min_identity: params.plastid_min_identity,
            assemblers          : params.assemblers,
            polisher            : params.polisher,
        ])

        log.info runSummary(sheet.rows, platforms)

        // ANN-04, D22: Chloë has no conda package.
        if (!coerce_bool(params.skip_annotation) && !chloe_runs())
            log.warn "Chloë annotation and the GenBank file are skipped: the conda profile has no " +
                     "Chloë environment. Use a container profile (image ${chloe_image()}), or --skip_annotation."

        // Provenance written up front, so a run that fails part-way still
        // records what it was attempting (PRV-02).
        def info = file("${params.outdir}/pipeline_info")
        info.mkdirs()
        file("${info}/params.json").text = paramsJson(platforms)

        // One tuple per sample: meta carries the sample's resolved platform
        // entry, so downstream steps read configuration, never a platform
        // name (design rule "platform logic is configuration").
        def samples = channel.fromList(sheet.rows).map { row ->
            def meta = [
                id       : row.sample,
                biosample: row.biosample,
                platform : row.platform,
            ] + platforms[row.platform].findAll { k, v -> k != 'suitable' }
            def reads = [file(row.reads_1)] + (row.reads_2 ? [file(row.reads_2)] : [])
            def sr_reads = row.sr_reads_1 ? [file(row.sr_reads_1)] + (row.sr_reads_2 ? [file(row.sr_reads_2)] : []) : []
            [meta, reads, sr_reads]
        }

        PLASTNUPT(samples)

        COLLECT_VERSIONS(PLASTNUPT.out.versions.collect())
    }
}
