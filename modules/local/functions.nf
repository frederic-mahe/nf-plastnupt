// Shared helper functions for nf-plastnupt.
//
// Nextflow scopes `include` per file, so every consumer imports what it
// needs. Adapted from nf-mitonumt's (its commit 689fcbf); several helpers
// come from nf-pore2taxa (same author), where each one closed a defect:
// they are kept close to the original.


// ---- booleans (PRM-04) -------------------------------------------------------

// A config value is a Boolean; a command-line `--flag false` arrives as the
// String 'false', which Groovy treats as true. `"${v}" == 'true'` normalises
// both. Pair with valid_bool() so 'yes' is rejected instead of read as false.
def coerce_bool(v) {
    "${v}" == 'true'
}

// `.toString()` is needed: `in` compares with equals(), a GString never
// equals a String, and only Nextflow >= 26.04 folds `"${v}"` to a String.
// Without it every boolean is rejected on 25.10 (nf-pore2taxa, v1.15.0).
def valid_bool(v) {
    "${v}".toString() in ['true', 'false']
}


// ---- parameter surface (PRM-01, PRM-02) --------------------------------------

// Every parameter this pipeline declares. Nextflow accepts any `--foo bar`
// silently, so startup validation compares the given names with this list
// (PRM-01). tests/config/known_params.bats checks it against what
// `nextflow config -flat` declares, in both directions (PRM-02).
def known_params() {
    [
        // inputs and outputs
        'input', 'outdir', 'publish_mode',
        // samplesheet
        'force_combine',
        // reproducibility
        'seed', 'flye_deterministic',
        // plastome
        'plastome_size',
        // long-read path (M1)
        'min_read_quality', 'min_read_length',
        'bait_nucleotides', 'bait_min_identity', 'bait_min_aligned_fraction',
        'target_coverage',
        'plastome_min_length', 'plastome_max_length', 'ir_min_length',
        'plastid_min_aligned_fraction', 'nupt_min_flank', 'nupt_min_plastid',
        'nupt_cluster_distance', 'iso_min_anchor',
        // annotation (M2)
        'skip_annotation', 'getorganelle_db', 'getorganelle_coverage',
        // per-platform table (conf/platforms.config) and its overrides
        'platforms',
        'mapping_preset', 'plastid_min_identity', 'assemblers', 'polisher',
        // resources
        'max_cpus', 'max_memory', 'max_time',
        // slurm (injected by conf/slurm.config; accepted always, so passing
        // one without a cluster profile is inert rather than an error)
        'slurm_queue', 'slurm_account', 'slurm_clusterOptions',
        'slurm_queue_size', 'slurm_array_size', 'require_slurm_account',
        'help',
    ]
}

// Edit distance, for "did you mean ...?".
def levenshtein(String a, String b) {
    def previous = (0..b.length()).collect { it }
    a.each { ch ->
        def current = [previous[0] + 1]
        b.eachWithIndex { other, j ->
            current << [ previous[j] + (ch == other ? 0 : 1),
                         current[j] + 1,
                         previous[j + 1] + 1 ].min()
        }
        previous = current
    }
    previous[-1]
}

// The declared parameter closest to `name`, or null when nothing is close
// enough: one edit in a short name, up to three in a long one.
def nearest_param(String name, List candidates) {
    def limit = Math.max(1, Math.min(3, (name.length() / 3) as int))
    def scored = candidates.collect { [it, levenshtein(name.toLowerCase(), it.toLowerCase())] }
    def best = scored.min { it[1] }
    (best && best[1] <= limit) ? best[0] : null
}

// True when v is a usable, strictly positive memory size (a MemoryUnit from
// the config, or a String such as '32.GB' from the command line).
def valid_memory(v) {
    try {
        new nextflow.util.MemoryUnit("${v}").toBytes() > 0
    }
    catch (Exception ignored) {
        false
    }
}


// ---- platform dispatch (PLT-*) -------------------------------------------------

// Keys every entry of params.platforms must carry (PLT-01, PLT-05).
def platform_keys() {
    ['mapping_preset', 'plastid_min_identity', 'assemblers', 'consensus',
     'polisher', 'read_type_args', 'path', 'filter']
}

// Values of the `path` and `filter` keys (PLT-05).
def implemented_paths() {
    ['long', 'short']
}

def implemented_filters() {
    ['chopper', 'length', 'none']
}

// Assemblers with a module (modules/<name>_assemble.nf). PLT-04 rejects any
// other name at startup; tests/config/platforms.bats checks that each name
// has its module and that each module is listed.
def implemented_assemblers() {
    ['flye', 'getorganelle']
}

def implemented_polishers() {
    ['medaka', 'none', 'polypolish_pypolca', 'racon']
}

def implemented_consensus() {
    ['first', 'select']
}

// minimap2 presets accepted by --mapping_preset.
def mapping_presets() {
    ['lr:hq', 'map-hifi', 'map-ont', 'map-pb', 'sr']
}

// '--assemblers flye, raven' -> ['flye', 'raven']
def split_list(v) {
    "${v}".split(',').collect { it.trim() }.findAll { it }
}

// True when a path option has no usable value (PRM-08): unset, empty, or
// given without a value, which Nextflow 25.10 passes as true and 26.x as
// the string "true".
def no_value(v) {
    v == null || v == true || "${v}".trim() in ['', 'true']
}

// True when v reads as an identity cut-off: a number in (0, 1].
def valid_identity(v) {
    def text = "${v}".toString()
    if (!(text ==~ /(0(\.\d+)?|1(\.0+)?|\.\d+)/))
        return false
    def x = text.toBigDecimal()
    x > 0 && x <= 1
}

// True when v reads as a positive integer (a config Integer or a CLI String).
def positive_int(v) {
    "${v}" ==~ /[1-9]\d*/
}

// True when v reads as a non-negative integer.
def non_negative_int(v) {
    "${v}" ==~ /\d+/
}

// True when v reads as a non-negative number (integer or decimal).
def non_negative_number(v) {
    "${v}" ==~ /(\d+(\.\d*)?|\.\d+)/
}

// The `suitable` lists of a platform entry (PLT-02): the values an override
// may take when a sample of that platform is in the samplesheet. Each key
// maps to the list of valid names it is checked against.
def suitable_lists() {
    [assemblers     : implemented_assemblers(),
     polishers      : implemented_polishers(),
     mapping_presets: mapping_presets()]
}

// Startup errors for the `suitable` map of one platform entry: missing
// lists, or names that are not a module / polisher / preset.
def suitable_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    def suitable = entry instanceof Map ? entry.suitable : null
    if (!(suitable instanceof Map))
        return ["  - ${where}: suitable lacks ${suitable_lists().keySet().join(', ')}."]
    def errors = []
    def missing = suitable_lists().keySet().findAll { !(suitable[it] instanceof List) }
    if (missing)
        errors << "  - ${where}: suitable lacks ${missing.join(', ')}."
    suitable_lists().each { key, valid ->
        def unknown = (suitable[key] instanceof List ? suitable[key] : []).findAll { !(it in valid) }
        if (unknown)
            errors << "  - ${where}: suitable.${key} names ${unknown.join(', ')} (valid: ${valid.join(', ')})."
    }
    errors
}

// PLT-02: an override must suit every platform present in the samplesheet.
// overrides: [assemblers: List or null, polisher: String or null,
// mapping_preset: String or null], already validated. rows: the parsed
// samplesheet. Returns one error line per (override, platform).
def unsuitable_overrides(Map platforms, Map overrides, List rows) {
    def checks = [
        [option: '--assemblers',     list: 'assemblers',      values: overrides.assemblers],
        [option: '--polisher',       list: 'polishers',       values: overrides.polisher != null ? [overrides.polisher] : null],
        [option: '--mapping_preset', list: 'mapping_presets', values: overrides.mapping_preset != null ? [overrides.mapping_preset] : null],
    ]
    def errors = []
    rows.collect { it.platform }.unique().each { platform ->
        def suitable = platforms[platform] instanceof Map ? platforms[platform].suitable : null
        if (!(suitable instanceof Map))
            return
        def samples = rows.findAll { it.platform == platform }.collect { it.sample }.unique()
        def who = "${samples.size() == 1 ? 'sample' : 'samples'} ${samples.join(', ')}"
        checks.each { check ->
            def allowed = suitable[check.list]
            if (check.values == null || !(allowed instanceof List))
                return
            def bad = check.values.findAll { !(it in allowed) }
            if (bad)
                errors << "  - ${check.option}: ${bad.join(', ')} ${bad.size() == 1 ? 'does' : 'do'} not suit platform ${platform} (${who}); suitable there: ${allowed.join(', ')}."
        }
    }
    errors
}

// The per-platform table after the command-line overrides (PLT-02): an
// override replaces the value in every entry, so it applies to every sample
// of the run. Returns a new map; params.platforms is left untouched.
def resolve_platforms(Map platforms, Map overrides) {
    def resolved = [:]
    platforms.each { name, entry ->
        def copy = [:] + entry
        if (overrides.mapping_preset != null)
            copy.mapping_preset = "${overrides.mapping_preset}".toString()
        if (overrides.plastid_min_identity != null)
            copy.plastid_min_identity = "${overrides.plastid_min_identity}".toBigDecimal()
        if (overrides.assemblers != null)
            copy.assemblers = split_list(overrides.assemblers)
        if (overrides.polisher != null)
            copy.polisher = "${overrides.polisher}".toString()
        resolved[name] = copy
    }
    resolved
}


// ---- samplesheet (SS-*, WF-03) ---------------------------------------------------

// Run bin/parse_samplesheet.py on the launch host, before any process
// (nf-mitonumt's D09: its errors join the aggregated startup report,
// WF-03). Returns [rows: List<Map>, errors: List<String>,
// warnings: List<String>].
def parse_samplesheet(String script, String samplesheet, boolean force_combine) {
    def command = ['python3', script]
    if (force_combine)
        command << '--force-combine'
    command << samplesheet
    def stdout = new StringBuilder()
    def stderr = new StringBuilder()
    def status = -1
    try {
        def proc = new ProcessBuilder(command).start()
        proc.waitForProcessOutput(stdout, stderr)
        status = proc.exitValue()
    }
    catch (IOException e) {
        return [rows: [], warnings: [],
                errors: ["cannot run python3 on this host to read the samplesheet (${e.message}); python3 >= 3.10 is required where Nextflow runs"]]
    }
    def lines = stderr.toString().readLines()
    def errors = lines.findAll { it.startsWith('ERROR: ') }.collect { it.substring(7) }
    def warnings = lines.findAll { it.startsWith('WARNING: ') }.collect { it.substring(9) }
    if (status != 0 && !errors)
        errors = ["the samplesheet parser failed (exit ${status}): ${stderr.toString().trim()}"]
    def rows = []
    if (status == 0) {
        def table = stdout.toString().readLines()
        def header = table[0].split('\t', -1) as List
        rows = table.drop(1).collect { line ->
            [header, line.split('\t', -1) as List].transpose().collectEntries { it }
        }
    }
    [rows: rows, errors: errors, warnings: warnings]
}

// GenBank's LOCUS date (ANN-03, D23): the run's start date in UTC,
// DD-MMM-YYYY with an English upper-case month.
def genbank_date() {
    workflow.start
        .atZoneSameInstant(java.time.ZoneOffset.UTC)
        .format(java.time.format.DateTimeFormatter.ofPattern('dd-MMM-yyyy', java.util.Locale.ENGLISH))
        .toUpperCase()
}

// Chloë runs from its image only (D05): under the conda profile without
// a container engine it cannot run (ANN-04, D22).
def chloe_runs() {
    !(workflow.profile.tokenize(',').contains('conda') && !workflow.containerEngine)
}

def chloe_image() {
    'ghcr.io/frederic-mahe/nf-plastnupt/chloe:0.1.18-1'
}

// Startup errors about --getorganelle_db (SRP-04, D25): required as soon as
// a sample takes the short path (its platform entry's path), and then a
// directory holding SeedDatabase and LabelDatabase. rows: the parsed
// samplesheet; platforms: params.platforms.
def getorganelle_db_errors(db, rows, platforms) {
    def short_samples = rows.findAll { row ->
        platforms instanceof Map && platforms[row.platform] instanceof Map
            && platforms[row.platform].path == 'short'
    }*.sample
    if (!short_samples)
        return []
    if (no_value(db))
        return ["  - 'getorganelle_db' is required: sample(s) ${short_samples.join(', ')} take the short path (GetOrganelle)."]
    def dir = file("${db}")
    if (!dir.isDirectory())
        return ["  - 'getorganelle_db' directory not found: '${db}'."]
    // GetOrganelle's -F embplant_pt reads both organelles' files (D29).
    def missing = ['SeedDatabase', 'LabelDatabase'].collectMany { sub ->
        ['embplant_pt', 'embplant_mt'].findAll { !file("${dir}/${sub}/${it}.fasta").isFile() }
            .collect { "${sub}/${it}.fasta".toString() }
    }
    if (missing)
        return ["  - 'getorganelle_db' ('${db}') lacks ${missing.join(', ')} (build it with get_organelle_config.py -a embplant_pt,embplant_mt)."]
    // BLAST version 5 files, which GetOrganelle's BLAST 2.5.0 cannot read.
    def v5 = file("${dir}/LabelDatabase").listFiles()
        .findAll { f -> f.name.endsWith('.ndb') || f.name.endsWith('.njs') }
        *.name.sort().collect { "LabelDatabase/${it}".toString() }
    v5 ? ["  - 'getorganelle_db' ('${db}') holds BLAST version 5 files (${v5.join(', ')}), which GetOrganelle's BLAST 2.5.0 cannot read: rebuild it with GetOrganelle 1.7.7.1's own get_organelle_config.py (README, GetOrganelle database)."] : []
}
