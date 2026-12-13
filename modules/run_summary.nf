// The run summary (RPT-02, D24): bin/run_summary.py gathers the sample
// rows into <outdir>/pipeline_info/summary.tsv, one row per samplesheet
// sample, a failed sample's row with status "failed".
//
// Standard-library Python: it runs for real under -stub-run (STB-01
// exempt).

process RUN_SUMMARY {
    label 'process_single'

    conda "${moduleDir}/envs/run_summary.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/pipeline_info" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    path samples
    path summaries, stageAs: 'summaries/*'

    output:
    path 'summary.tsv', emit: summary
    path 'versions.tsv', emit: versions

    script:
    """
    args=()
    for f in summaries/* ; do
        if [ -e "\$f" ] ; then
            args+=(--summary "\$f")
        fi
    done
    run_summary.py --samples ${samples} "\${args[@]}" --out summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    args=()
    for f in summaries/* ; do
        if [ -e "\$f" ] ; then
            args+=(--summary "\$f")
        fi
    done
    run_summary.py --samples ${samples} "\${args[@]}" --out summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
