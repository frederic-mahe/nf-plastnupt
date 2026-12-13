// Fail a sample the workflow stopped (RCR-05, ASM-03): print
// `ERROR: <sample>: <reason>` on stderr and exit 1. The task's failure is
// ignored like any per-sample failure, and `workflow.failOnIgnore` makes
// the run exit non-zero (WF-04, WF-05).
//
// No external tool: it runs the same under -stub-run; the stub: block is
// there so the stub-run checks see one.

process SAMPLE_FAILED {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/sample_failed.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), val(reason)

    script:
    """
    echo "ERROR: ${meta.id}: ${reason}" >&2
    exit 1
    """

    stub:
    """
    echo "ERROR: ${meta.id}: ${reason}" >&2
    exit 1
    """
}
