# Shared tool guards for the bats suites.
#
# Load from a test file in tests/bin/ or tests/config/:
#
#   load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
#
# then `require_tools nextflow badread` skips the current test — or, called
# from setup_file, the whole file — unless every named tool is both present
# and able to run.
#
# `command -v` only asks whether a file exists. A console script whose
# environment lost its interpreter passes it and then fails on every call,
# so each tool is also run once. The two skip messages stay distinct: "not in
# PATH" is a missing dependency, "not usable" is an installation to repair.
# (Pattern taken from nf-pore2taxa, where both cases happened.)

# The cheapest invocation that reaches a tool's real entry point and exits
# 0 when it is healthy.
tool_usable() {
    case "${1}" in
        # One dash: `nextflow --version` exits 1.
        nextflow)
            nextflow -version > /dev/null 2>&1
            ;;
        *)
            "${1}" --version > /dev/null 2>&1
            ;;
    esac
}

require_tools() {
    local tool
    for tool in "$@" ; do
        command -v "${tool}" > /dev/null 2>&1 \
            || skip "${tool} not in PATH"
        tool_usable "${tool}" \
            || skip "${tool} not usable"
    done
}
