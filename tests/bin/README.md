# bats tests for bin/*.sh

One `<helper>.bats` per shell script in `bin/`. None yet: every
`bin/` helper of M0 is Python (tests in `tests/python/`). The directory
is kept so that `bats tests/bin/ tests/config/` (run_all.sh, CI) works
from a fresh clone.
