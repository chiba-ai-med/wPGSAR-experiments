#!/usr/bin/env bash
# Second PoC (correlation selects, multiple regression assigns): positive
# control, 3-TF simulation, summary, figures.
# Thin wrapper around workflow/02_assign.smk (see there for outputs);
# extra arguments go to snakemake, e.g. `--forceall` or `-n`.
. "$(dirname "$0")/_snakemake.sh"
run_workflow workflow/02_assign.smk "$@"
