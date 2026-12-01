#!/usr/bin/env bash
# Third PoC (choosing conditions from estimated TF activities): positive
# control, simulation of three scenarios, summary, figures.
# Thin wrapper around workflow/03_condition.smk (see there for outputs);
# extra arguments go to snakemake, e.g. `--forceall` or `-n`.
. "$(dirname "$0")/_snakemake.sh"
run_workflow workflow/03_condition.smk "$@"
