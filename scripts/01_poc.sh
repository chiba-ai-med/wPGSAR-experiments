#!/usr/bin/env bash
# wPGSA2 proof of concept: positive control, simulation, summary, figures.
# Thin wrapper around workflow/01_poc.smk (see there for outputs);
# extra arguments go to snakemake, e.g. `--forceall` or `-n`.
. "$(dirname "$0")/_snakemake.sh"
run_workflow workflow/01_poc.smk "$@"
