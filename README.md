# wPGSAR-experiments

Experiments around [wPGSAR](https://github.com/chiba-ai-med/wPGSAR). The
package itself (`../wPGSAR`) is not modified or loaded from here.

## 01_poc: first proof of concept of wPGSA2 (synthetic data only)

Question: given a known TF–target network and an expression matrix, does
iterating a network update recover hidden targets better than one weighted
correlation with the known targets, without pulling in the targets of another
TF? `wPGSA2()` (`R/wpgsa2.R`) is an experimental R function with a fixed
update rule; it is not part of the package and no real data are used.

Result: `results/tables/01_poc_summary.md` (written by the workflow).

## 02_assign: correlation selects, multiple regression assigns (synthetic data only)

Question: when candidate genes are selected by their marginal correlation with
the TF activities and the TF of each selected gene is decided by the
standardized multiple regression on all TF activities, are there more correct
TF–target pairs among the same number of reported candidates? No iteration.
This is a different task from 01 (assign a gene to one TF vs rank genes per
TF); the numbers of the two are not comparable. `tf_assign()` is in
`R/tf_assign.R`.

Result: `results/tables/02_assign_summary.md`, report `docs/02_assign_report.md`.

## 03_condition: choosing conditions from estimated TF activities (synthetic data only)

Question: using only the TF activities estimated from the known targets, can
the experimental conditions that help to tell apart confusable TFs be chosen?
Base condition plus 2 of 6 candidate conditions (90 samples for every method);
shared-coefficient assignment of 30 fixed candidate genes; conditions chosen
from independent pilots by the largest mean pairwise activity correlation.
`shared_assign()` and `condition_J()` are in `R/condition_select.R`.

Result: `results/tables/03_condition_summary.md`, report `docs/03_condition_report.md`.

## Layout

```
config/      pins.env (container image digest), NN_*.json (all run conditions, fixed before the run)
R/           wpgsa2.R (wPGSA2), wpgsa2_naive.R (independent for-loop reference), metrics.R,
             positive_control.R, simulate.R, summarize.R, figures.R, report.R, common.R (01);
             tf_assign.R, assign_*.R (02); condition_*.R (03)
workflow/    one Snakefile per stage (NN_*.smk), common.smk
scripts/     thin wrappers around the workflows
docs/        NN_*_report.md (PoC reports, Japanese, self-contained)
results/     raw/ (per-run output), summary/ (derived CSV), tables/ (derived Markdown), figures/
```

Every file under `results/` is written by a script; nothing there is edited by
hand. `results/raw/NN_*` and `results/summary/NN_*` belong to
`workflow/NN_*.smk`.

## Reproducing

Requirements: Linux, Snakemake >= 8.10 and Singularity (both from
`environment.yml`), network access to pull the container image. R is not taken
from the host: every computation runs inside the image referenced by digest
in `config/pins.env`.

```sh
conda env create -f environment.yml   # Snakemake 8.10.0 + Singularity 3.8.6
conda activate snakemake
bash scripts/01_poc.sh -n             # dry run
bash scripts/01_poc.sh                # positive control -> simulation -> tables, figures, summary (~1 min after the image pull)
bash scripts/02_assign.sh             # same for the second PoC; reads (never writes) results/raw/01_poc
bash scripts/03_condition.sh          # same for the third PoC
```

In each workflow the simulation starts only after its positive control
(`results/raw/NN_*/positive_control/checks.csv`) has passed.
