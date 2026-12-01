# Second proof of concept on synthetic data, no iteration: select candidate
# genes by marginal correlation with the TF activities, decide the TF of a
# selected gene by the standardized multiple regression on all TF activities.
# Are there more correct TF-target pairs among the same number of candidates?
#
#   snakemake -s workflow/02_assign.smk --use-singularity -c4
#
#   raw      results/raw/02_assign/positive_control/{checks.csv,trace.json}
#            results/raw/02_assign/simulation/<condition>.{counts.csv,repair.csv,seeds.csv,meta.json}
#   summary  results/summary/02_assign/{counts_by_method,paired_diff,paired_summary,repair_summary,conditioning}.csv
#   figures  results/figures/02_assign_{paired_diff,topk_composition}.{pdf,png}
#   tables   results/tables/02_assign_summary.md
#
# The simulation only starts after the positive control has passed. The
# positive control also reads the committed raw results of workflow 01 (to
# check that the generator used here reproduces them); nothing of workflow 01
# is written.
import json

include: "common.smk"

CONFIG = 'config/02_assign.json'
CONDITIONS = [c['id'] for c in json.load(open(CONFIG))['simulation']['conditions']]
CONFIG_01 = 'config/01_poc.json'
CONDITIONS_01 = [c['id'] for c in json.load(open(CONFIG_01))['simulation']['conditions']]
RAW_01 = 'results/raw/01_poc/simulation'
RAW = 'results/raw/02_assign'
SUM = 'results/summary/02_assign'
RESULT = ['counts.csv', 'repair.csv', 'seeds.csv', 'meta.json']
SUMMARIES = ['counts_by_method', 'paired_diff', 'paired_summary', 'repair_summary', 'conditioning']
FIGURES = ['02_assign_paired_diff', '02_assign_topk_composition']
CORE = ['R/common.R', 'R/wpgsa2.R', 'R/tf_assign.R', 'R/assign_generate.R', 'R/assign_evaluate.R']

rule all:
    input:
        RAW + '/positive_control/checks.csv',
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        expand('results/figures/{name}.{ext}', name=FIGURES, ext=['pdf', 'png']),
        'results/tables/02_assign_summary.md'

rule positive_control:
    input:
        CONFIG,
        CONFIG_01,
        expand(RAW_01 + '/{condition}.metrics.csv', condition=CONDITIONS_01),
        CORE,
        'R/metrics.R',
        'R/assign_positive_control.R'
    output:
        RAW + '/positive_control/checks.csv',
        RAW + '/positive_control/trace.json'
    container:
        R_CONTAINER
    benchmark:
        'benchmarks/02_assign/positive_control.txt'
    log:
        'logs/02_assign/positive_control.log'
    shell:
        'Rscript R/assign_positive_control.R {input[0]} ' + RAW + '/positive_control {input[1]} ' + RAW_01 + ' >& {log}'

rule simulate:
    input:
        CONFIG,
        RAW + '/positive_control/checks.csv',
        CORE,
        'R/assign_simulate.R'
    output:
        expand(RAW + '/simulation/{{condition}}.{ext}', ext=RESULT)
    container:
        R_CONTAINER
    benchmark:
        'benchmarks/02_assign/simulate_{condition}.txt'
    log:
        'logs/02_assign/simulate_{condition}.log'
    shell:
        'Rscript R/assign_simulate.R {input[0]} ' + RAW + '/simulation {wildcards.condition} >& {log}'

rule summarize:
    input:
        CONFIG,
        expand(RAW + '/simulation/{condition}.{ext}', condition=CONDITIONS, ext=RESULT),
        'R/common.R',
        'R/assign_summarize.R'
    output:
        expand(SUM + '/{name}.csv', name=SUMMARIES)
    container:
        R_CONTAINER
    log:
        'logs/02_assign/summarize.log'
    shell:
        'Rscript R/assign_summarize.R {input[0]} ' + RAW + '/simulation ' + SUM + ' >& {log}'

rule figures:
    input:
        CONFIG,
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        'R/assign_figures.R'
    output:
        expand('results/figures/{name}.{ext}', name=FIGURES, ext=['pdf', 'png'])
    container:
        R_CONTAINER
    log:
        'logs/02_assign/figures.log'
    shell:
        'Rscript R/assign_figures.R {input[0]} ' + SUM + ' results/figures >& {log}'

rule report:
    input:
        CONFIG,
        RAW + '/positive_control/checks.csv',
        RAW + '/positive_control/trace.json',
        expand(RAW + '/simulation/{condition}.meta.json', condition=CONDITIONS),
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        'R/common.R',
        'R/assign_report.R'
    output:
        'results/tables/02_assign_summary.md'
    container:
        R_CONTAINER
    log:
        'logs/02_assign/report.log'
    shell:
        'Rscript R/assign_report.R {input[0]} ' + RAW + ' ' + SUM + ' {output} >& {log}'
