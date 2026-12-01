# Third proof of concept on synthetic data: can the conditions that help to
# tell apart confusable TFs be chosen from the TF activities estimated from
# the known targets alone? Base condition + 2 of 6 candidate conditions,
# shared-coefficient assignment of K fixed candidate genes.
#
#   snakemake -s workflow/03_condition.smk --use-singularity -c4
#
#   raw      results/raw/03_condition/positive_control/{checks.csv,trace.json}
#            results/raw/03_condition/simulation/<scenario>.{sets.csv,methods.csv,seeds.csv,meta.json}
#   summary  results/summary/03_condition/{methods_summary,paired_diff,paired_summary,set_table,selection}.csv
#   figures  results/figures/03_condition_{paired_diff,sets}.{pdf,png}
#   tables   results/tables/03_condition_summary.md
#
# The simulation only starts after the positive control has passed. Reuses
# R/tf_assign.R and R/assign_generate.R of workflow 02 without changing them.
import json

include: "common.smk"

CONFIG = 'config/03_condition.json'
SCENARIOS = [s['id'] for s in json.load(open(CONFIG))['simulation']['scenarios']]
RAW = 'results/raw/03_condition'
SUM = 'results/summary/03_condition'
RESULT = ['sets.csv', 'methods.csv', 'seeds.csv', 'meta.json']
SUMMARIES = ['methods_summary', 'paired_diff', 'paired_summary', 'set_table', 'selection']
FIGURES = ['03_condition_paired_diff', '03_condition_sets']
CORE = ['R/common.R', 'R/wpgsa2.R', 'R/tf_assign.R', 'R/assign_generate.R', 'R/condition_generate.R', 'R/condition_select.R']

rule all:
    input:
        RAW + '/positive_control/checks.csv',
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        expand('results/figures/{name}.{ext}', name=FIGURES, ext=['pdf', 'png']),
        'results/tables/03_condition_summary.md'

rule positive_control:
    input:
        CONFIG,
        CORE,
        'R/condition_positive_control.R'
    output:
        RAW + '/positive_control/checks.csv',
        RAW + '/positive_control/trace.json'
    container:
        R_CONTAINER
    benchmark:
        'benchmarks/03_condition/positive_control.txt'
    log:
        'logs/03_condition/positive_control.log'
    shell:
        'Rscript R/condition_positive_control.R {input[0]} ' + RAW + '/positive_control >& {log}'

rule simulate:
    input:
        CONFIG,
        RAW + '/positive_control/checks.csv',
        CORE,
        'R/condition_simulate.R'
    output:
        expand(RAW + '/simulation/{{scenario}}.{ext}', ext=RESULT)
    container:
        R_CONTAINER
    benchmark:
        'benchmarks/03_condition/simulate_{scenario}.txt'
    log:
        'logs/03_condition/simulate_{scenario}.log'
    shell:
        'Rscript R/condition_simulate.R {input[0]} ' + RAW + '/simulation {wildcards.scenario} >& {log}'

rule summarize:
    input:
        CONFIG,
        expand(RAW + '/simulation/{scenario}.{ext}', scenario=SCENARIOS, ext=RESULT),
        'R/common.R',
        'R/condition_summarize.R'
    output:
        expand(SUM + '/{name}.csv', name=SUMMARIES)
    container:
        R_CONTAINER
    log:
        'logs/03_condition/summarize.log'
    shell:
        'Rscript R/condition_summarize.R {input[0]} ' + RAW + '/simulation ' + SUM + ' >& {log}'

rule figures:
    input:
        CONFIG,
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        'R/condition_figures.R'
    output:
        expand('results/figures/{name}.{ext}', name=FIGURES, ext=['pdf', 'png'])
    container:
        R_CONTAINER
    log:
        'logs/03_condition/figures.log'
    shell:
        'Rscript R/condition_figures.R {input[0]} ' + SUM + ' results/figures >& {log}'

rule report:
    input:
        CONFIG,
        RAW + '/positive_control/checks.csv',
        RAW + '/positive_control/trace.json',
        expand(RAW + '/simulation/{scenario}.meta.json', scenario=SCENARIOS),
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        'R/common.R',
        'R/condition_report.R'
    output:
        'results/tables/03_condition_summary.md'
    container:
        R_CONTAINER
    log:
        'logs/03_condition/report.log'
    shell:
        'Rscript R/condition_report.R {input[0]} ' + RAW + ' ' + SUM + ' {output} >& {log}'
