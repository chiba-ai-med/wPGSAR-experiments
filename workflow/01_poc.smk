# First proof of concept of wPGSA2 on synthetic data: numerical verification
# of the update rule, then a simulation of what iterating the update buys.
#
#   snakemake -s workflow/01_poc.smk --use-singularity -c4
#
#   raw      results/raw/01_poc/positive_control/{checks.csv,trace.json}
#            results/raw/01_poc/simulation/<condition>.{metrics.csv,meta.json}
#   summary  results/summary/01_poc/{metrics_by_seed,by_iteration,paired_diff,paired_summary}.csv
#   figures  results/figures/01_poc_{paired_diff,by_iteration}.{pdf,png}
#   tables   results/tables/01_poc_summary.md
#
# The simulation only starts after the positive control has passed:
# R/positive_control.R exits with an error if any check fails.
import json

include: "common.smk"

CONFIG = 'config/01_poc.json'
CONDITIONS = [c['id'] for c in json.load(open(CONFIG))['simulation']['conditions']]
RAW = 'results/raw/01_poc'
SUM = 'results/summary/01_poc'
SUMMARIES = ['metrics_by_seed', 'by_iteration', 'paired_diff', 'paired_summary']
FIGURES = ['01_poc_paired_diff', '01_poc_by_iteration']
CORE = ['R/common.R', 'R/wpgsa2.R']

rule all:
    input:
        RAW + '/positive_control/checks.csv',
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        expand('results/figures/{name}.{ext}', name=FIGURES, ext=['pdf', 'png']),
        'results/tables/01_poc_summary.md'

rule positive_control:
    input:
        CONFIG,
        CORE,
        'R/wpgsa2_naive.R',
        'R/positive_control.R'
    output:
        RAW + '/positive_control/checks.csv',
        RAW + '/positive_control/trace.json'
    container:
        R_CONTAINER
    benchmark:
        'benchmarks/01_poc/positive_control.txt'
    log:
        'logs/01_poc/positive_control.log'
    shell:
        'Rscript R/positive_control.R {input[0]} ' + RAW + '/positive_control >& {log}'

rule simulate:
    input:
        CONFIG,
        RAW + '/positive_control/checks.csv',
        CORE,
        'R/metrics.R',
        'R/simulate.R'
    output:
        RAW + '/simulation/{condition}.metrics.csv',
        RAW + '/simulation/{condition}.meta.json'
    container:
        R_CONTAINER
    benchmark:
        'benchmarks/01_poc/simulate_{condition}.txt'
    log:
        'logs/01_poc/simulate_{condition}.log'
    shell:
        'Rscript R/simulate.R {input[0]} ' + RAW + '/simulation {wildcards.condition} >& {log}'

rule summarize:
    input:
        CONFIG,
        expand(RAW + '/simulation/{condition}.metrics.csv', condition=CONDITIONS),
        'R/common.R',
        'R/summarize.R'
    output:
        expand(SUM + '/{name}.csv', name=SUMMARIES)
    container:
        R_CONTAINER
    log:
        'logs/01_poc/summarize.log'
    shell:
        'Rscript R/summarize.R {input[0]} ' + RAW + '/simulation ' + SUM + ' >& {log}'

rule figures:
    input:
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        'R/figures.R'
    output:
        expand('results/figures/{name}.{ext}', name=FIGURES, ext=['pdf', 'png'])
    container:
        R_CONTAINER
    log:
        'logs/01_poc/figures.log'
    shell:
        'Rscript R/figures.R ' + SUM + ' results/figures >& {log}'

rule report:
    input:
        CONFIG,
        RAW + '/positive_control/checks.csv',
        expand(RAW + '/simulation/{condition}.meta.json', condition=CONDITIONS),
        expand(SUM + '/{name}.csv', name=SUMMARIES),
        'R/common.R',
        'R/report.R'
    output:
        'results/tables/01_poc_summary.md'
    container:
        R_CONTAINER
    log:
        'logs/01_poc/report.log'
    shell:
        'Rscript R/report.R {input[0]} ' + RAW + ' ' + SUM + ' {output} >& {log}'
