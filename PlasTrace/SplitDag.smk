import json
from pathlib import Path

PLAN_PATH = str(Path(config['plan']).resolve())
PLAN_SHA = config['plan_sha256']
PLAN = json.loads(Path(PLAN_PATH).read_text(encoding='utf-8'))
PYTHON, LAUNCHER = PLAN['python'], PLAN['launcher']
SAMPLES = list(PLAN['rows'])
BIN_STAGE = 'import_bins' if PLAN['entry_stage'] == 'bins' else 'bin'
SAMPLE_TARGETS = expand('markers/' + BIN_STAGE + '/{sample}.done', sample=SAMPLES)
TARGETS = ['markers/analysis/cohort.done'] if PLAN.get('finalize', True) else SAMPLE_TARGETS

rule all:
    input: TARGETS

rule qc:
    input:
        r1=lambda wc: PLAN['rows'][wc.sample]['read1'],
        r2=lambda wc: PLAN['rows'][wc.sample]['read2']
    output: 'markers/qc/{sample}.done'
    threads: 1
    resources: mem_mb=PLAN['memory']['qc']
    shell: '{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage qc --sample {wildcards.sample:q}'

rule assemble:
    input: 'markers/qc/{sample}.done'
    output: 'markers/assemble/{sample}.done'
    threads: PLAN['args']['threads']
    resources: mem_mb=PLAN['memory']['assemble']
    shell: '{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage assemble --sample {wildcards.sample:q}'

rule classify:
    input: lambda wc: PLAN['rows'][wc.sample]['assembly_gfa'] if PLAN['entry_stage']=='assembly' else 'markers/assemble/'+wc.sample+'.done'
    output: 'markers/classify/{sample}.done'
    threads: PLAN['args']['threads']
    resources: mem_mb=PLAN['memory']['analysis']
    shell: '{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage classify --sample {wildcards.sample:q}'

rule bin:
    input: lambda wc: list(PLAN['raw_hashes'][wc.sample]) if PLAN['entry_stage']=='classification' else 'markers/classify/'+wc.sample+'.done'
    output: 'markers/bin/{sample}.done'
    # gplasCC 1.0.1 has no multithreading option; its -t is a prediction threshold.
    threads: 1
    resources: mem_mb=PLAN['memory']['analysis']
    shell: '{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage bin --sample {wildcards.sample:q}'

rule import_bins:
    input: lambda wc: list(PLAN['raw_hashes'][wc.sample])
    output: 'markers/import_bins/{sample}.done'
    threads: 1
    resources: mem_mb=PLAN['memory']['analysis']
    shell: '{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage import_bins --sample {wildcards.sample:q}'

rule analysis:
    input: SAMPLE_TARGETS
    output: 'markers/analysis/cohort.done'
    threads: PLAN['args']['threads']
    resources: mem_mb=PLAN['memory']['analysis']
    shell: '{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage analysis --sample cohort'
