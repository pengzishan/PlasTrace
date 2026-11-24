import json
from pathlib import Path

PLAN_PATH = str(Path(config["plan"]).resolve())
PLAN_SHA = config["plan_sha256"]
PLAN = json.loads(Path(PLAN_PATH).read_text(encoding="utf-8"))
PYTHON = PLAN["python"]
LAUNCHER = PLAN["launcher"]
SAMPLES = list(PLAN["rows"])
TARGET = PLAN["args"]["workflow_target"]

rule all:
    input:
        ["markers/analysis/cohort.done"] if TARGET == "matrix" else expand("markers/assemble/{sample}.done", sample=SAMPLES)

rule qc:
    input:
        r1=lambda wc: PLAN["rows"][wc.sample]["read1"],
        r2=lambda wc: PLAN["rows"][wc.sample]["read2"]
    output:
        "markers/qc/{sample}.done"
    threads: 1
    resources:
        mem_mb=PLAN["memory"]["qc"]
    shell:
        "{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage qc --sample {wildcards.sample:q}"

rule assemble:
    input:
        "markers/qc/{sample}.done"
    output:
        "markers/assemble/{sample}.done"
    threads: PLAN["args"]["threads"]
    resources:
        mem_mb=PLAN["memory"]["assemble"]
    shell:
        "{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage assemble --sample {wildcards.sample:q}"

rule analysis:
    input:
        expand("markers/assemble/{sample}.done", sample=SAMPLES)
    output:
        "markers/analysis/cohort.done"
    threads: PLAN["args"]["threads"]
    resources:
        mem_mb=PLAN["memory"]["analysis"]
    shell:
        "{PYTHON:q} {LAUNCHER:q} _dag-worker --plan {PLAN_PATH:q} --plan-sha256 {PLAN_SHA:q} --stage analysis --sample cohort"
