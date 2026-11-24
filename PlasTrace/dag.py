"""Snakemake stage DAG with immutable attempts and content-verified recovery.

The supported executor is local, optionally inside one allocated SGE job.
Every invocation schedules verification workers; native tools run only when needed.
"""
import argparse
import copy
import csv
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
from types import SimpleNamespace

from . import __version__
from .contracts import configuration_record, sha256
from .reads import qc, assemble, tool_path
from .reuse import checked_path, environment_identity
from .run import require, run, save_json
from .scan import now
from .workflow import batch_input, materialize_batch_input, verify_batch_input, inspect_attempt
from .timeouts import validate_timeouts
from .layout import (initialize, attempt_directory, next_directory, invalidate_results, publish_results,
                     retire_view, public_directory, preparation_view)


class SchedulerInterrupted(ValueError):
    pass


def launcher_path():
    return Path(__file__).resolve().parents[1] / "scripts/PlasTrace.py"


def code_identity():
    return {p.name: sha256(p) for p in Path(__file__).parent.iterdir()
            if p.suffix in {".py", ".json", ".smk"}}


def tools_for(args, stage):
    keys = {"qc": ("trim_galore",), "assemble": ("unicycler",),
            "analysis": ("classifier", "binner", "mash_executable")}[stage]
    tools = {key: tool_path(getattr(args, key)) for key in keys}
    if stage == "analysis":
        search = str(Path(tools["classifier"]).parent) + os.pathsep + os.environ.get("PATH", "")
        found = shutil.which("centrifuge", path=search)
        require(found, "Centrifuge missing from classifier environment/PATH")
        tools["centrifuge"] = str(Path(found).resolve())
    return tools


def signature(args, stage, sample, inputs, tools, environment, code):
    parameters = {"qc": ("quality", "read_min_length"),
                  "assemble": ("assembly_memory_gb", "assembly_mode", "threads"),
                  "analysis": ("species", "threads", "min_length", "plasmid_cutoff", "chromosome_cutoff",
                               "bin_threshold", "walks", "bold_sd", "repeat_sd", "walk_filter", "edge_threshold",
                               "modularity", "include_isolated", "k", "sketch_size", "threshold", "boundary")}[stage]
    result = dict(kind=stage, sample=sample, inputs=inputs, code=code,
                  parameters={k: getattr(args, k) for k in parameters},
                  tools={k: dict(path=p, sha256=sha256(p), environment=environment["tools"][k]) for k, p in tools.items()},
                  runtime={k: environment[k] for k in ("platform", "environment")},
                  dependencies_available=all(v is not None for v in environment["tools"].values()))
    if stage == "analysis":
        result["database"] = [sha256(args.database_prefix + f".{i}.cf") for i in (1, 2, 3)]
    return result


def validated(root, item):
    """Check a newly produced/reused result without claiming dependency reuse."""
    sig = {**item["signature"], "dependencies_available": True}
    receipt, reason = inspect_attempt(root, {**item, "signature": sig}, sig)
    require(receipt is not None, reason)
    return receipt


def task_key(stage, sample):
    return stage + "/" + sample


def task_path(invocation, stage, sample):
    return invocation / "tasks" / stage / (sample + ".json")


def worker(plan_path, plan_sha, stage, sample):
    plan_path = Path(plan_path).resolve()
    require(sha256(plan_path) == plan_sha, "DAG plan changed")
    plan = json.loads(plan_path.read_text(encoding="utf-8"))
    if plan.get('pipeline') == 'split-classify-bin':
        from .split_dag import worker as split_worker
        return split_worker(plan_path, plan_sha, stage, sample)
    require(code_identity() == plan["code"], "Release code changed after planning")
    require(sha256(plan["launcher"]) == plan["launcher_sha256"], "Release launcher changed after planning")
    require(sha256(plan_path.parent / "Snakefile") == plan["code"]["Dag.smk"], "Invocation rules changed after planning")
    root, invocation = Path(plan["root"]), plan_path.parent
    require(stage in {"qc", "assemble", "analysis"}, "Unknown DAG stage")
    require(sample == "cohort" if stage == "analysis" else sample in plan["rows"], "Unknown DAG sample")
    key = task_key(stage, sample)
    destination = task_path(invocation, stage, sample)
    destination.parent.mkdir(parents=True, exist_ok=True)
    require(not destination.exists(), "Worker already attempted; resume through the dag command")
    args = SimpleNamespace(**plan["args"])
    args.configuration = None
    args.input = args.samplesheet = args.reuse_from = None
    args.reuse_plan_only = False
    args.sample_id = sample if stage != "analysis" else None
    dependencies, sources = [], {}
    result = dict(stage=stage, sample_id=sample, status="running", started_at=now(), action="execute")
    save_json(destination, result)
    try:
        previous = plan["previous"].get(key)
        if stage == "qc":
            row = plan["rows"][sample]
            args.read1, args.read2 = row["read1"], row["read2"]
            sources = {row[k]: sha256(row[k]) for k in ("read1", "read2")}
            require(sources == plan["raw_hashes"][sample], "Raw reads changed since planning")
            inputs = {k: sources[row[k]] for k in ("read1", "read2")}
        else:
            upstream = [("qc", sample)] if stage == "assemble" else [("assemble", s) for s in plan["rows"]]
            products = []
            for kind, selected in upstream:
                path = task_path(invocation, kind, selected)
                digest = sha256(path)
                parent = json.loads(path.read_text(encoding="utf-8"))
                require(parent["status"] == "success", "Upstream stage failed")
                record = validated(root, parent["item"])
                dependencies.append((path, digest, parent["item"]))
                products.append((selected, record["products"]))
                if parent["action"] != "reuse":
                    previous = None
            if stage == "assemble":
                args.read1, args.read2 = products[0][1]["read1"], products[0][1]["read2"]
                inputs = {k: sha256(getattr(args, k)) for k in ("read1", "read2")}
            else:
                args.read1 = args.read2 = None
                table = invocation / "cohort.tsv"
                with table.open("x", encoding="utf-8", newline="") as handle:
                    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                    writer.writerow(["sample_id", "assembly_gfa"])
                    writer.writerows((s, p["gfa"]) for s, p in products)
                args.samplesheet = str(table)
                inputs = [{"sample_id": s, "sha256": sha256(p["gfa"])} for s, p in products]
        tools = tools_for(args, stage)
        environment = environment_identity(tools)
        require(tools == {k: plan["executables"][k] for k in tools}, "Tool paths changed after planning")
        require(all(sha256(p) == plan["tool_hashes"][p] for p in tools.values()), "Tool content changed after planning")
        planned_environment = {**plan["environment"], "tools": {k: plan["environment"]["tools"][k] for k in tools}}
        require(environment == planned_environment, "Dependency identity changed after planning")
        if stage == "analysis":
            require(all(sha256(p) == h for p, h in plan["database_hashes"].items()), "Database changed after planning")
        sig = signature(args, stage, sample, inputs, tools, environment, plan["code"])
        record, reason = inspect_attempt(root, previous, sig)
        result["reason"] = reason
        if record is not None:
            item = previous
            result["action"] = "reuse"
        else:
            if stage == "analysis" and previous and previous.get("status") == "success":
                source = checked_path(root, previous["directory"])
                if (source / "run.json").is_file() and sha256(source / "run.json") == previous.get("receipt_sha256"):
                    args.reuse_from = str(source)
            directory = attempt_directory(root, stage, sample)
            if stage != 'analysis':
                retire_view(root, public_directory(stage, sample))
            args.output = str(root / directory)
            if stage == 'analysis':
                args._layout_root = str(root)
            item = dict(directory=directory, signature=sig, status="running",
                        receipt="run.json" if stage == "analysis" else "stage.json")
            result["item"] = item
            save_json(destination, result)
            ok, record = {"qc": qc, "assemble": assemble, "analysis": run}[stage](args)
            item["status"] = "success" if ok else "failed"
            item["receipt_sha256"] = sha256(Path(args.output) / item["receipt"])
            if stage != 'analysis' and not ok:
                preparation_view(root, stage, sample, Path(args.output), record)
            require(ok, str(record["issues"]))
        result["item"] = item
        validated(root, item)
        if stage != 'analysis':
            preparation_view(root, stage, sample, root / item['directory'], record)
        for path, digest, upstream in dependencies:
            require(sha256(path) == digest, "Upstream worker record changed")
            validated(root, upstream)
        require(all(sha256(p) == h for p, h in sources.items()), "Raw reads changed during execution")
        require(environment_identity(tools) == environment, "Dependency environment changed during stage")
        require(signature(args, stage, sample, inputs, tools, environment, code_identity()) == sig,
                "Code, tool or database changed during stage")
        require(sha256(plan_path) == plan_sha, "DAG plan changed during stage")
        result.update(status="success", finished_at=now())
        save_json(destination, result)
        marker = invocation / "markers" / stage / (sample + ".done")
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.write_text(sha256(destination) + "\n", encoding="ascii")
        return 0
    except (OSError, ValueError, KeyError, TypeError, EOFError) as error:
        result.update(status="failed", error=str(error), finished_at=now())
        if result.get("item"):
            result["item"]["status"] = "failed"
        save_json(destination, result)
        print(f"{key}: {error}", file=sys.stderr)
        return 2


def worker_main(argv):
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan", required=True)
    parser.add_argument("--plan-sha256", required=True)
    parser.add_argument("--stage", required=True)
    parser.add_argument("--sample", required=True)
    args = parser.parse_args(argv)
    return worker(args.plan, args.plan_sha256, args.stage, args.sample)


def snakemake_info(value):
    executable = tool_path(value)
    try:
        result = subprocess.run([executable, "--version"], capture_output=True, text=True, timeout=30, check=True)
    except subprocess.SubprocessError as error:
        raise ValueError(f"Cannot check Snakemake version: {error}") from error
    require(result.stdout.strip() == "9.27.0", "DAG adapter currently requires installed Snakemake 9.27.0")
    return executable


def execute_scheduler(argv, invocation):
    with (invocation / "snakemake.stdout").open("wb") as stdout, (invocation / "snakemake.stderr").open("wb") as stderr:
        process = subprocess.Popen(argv, stdout=stdout, stderr=stderr, start_new_session=os.name == "posix")
        try:
            return process.wait()
        except BaseException as error:
            try:
                if os.name == "posix":
                    os.killpg(process.pid, signal.SIGTERM)
                else:
                    process.terminate()
                try:
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    if os.name == "posix":
                        os.killpg(process.pid, signal.SIGKILL)
                    else:
                        process.kill()
                    process.wait()
            finally:
                # Native tools may have their own process groups. Preserve the
                # lock until the operator confirms all allocation work stopped.
                raise SchedulerInterrupted("Scheduler interrupted; lock retained. Confirm all workers/tools stopped before recovery") from error


def dag(args):
    if getattr(args,'split_stages',False):
        from .split_dag import dag as split_dag
        return split_dag(args)
    require(getattr(args,'entry_stage','reads')=='reads','GFA DAG entry requires --split-stages --entry-stage assembly')
    require(args.workflow_target != "matrix" or (args.species and args.database_prefix), "Matrix needs species/database")
    validate_timeouts(args)
    for key in ("cores", "memory_mb", "qc_memory_mb", "assembly_memory_mb", "analysis_memory_mb", "threads", "assembly_memory_gb"):
        require(type(getattr(args, key)) is int and getattr(args, key) > 0, key + " must be positive")
    require(args.threads <= args.cores, "threads exceeds allocated DAG cores")
    require(args.assembly_memory_mb >= args.assembly_memory_gb * 1024 + 512,
            "Assembly memory reservation must include SPAdes budget plus at least 512 MB overhead")
    stages = ["qc", "assemble"] + (["analysis"] if args.workflow_target == "matrix" else [])
    memory = {"qc": args.qc_memory_mb, "assemble": args.assembly_memory_mb, "analysis": args.analysis_memory_mb}
    require(max(memory[s] for s in stages) <= args.memory_mb, "A stage exceeds total DAG memory budget")
    if os.environ.get("JOB_ID"):
        require(args.cores <= int(os.environ.get("NSLOTS", "1")), "DAG cores exceeds SGE NSLOTS")
    root = Path(args.output).resolve()
    rows, sheet_hash, source, payload = batch_input(args, root)
    require(not any(Path(row[k]).is_relative_to(root) for row in rows for k in ("read1", "read2")), "Keep raw reads outside DAG output")
    executable = snakemake_info(args.snakemake)
    configuration_record(args)
    if root.exists():
        require(args.resume and (root / "dag.json").is_file(), "Existing output requires --resume and dag.json")
    else:
        require(not args.resume, "Cannot resume missing DAG output")
        root.mkdir(parents=True)
    initialize(root, args.resume)
    lock = root / ".dag.lock"
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as error:
        raise ValueError("DAG locked; confirm all workers have stopped before removing a stale lock") from error
    with os.fdopen(descriptor, "w") as handle:
        handle.write(str(os.getpid()))
    try:
        materialize_batch_input(args, root, source, payload)
        return drive(args, rows, root, sheet_hash, executable, memory, source, payload is not None)
    finally:
        if not getattr(args, "_keep_dag_lock", False):
            lock.unlink(missing_ok=True)


def drive(args, rows, root, sheet_hash, executable, memory, source, automatic):
    state_path = root / "dag.json"
    state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.exists() else dict(format=1, kind="dag", cache={}, history=[])
    require(state.get("format") == 1 and state.get("kind") == "dag", "Unsupported DAG state")
    # Recover worker records from an interrupted invocation before starting a new one.
    if state.get("invocation"):
        old = checked_path(root, state["invocation"])
        for path in (old / "tasks").glob("*/*.json"):
            record = json.loads(path.read_text(encoding="utf-8"))
            if record.get("item"):
                item = copy.deepcopy(record["item"])
                if record["status"] != "success":
                    item["status"] = "failed"
                state["cache"][task_key(record["stage"], record["sample_id"])] = item
    invocation = root / next_directory(root, 'logs', 'invocation', create=True)
    state.update(status="running", output_layout=2, exit_code=None, matrix=None, issues=[], decisions=[], software_version=__version__,
                 started_at=now(), finished_at=None, invocation=invocation.relative_to(root).as_posix(),
                 selected_samples=[r["sample_id"] for r in rows], configuration=configuration_record(args),
                 limitations=["Local Snakemake executor inside one allocation; no cross-node SGE executor",
                              "Classification/binning/Mash/network remain one cohort analysis rule",
                              "Verification workers run every invocation; native tool reuse requires content/dependency identity"])
    save_json(state_path, state)
    expected = [(s, row["sample_id"]) for row in rows for s in ("qc", "assemble")]
    if args.workflow_target == "matrix":
        expected.append(("analysis", "cohort"))
    try:
        invalidate_results(root, invocation)
        raw = {r["sample_id"]: {r[k]: sha256(r[k]) for k in ("read1", "read2")} for r in rows}
        executables = {}
        for stage in ("qc", "assemble", "analysis") if args.workflow_target == "matrix" else ("qc", "assemble"):
            executables.update(tools_for(args, stage))
        environment = environment_identity(executables)
        tool_hashes = {p: sha256(p) for p in executables.values()}
        database_hashes = ({args.database_prefix + f".{i}.cf": sha256(args.database_prefix + f".{i}.cf") for i in (1, 2, 3)}
                           if args.workflow_target == "matrix" else {})
        launcher = launcher_path().resolve()
        plan = dict(format=1, root=str(root), args=vars(args), rows={r["sample_id"]: r for r in rows},
                    raw_hashes=raw, previous=state["cache"], code=code_identity(), python=sys.executable,
                    launcher=str(launcher), launcher_sha256=sha256(launcher), memory=memory,
                    executables=executables, environment=environment, tool_hashes=tool_hashes, database_hashes=database_hashes)
        plan_path = invocation / "plan.json"
        save_json(plan_path, plan)
        plan_hash = sha256(plan_path)
        snakefile = invocation / "Snakefile"
        shutil.copyfile(Path(__file__).with_name("Dag.smk"), snakefile)
        argv = [executable, "--snakefile", str(snakefile), "--directory", str(invocation),
                "--executor", "local", "--cores", str(args.cores), "--resources", f"mem_mb={args.memory_mb}",
                "--set-resource-scopes", "mem_mb=global", "--scheduler", "greedy", "--keep-going",
                "--config", f"plan={plan_path}", f"plan_sha256={plan_hash}"]
        state["scheduler_command"] = argv
        save_json(state_path, state)
        rc = execute_scheduler(argv, invocation)
        require(rc == 0, f"Snakemake exited {rc}; inspect {invocation / 'snakemake.stderr'}")
        require(code_identity() == plan["code"] and sha256(launcher) == plan["launcher_sha256"], "Release changed during DAG")
        require(sha256(snakefile) == plan["code"]["Dag.smk"], "Invocation rules changed during DAG")
        require(sha256(plan_path) == plan_hash, "DAG plan changed during execution")
        verify_batch_input(args, root, source, sheet_hash, automatic)
        require(all(sha256(p) == h for files in raw.values() for p, h in files.items()), "Raw reads changed during DAG")
        require(environment_identity(executables) == environment, "Dependency environment changed during DAG")
        require(all(sha256(p) == h for p, h in {**tool_hashes, **database_hashes}.items()), "Tool/database changed during DAG")
        configuration_record(args)
    except (OSError, ValueError, TypeError, KeyError, subprocess.SubprocessError, KeyboardInterrupt) as error:
        if isinstance(error, (SchedulerInterrupted, KeyboardInterrupt)):
            args._keep_dag_lock = True
        state["issues"].append(dict(severity="error", code="dag_failed", message=str(error) or "Interrupted"))
    for stage, sample in expected:
        path = task_path(invocation, stage, sample)
        try:
            require(path.is_file(), "Not executed because upstream failed or scheduler stopped")
            result = json.loads(path.read_text(encoding="utf-8"))
            state["decisions"].append(result)
            if result.get("item"):
                state["cache"][task_key(stage, sample)] = result["item"]
            require(result["status"] == "success", result.get("error", "Worker incomplete"))
            marker = invocation / "markers" / stage / (sample + ".done")
            require(marker.read_text(encoding="ascii").strip() == sha256(path), "Missing/changed completion marker")
            validated(root, result["item"])
        except (OSError, ValueError, TypeError, KeyError) as error:
            state["issues"].append(dict(severity="error", sample_id=sample, code=stage + "_incomplete", message=str(error)))
    success = not state["issues"]
    if success and args.workflow_target == "matrix":
        try:
            item = state['cache']['analysis/cohort']
            analysis = validated(root, item)
            preparation = [(sample, stage, state['cache'][task_key(stage, sample)]['directory'],
                            validated(root, state['cache'][task_key(stage, sample)]))
                           for stage, sample in expected if stage != 'analysis']
            publish_results(root, root / item['directory'], analysis, preparation)
            state['matrix'] = 'results/cluster_isolate_bin_derived.tsv'
        except (OSError, ValueError, KeyError, TypeError) as error:
            success = False
            state['issues'].append(dict(severity='error', code='publication_failed', message=str(error)))
    state.update(status="success" if success else "failed", exit_code=0 if success else 2, finished_at=now())
    state["history"].append(dict(invocation=state["invocation"], status=state["status"], finished_at=state["finished_at"]))
    save_json(invocation / "result.json", state)
    save_json(state_path, state)
    return success, state
