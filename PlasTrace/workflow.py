"""Resumable batch driver. Immutable attempts; single-job sequential scheduling."""
import copy
import csv
import hashlib
import io
import json
import os
import shutil
from pathlib import Path

from . import __version__
from .contracts import configuration_record, sha256, valid_id
from .reads import qc, assemble, tool_path
from .reuse import environment_identity, checked_path, verify_outputs
from .run import run, save_json, require
from .scan import now, discover_reads
from .timeouts import validate_timeouts
from .layout import (initialize, sample_names, attempt_directory, next_directory,
                     artifact_root, invalidate_results, publish_results,
                     retire_view, public_directory, preparation_view)


def cohort(path):
    path = Path(path).resolve()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        require(reader.fieldnames == ["sample_id", "read1", "read2"],
                "Workflow sheet requires exactly sample_id,read1,read2 TSV columns")
        rows = list(reader)
    require(rows, "Empty workflow sheet")
    used_ids, used_files = set(), set()
    for row in rows:
        require(None not in row and all(row.values()), "Incomplete workflow sheet row")
        sample = row["sample_id"]
        require(valid_id(sample) and sample != "cluster_id" and sample not in used_ids,
                "Invalid or duplicate workflow sample ID")
        used_ids.add(sample)
        for role in ("read1", "read2"):
            p = (path.parent / row[role]).resolve()
            require(p not in used_files, "Read file assigned to multiple mates/samples")
            used_files.add(p)
            row[role] = str(p)
    sample_names([r['sample_id'] for r in rows])
    return rows


def batch_input(args, root):
    """Resolve exactly one input source before creating output or starting tools."""
    require(bool(args.input) != bool(args.samplesheet), "Specify exactly one FASTQ directory --input or --samplesheet")
    require(not any((args.read1, args.read2, args.sample_id, args.reuse_from, args.reuse_plan_only)),
            "Batch input cannot be combined with single-sample inputs or --reuse-from")
    if args.samplesheet:
        require(not args.select_samples, "--select-samples is only supported with --input")
        source = Path(args.samplesheet).resolve()
        require(not source.is_relative_to(root), "Keep source samplesheet outside workflow directory")
        digest = sha256(source)
        rows = cohort(source)
        require(sha256(source) == digest, "Samplesheet changed while reading")
        return rows, digest, source, None
    source = Path(args.input).resolve()
    require(source.is_dir(), "FASTQ input must be an existing directory")
    require(not root.is_relative_to(source) and not source.is_relative_to(root),
            "Keep FASTQ input and workflow output in separate directories")
    found, issues = {}, []
    discover_reads(source, found, issues)
    if args.select_samples:
        requested = args.select_samples.split(",")
        require(all(valid_id(s) for s in requested) and len(requested) == len(set(requested)),
                "--select-samples must contain unique comma-separated sample IDs")
        missing = sorted(set(requested) - set(found))
        require(not missing, "Selected samples not found: " + ", ".join(missing))
        found = {s: found[s] for s in requested}
        issues = [i for i in issues if i["sample_id"] is None or i["sample_id"] in found]
    require(not issues, "FASTQ discovery failed: " + "; ".join(i["message"] for i in issues))
    require(found, "No paired FASTQ files found in input directory")
    rows, used = [], set()
    for sample, data in sorted(found.items()):
        require(sample != "cluster_id", "Reserved sample ID: cluster_id")
        files = data["files"]
        require(len(files["read1"]) == len(files["read2"]) == 1,
                f"{sample}: expected exactly one R1 and one R2; missing or multiple files")
        read1, read2 = (str(files[role][0].resolve()) for role in ("read1", "read2"))
        require(read1 != read2 and read1 not in used and read2 not in used,
                f"{sample}: the same FASTQ is assigned more than once")
        used.update((read1, read2))
        rows.append(dict(sample_id=sample, read1=read1, read2=read2))
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=["sample_id", "read1", "read2"], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    payload = buf.getvalue().encode("utf-8")
    sample_names([r['sample_id'] for r in rows])
    return rows, hashlib.sha256(payload).hexdigest(), source, payload


def materialize_batch_input(args, root, source, payload):
    if payload is None:
        return
    path = root / "manifests/discovered_samples.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        require(args.resume and path.read_bytes() == payload,
                "Discovered sample list changed; start a new output directory")
    else:
        require(not args.resume, "Missing original discovered sample list")
        with path.open("xb") as handle:
            handle.write(payload)
    args.samplesheet = str(path)


def verify_batch_input(args, root, source, digest, automatic):
    require(sha256(args.samplesheet) == digest, "Samplesheet changed during execution")
    if automatic:
        probe = copy.copy(args)
        probe.samplesheet = None
        _, current, _, _ = batch_input(probe, root)
        require(current == digest, "FASTQ directory membership changed during execution")


def inspect_attempt(root, item, signature):
    """Return validated receipt or a concrete reason to create a new attempt."""
    try:
        require(item and item.get("status") == "success", "No successful previous attempt")
        require(item.get("signature") == signature, "Input, parameters, code or dependencies changed")
        require(signature["dependencies_available"], "Dependency identity unavailable; reuse cannot be certified")
        folder = checked_path(root, item["directory"])
        require(item["receipt"] in {"stage.json", "run.json"}, "Invalid receipt name")
        receipt = folder / item["receipt"]
        require(sha256(receipt) == item["receipt_sha256"], "Stage receipt changed")
        record = json.loads(receipt.read_text(encoding="utf-8"))
        require(record.get("status") == "success" and record.get("exit_code") == 0,
                "Stage is not successful")
        outputs = record.get("outputs_sha256", {})
        require(isinstance(outputs, dict) and outputs, "Missing stage output manifest")
        manifest_root = artifact_root(folder, record)
        require(manifest_root == folder or manifest_root == root, 'Stage manifest outside workflow root')
        verify_outputs(manifest_root, outputs, list(outputs))
        for product in record.get("products", {}).values():
            p = Path(product).resolve()
            require(p.is_relative_to(folder) and p.relative_to(folder).as_posix() in outputs,
                    "Product is outside verified stage outputs")
        if item["receipt"] == "stage.json":
            required = {"read1", "read2"} if record.get("stage") == "qc" else {"fasta", "gfa"}
            require(required == set(record.get("products", {})), "Incomplete stage products")
        else:
            require(record.get('matrix', 'network/cluster_isolate_bin_derived.tsv') in outputs, "Missing final matrix")
        return record, "Identity and all recorded output hashes match"
    except (OSError, ValueError, TypeError, KeyError) as error:
        return None, str(error)


def workflow(args):
    validate_timeouts(args)
    require(args.workflow_target != "matrix" or (args.species and args.database_prefix),
            "Matrix target requires --species and --database-prefix")
    root = Path(args.output).resolve()
    rows, sheet_sha, source, payload = batch_input(args, root)
    args.workflow_sheet_sha256 = sheet_sha
    require(not any(Path(r[k]).is_relative_to(root) for r in rows for k in ("read1", "read2")),
            "Workflow directory cannot contain raw reads")
    config = configuration_record(args)
    if root.exists():
        require(args.resume, "Workflow directory exists; use --resume for verified recovery")
        require((root / "workflow.json").is_file(), "Not a workflow directory")
    else:
        require(not args.resume, "Cannot resume a missing workflow directory")
        root.mkdir(parents=True, exist_ok=False)
    initialize(root, args.resume)
    lock = root / ".workflow.lock"
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as error:
        raise ValueError("Workflow is locked. For an interrupted process, confirm the job has stopped before removing .workflow.lock") from error
    with os.fdopen(descriptor, "w") as handle:
        handle.write(str(os.getpid()))
    try:
        materialize_batch_input(args, root, source, payload)
        args._batch_input_source = str(source)
        args._batch_automatic = payload is not None
        return drive(args, rows, root, config)
    except (OSError, ValueError, EOFError, TypeError, KeyError) as error:
        state_path = root / "workflow.json"
        if state_path.exists():
            try:
                state = json.loads(state_path.read_text(encoding="utf-8"))
                state.update(status="failed", exit_code=2, matrix=None, finished_at=now())
                state.setdefault("issues", []).append(dict(severity="error", code="workflow_failed", message=str(error)))
                save_json(state_path, state)
            except (OSError, ValueError, TypeError):
                pass
        raise ValueError(str(error)) from error
    finally:
        lock.unlink(missing_ok=True)


def drive(args, rows, root, config):
    state_path = root / "workflow.json"
    state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.exists() else {
        "format": 1, "samples": {}, "analysis": None, "history": []}
    require(state.get("format") == 1 and isinstance(state.get("samples"), dict), "Unsupported workflow state")
    invocation = next_directory(root, 'logs', 'invocation', create=True)
    state.update(status="running", output_layout=2, software_version=__version__, started_at=now(), finished_at=None,
                 invocation=invocation, configuration=config, issues=[], decisions=[], matrix=None,
                 selected_samples=[r["sample_id"] for r in rows],
                 limitations=["Sequential within one job; no cross-job Snakemake/SGE scheduler",
                              "Analysis is a cohort unit; partial classify/bin recovery is not implemented",
                              "No partial-cohort matrix: all selected samples must prepare successfully"])
    save_json(state_path, state)
    invalidate_results(root, invocation)
    executables = {k: tool_path(getattr(args, k)) for k in ("trim_galore", "unicycler")}
    if args.workflow_target == "matrix":
        for k in ("classifier", "binner", "mash_executable"):
            executables[k] = tool_path(getattr(args, k))
        search_path = str(Path(executables["classifier"]).parent) + os.pathsep + os.environ.get("PATH", "")
        centrifuge = shutil.which("centrifuge", path=search_path)
        require(centrifuge is not None, "Centrifuge is missing from classifier environment/PATH")
        executables["centrifuge"] = str(Path(centrifuge).resolve())
        database = [Path(args.database_prefix + f".{i}.cf") for i in (1, 2, 3)]
        require(all(p.is_file() and p.stat().st_size > 0 for p in database), "Missing/empty database index")
    environment = environment_identity(executables)
    code = {p.name: sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in {".py", ".json"}}
    verified = []
    sheet_sha = args.workflow_sheet_sha256
    source_hashes = {p: sha256(p) for p in executables.values()}
    if args.workflow_target == "matrix":
        source_hashes.update({str(p): sha256(p) for p in database})

    def signature(kind, sample, inputs):
        keys = {"qc": ("quality", "read_min_length"),
                "assemble": ("assembly_memory_gb", "assembly_mode", "threads"),
                "analysis": ("species", "threads", "min_length", "plasmid_cutoff", "chromosome_cutoff",
                             "bin_threshold", "walks", "bold_sd", "repeat_sd", "walk_filter", "edge_threshold",
                             "modularity", "include_isolated", "k", "sketch_size", "threshold", "boundary")}[kind]
        tools = {"qc": ("trim_galore",), "assemble": ("unicycler",),
                 "analysis": ("classifier", "binner", "mash_executable", "centrifuge")}[kind]
        identity = {k: {"path": executables[k], "sha256": sha256(executables[k]),
                        "environment": environment["tools"][k]} for k in tools}
        result = dict(kind=kind, sample=sample, inputs=inputs, parameters={k: getattr(args, k) for k in keys},
                      tools=identity, code=code, runtime={k: environment[k] for k in ("platform", "environment")},
                      dependencies_available=all(v["environment"] is not None for v in identity.values()))
        if kind == "analysis":
            result["database"] = [sha256(p) for p in database]
        return result

    def attempt(kind, sample, child, sig, previous):
        record, reason = inspect_attempt(root, previous, sig)
        if record is not None:
            item = previous
            action = "reuse"
        else:
            action = "execute"
            if kind == "analysis" and previous and previous.get("status") == "success":
                source = checked_path(root, previous["directory"])
                if (source / "run.json").is_file() and sha256(source / "run.json") == previous.get("receipt_sha256"):
                    child.reuse_from = str(source)
            directory = attempt_directory(root, kind, sample)
            if kind != 'analysis':
                retire_view(root, public_directory(kind, sample))
            child.output = str(root / directory)
            if kind == 'analysis':
                child._layout_root = str(root)
            child.configuration = None
            item = dict(directory=directory, signature=sig, status="running",
                        receipt="run.json" if kind == "analysis" else "stage.json")
            state["history"].append(dict(sample_id=sample, stage=kind, invocation=invocation, **item))
            if kind == "analysis":
                state["analysis"] = item
            else:
                state["samples"].setdefault(sample, {})[kind] = item
            save_json(state_path, state)
            try:
                ok, record = {"qc": qc, "assemble": assemble, "analysis": run}[kind](child)
                item["status"] = "success" if ok else "failed"
                if not ok:
                    item["error"] = str(record["issues"])
                item["receipt_sha256"] = sha256(Path(child.output) / item["receipt"])
            except (OSError, ValueError, EOFError) as error:
                item.update(status="failed", error=str(error))
                record = None
            state["history"][-1].update(item)
        decision = dict(sample_id=sample, stage=kind, action=action, reason=reason, directory=item["directory"], status=item["status"])
        state["decisions"].append(decision)
        print(f"[{sample}] {kind}: {action} -> {item['status']}", flush=True)
        if item["status"] == "success":
            verified.append((item, sig))
        if kind != 'analysis' and record is not None:
            preparation_view(root, kind, sample, root / item['directory'], record)
        save_json(state_path, state)
        return item, record

    prepared = []
    for row in rows:
        sample = row["sample_id"]
        child = copy.copy(args)
        child.input = child.samplesheet = None
        child.sample_id = sample
        child.read1, child.read2 = row["read1"], row["read2"]
        saved = state["samples"].setdefault(sample, {})
        try:
            raw = {k: sha256(row[k]) for k in ("read1", "read2")}
            source_hashes.update({row[k]: raw[k] for k in ("read1", "read2")})
            sig = signature("qc", sample, raw)
            item, receipt = attempt("qc", sample, child, sig, saved.get("qc"))
            saved["qc"] = item
            require(item["status"] == "success", item.get("error", "QC failed"))
            child.read1, child.read2 = receipt["products"]["read1"], receipt["products"]["read2"]
            sig = signature("assemble", sample, {k: sha256(getattr(child, k)) for k in ("read1", "read2")})
            # If QC had to rerun, conservatively invalidate its downstream stage.
            previous = saved.get("assemble") if state["decisions"][-1]["action"] == "reuse" else None
            item, receipt = attempt("assemble", sample, child, sig, previous)
            saved["assemble"] = item
            require(item["status"] == "success", item.get("error", "Assembly failed"))
            prepared.append((sample, receipt["products"]["gfa"]))
            require(raw == {k: sha256(row[k]) for k in ("read1", "read2")}, "Raw reads changed during preparation")
        except (OSError, ValueError, EOFError) as error:
            state["issues"].append(dict(severity="error", sample_id=sample, code="preparation_failed", message=str(error)))
        save_json(state_path, state)
    if not state["issues"] and args.workflow_target == "matrix":
        child = copy.copy(args)
        child.input = child.read1 = child.read2 = child.sample_id = None
        child.reuse_from = None
        child.reuse_plan_only = False
        table = root / invocation / 'cohort.tsv'
        with table.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", "assembly_gfa"])
            writer.writerows(prepared)
        child.samplesheet = str(table)
        sig = signature("analysis", "cohort", [{"sample_id":s, "sha256":sha256(p)} for s,p in prepared])
        previous = state.get("analysis") if all(d["action"] == "reuse" for d in state["decisions"]) else None
        item, receipt = attempt("analysis", "cohort", child, sig, previous)
        state["analysis"] = item
        if item["status"] == "success":
            state["matrix"] = receipt['matrix']
        else:
            state["issues"].append(dict(severity="error", code="analysis_failed", message=item.get("error", "Analysis failed")))
    try:
        require(environment_identity(executables) == environment, "Dependency environment changed during workflow")
        require(code == {p.name: sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in {".py", ".json"}},
                "Workflow code changed during execution")
        verify_batch_input(args, root, Path(args._batch_input_source), sheet_sha, args._batch_automatic)
        require(all(sha256(p) == h for p,h in source_hashes.items()), "Source input/tool/database changed")
        configuration_record(args)
        for item, sig in verified:
            # Reuse certification needs dependency identity, but a fresh successful
            # unmanaged run can still be checked for output integrity.
            check_sig = {**sig, "dependencies_available": True}
            checked_item = {**item, "signature": check_sig}
            result, reason = inspect_attempt(root, checked_item, check_sig)
            require(result is not None, reason)
    except (OSError, ValueError) as error:
        state["issues"].append(dict(severity="error", code="final_integrity_failed", message=str(error)))
    state.update(status="failed" if state["issues"] else "success", exit_code=2 if state["issues"] else 0, finished_at=now())
    if state["issues"]:
        state["matrix"] = None
    elif args.workflow_target == 'matrix':
        try:
            preparation = [(sig['sample'], sig['kind'], item['directory'],
                            json.loads((root / item['directory'] / 'stage.json').read_text(encoding='utf-8')))
                           for item, sig in verified if sig['kind'] != 'analysis']
            publish_results(root, root / state['analysis']['directory'], receipt, preparation)
            state['matrix'] = 'results/cluster_isolate_bin_derived.tsv'
        except (OSError, ValueError, KeyError, TypeError) as error:
            state.update(status='failed', exit_code=2, matrix=None)
            state['issues'].append(dict(severity='error', code='publication_failed', message=str(error)))
    save_json(state_path, state)
    save_json(root / invocation / 'result.json', state)
    return not state["issues"], state
