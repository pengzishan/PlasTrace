"""Independent A-backend classification and binning using the run adapter contracts.

Each invocation owns a new directory. Failed attempts stay inspectable; verified
same-version reuse never calls a native tool. Importing old classification files
is an explicit input operation, not certification of their historical environment.
"""
from collections import Counter
import copy
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
from uuid import uuid4

from . import __version__
from .contracts import configuration_record, sha256, valid_id, write_table
from .environment import changes
from .layout import sample_names, initialize, attempt_directory
from .stage_outputs import stage_view, publish_stage_results, plan_source_context, link_source_context
from .reads import execute, tool_path, unchanged
from .reuse import checked_path, environment_identity, verify_outputs
from .run import (require, save_json, graph_nodes, fasta_records, classification_contract,
                  binning_contract, extract_command, classify_command, bin_command)
from .scan import now
from .bin_boundary import no_candidates, no_initial_seed_products, products as boundary_products
from .timeouts import Deadline, stage_timeout, validate_timeouts


CLASSIFICATION_FILES = ("sample_filtered.fasta", "sample_centrifuge_classified.txt", "sample_gplas.tab")
PARAMETERS = {
    "classify": ("species", "threads", "min_length", "plasmid_cutoff", "chromosome_cutoff"),
    "bin": ("min_length", "plasmid_cutoff", "chromosome_cutoff", "bin_threshold", "walks",
            "bold_sd", "repeat_sd", "walk_filter", "edge_threshold", "modularity", "include_isolated"),
}


def classification_input(folder, graph_hash):
    """Accept public classification/sample or its native sample subfolder."""
    folder = Path(folder).resolve()
    native = folder if (folder / "sample_gplas.tab").is_file() else folder / "sample"
    require(all((native / name).is_file() for name in CLASSIFICATION_FILES),
            "--classification-dir requires sample_filtered.fasta, sample_centrifuge_classified.txt and "
            "sample_gplas.tab (directly or in sample/); a five-column table alone loses raw uncertainty")
    graph = native.parent / "input.gfa"
    paths = [native / name for name in CLASSIFICATION_FILES]
    if graph.is_file():
        require(sha256(graph) == graph_hash, "Classification input.gfa differs from --input")
        paths.append(graph)
    return native, paths


def reuse_candidate(source, out, signature):
    """Fail closed for missing/changed artifacts; failed attempts are recomputed."""
    if not source:
        return None, {"action": "execute", "reason": "no reuse source"}
    root = Path(source).resolve()
    require(not out.is_relative_to(root) and not root.is_relative_to(out),
            "Output and reuse source must be separate, non-nested directories")
    decision = dict(source=str(root), action="execute", reason=None)
    try:
        receipt_hash = sha256(root / "stage.json")
        old = json.loads((root / "stage.json").read_text(encoding="utf-8"))
        require(isinstance(old, dict), "invalid source stage record")
        require(old.get("status") == "success" and old.get("exit_code") == 0, "source stage did not succeed")
        require(old.get("signature") == signature, "stage inputs, parameters, code or dependencies changed")
        require(signature["dependencies_available"], "managed dependency identity unavailable; recompute")
        verify_outputs(root, old["outputs_sha256"], list(old["outputs_sha256"]))
        for path in root.rglob("*"):
            require(not path.is_symlink(), "reuse source contains symlinks; recompute")
            if path.is_file() and path != root / "stage.json":
                require(path.relative_to(root).as_posix() in old["outputs_sha256"], "unrecorded source output; recompute")
        unchanged({str(root / "stage.json"): receipt_hash})
        decision.update(action="reuse", reason="all recorded outputs verified", stage_sha256=receipt_hash,
                        verified_outputs=len(old["outputs_sha256"]))
        return (root, old), decision
    except (ValueError, OSError, KeyError, TypeError) as error:
        decision["reason"] = str(error)
        return None, decision


def _prepare_sample(args, kind):
    validate_timeouts(args)
    sample_names([args.sample_id])
    require(valid_id(args.sample_id) and args.sample_id != "cluster_id", "Invalid sample ID")
    for key in ("min_length", *(("threads",) if kind == "classify" else ("walks", "bold_sd", "repeat_sd"))):
        require(type(getattr(args, key)) is int and getattr(args, key) > 0, f"{key} must be positive")
    for key in ("plasmid_cutoff", "chromosome_cutoff", *(("bin_threshold", "walk_filter", "edge_threshold", "modularity")
                                                    if kind == "bin" else ())):
        value = getattr(args, key)
        require(type(value) in {int, float} and 0 <= value <= 1, f"{key} must be in 0..1")
    require(args.chromosome_cutoff < args.plasmid_cutoff, "Invalid classification cutoffs")
    out, source = Path(args.output).resolve(), Path(args.input).resolve()
    require(not out.exists(), f"Output already exists: {out}")
    require(re.fullmatch(r"[\w./:\\-]+", str(out)), "Native tools require output paths without spaces or shell metacharacters")
    hashes = {str(source): sha256(source)}
    nodes = graph_nodes(source)
    assembly = "sha256:" + hashes[str(source)]
    database_id, prefix, native_input = None, None, None
    classification_provenance, classified_species = 'external_history_unverified', None
    if kind == "classify":
        require(bool(args.species.strip()), "Declared species required")
        prefix = str(Path(args.database_prefix).resolve())
        require(re.fullmatch(r"[\w./:\\-]+", prefix), "Unsafe database prefix for native classifier")
        database = [Path(prefix + f".{i}.cf") for i in (1, 2, 3)]
        require(all(p.is_file() and p.stat().st_size for p in database), "Missing/empty Centrifuge database index (.1/.2/.3.cf)")
        hashes.update({str(p): sha256(p) for p in database})
        database_id = "sha256:" + hashlib.sha256("".join(hashes[str(p)] for p in database).encode()).hexdigest()
        require(any(len(seq) > args.min_length for _, seq in nodes.values()),
                "No nodes above strict classification cutoff; zero-bin completion is not inferred")
    else:
        native_input, paths = classification_input(args.classification_dir, hashes[str(source)])
        shared_root = getattr(args, '_split_dag_root', None)
        if shared_root:
            shared_root = Path(shared_root).resolve()
            execution = native_input.parent
            require(out.parent == shared_root / 'provenance/work/binning' / args.sample_id
                    and re.fullmatch(r'run-\d{3,6}', execution.name) and re.fullmatch(r'run-\d{3,6}', out.name),
                    'Invalid private DAG classification/binning paths')
            adopted = getattr(args,'_split_dag_adopted_classification',None)
            if adopted:
                from .batching import inspect_adopted
                verified,reason=inspect_adopted(shared_root,adopted,adopted['signature'])
                require(verified is not None,reason)
                require(execution==Path(verified['products']['classification_dir']).resolve()
                        and adopted['receipt_sha256']==args._classification_receipt_sha256,
                        'Adopted classification input differs from verified source')
            else:
                require(execution.parent == shared_root / 'provenance/work/classification' / args.sample_id,
                        'Invalid private DAG classification path')
            receipt = execution / 'stage.json'
            require(sha256(receipt) == args._classification_receipt_sha256, 'DAG classification receipt changed')
            dependency = json.loads(receipt.read_text(encoding='utf-8'))
            require(dependency['stage'] == 'classify' and dependency['sample_id'] == args.sample_id
                    and dependency['status'] == 'success' and dependency['exit_code'] == 0,
                    'DAG classification dependency did not succeed')
            require(dependency['outputs_sha256']['input.gfa'] == hashes[str(source)], 'DAG classified graph differs')
            paths.append(receipt)
            database_id = dependency['database_id']
            classified_species = dependency['effective_config']['species']
            classification_provenance = 'verified_dag_stage'
        require(not out.is_relative_to(Path(args.classification_dir).resolve()),
                "Keep output outside the source classification directory")
        for parent in native_input.parents:
            if (any((parent / name).is_file() for name in ("output_layout.json", "stages.json", "run.json", "dag.json", "workflow.json"))
                    or (parent / 'stage.json').is_file() and any((parent / stage).is_dir() for stage in ('classification', 'binning'))):
                require(not out.is_relative_to(parent) or shared_root == parent,
                        "Keep output outside the source run directory")
        hashes.update({str(p): sha256(p) for p in paths})
        # Reject mismatched/partial predictions before launching even gplas --version.
        classification_contract(native_input, nodes, args, args.sample_id, assembly)
    tools = {"binner": tool_path(args.binner)}
    env = os.environ.copy()
    if kind == "classify":
        tools["classifier"] = tool_path(args.classifier)
        env["PATH"] = str(Path(tools["classifier"]).parent) + os.pathsep + env.get("PATH", "")
        found = shutil.which("centrifuge", path=env["PATH"])
        require(found, "Centrifuge missing from classifier environment/PATH")
        tools["centrifuge"] = str(Path(found).resolve())
    else:
        env["PATH"] = str(Path(tools["binner"]).parent) + os.pathsep + env.get("PATH", "")
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", PYTHONNOUSERSITE="1")
    hashes.update({p: sha256(p) for p in tools.values()})
    require(all(not Path(p).is_relative_to(out) for p in hashes), "Output cannot contain input/tools/database")
    unchanged(hashes)
    before = {}
    identity = environment_identity(tools, snapshot=before)
    before["captured_at"] = now()
    software = {p.name: sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in {".py", ".json"}}
    signature = dict(format=1, stage=kind, software_version=__version__, sample_id=args.sample_id,
                     input_sha256=hashes, parameters={k: getattr(args, k) for k in PARAMETERS[kind]},
                     software=software, executables=tools, environment=identity,
                     dependencies_available=all(v is not None for v in identity["tools"].values()))
    reused, decision = reuse_candidate(getattr(args, "reuse_from", None), out, signature)
    config = configuration_record(args)
    return dict(out=out, source=source, nodes=nodes, hashes=hashes, assembly=assembly, database_id=database_id, prefix=prefix, native_input=native_input, tools=tools, env=env, before=before, identity=identity, software=software, signature=signature, reused=reused, decision=decision, config=config,
                classification_provenance=classification_provenance, classified_species=classified_species)


def _sample_stage(args, kind, context):
    out, source, nodes, hashes, assembly, database_id, prefix, native_input, tools, env, before, identity, software, signature, reused, decision, config = (context[k] for k in ('out', 'source', 'nodes', 'hashes', 'assembly', 'database_id', 'prefix', 'native_input', 'tools', 'env', 'before', 'identity', 'software', 'signature', 'reused', 'decision', 'config'))
    out.mkdir(parents=True, exist_ok=False)
    (out / "logs").mkdir()
    native = out
    products = {}
    record = dict(format=1, stage=kind, run_id=uuid4().hex, software_version=__version__, sample_id=args.sample_id,
                  started_at=now(), finished_at=None, status="running", exit_code=None, issues=[], commands=[],
                  input_sha256=hashes, executables=tools, signature=signature, reuse=decision,
                  input_gfa=str(source),
                  argv=args.argv, environment={k: env[k] for k in ("PATH", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                                                                  "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "PYTHONNOUSERSITE")},
                  configuration=config, effective_config=signature["parameters"], database_id=database_id,
                  classification_provenance="executed_here" if kind == "classify" else context['classification_provenance'],
                  invocation_owner='split_dag' if getattr(args,'_split_dag_root',None) or getattr(args,'_split_dag_owner',False) else 'standalone_cli',
                  limitations=["candidate bins are predictions; no biological truth evaluation",
                               "zero recovered bins do not imply biological absence", "gplas stochastic walks have no seed interface",
                               "native author tools; per-sample receipt owned by the invoking CLI or DAG worker"])
    save_json(out / "stage.json", record)
    save_json(out / "environment_before.json", before)
    budget = Deadline(stage_timeout(args, kind))
    record["stage_timeout_seconds"] = budget.seconds

    def call(label, command, cwd):
        return execute(record, out, label, command, budget, env, cwd=cwd)

    try:
        if reused:
            old_root, old = reused
            unchanged({str(old_root / "stage.json"): decision["stage_sha256"]})
            for name in old['native_outputs']:
                source_file = checked_path(old_root, name)
                target_file = checked_path(native, name)
                require(sha256(source_file) == old['outputs_sha256'][name], 'Changed reused native artifact: ' + name)
                target_file.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source_file, target_file)
        else:
            for key, name in (("binner", "gplasCC"), ("classifier", "plasmidCC")):
                if key not in tools:
                    continue
                text = call(key + "_version", [tools[key], "--version"], native)
                require(re.search(rf"\b{re.escape(name)} version 1\.0\.1\s*$", text), f"Unsupported {name} version: {text.strip()}")
            if kind == "classify":
                call("centrifuge_version", [tools["centrifuge"], "--version"], native)
                graph = native / "input.gfa"
                shutil.copyfile(source, graph)
                require(sha256(graph) == hashes[str(source)], "Input changed while staging")
                extract = native / "extract"
                extract.mkdir()
                call("extract", extract_command(tools["binner"], graph, extract, args), extract)
                extracted = extract / "gplas_input/sample_contigs.fasta"
                require(fasta_records(extracted) == {n: seq for n, (_, seq) in nodes.items() if len(seq) >= args.min_length},
                        "Extracted node names/sequences differ from GFA")
                call("classify", classify_command(tools["classifier"], extracted, native, prefix, args), native)
            else:
                # Stage private copies so native tools never write into old results.
                shutil.copyfile(source, native / "input.gfa")
                target = native / "classification_input"
                target.mkdir()
                for name in CLASSIFICATION_FILES:
                    shutil.copyfile(native_input / name, target / name)
                require(sha256(native / "input.gfa") == hashes[str(source)], "Input changed while staging")
                for name in CLASSIFICATION_FILES:
                    require(sha256(target / name) == hashes[str(native_input / name)], "Classification changed while staging")
                input_raw, _, _ = classification_contract(target, nodes, args, args.sample_id, assembly)
                if not no_candidates(input_raw):
                    try:
                        call("bin", bin_command(tools["binner"], native / "input.gfa", target / "sample_gplas.tab", native, args), native)
                    except ValueError:
                        command=record['commands'][-1]
                        if command.get('timed_out'):raise
                        accepted=no_initial_seed_products(native,nodes,input_raw,args,command['exit_code'])
                        if accepted is None:raise
                        record['recognized_native_boundary']='no_suitable_random_walk_initial_nodes'
        standard = out / "standard"
        standard.mkdir()
        if kind == "classify":
            require(sha256(native / "input.gfa") == hashes[str(source)], "Classifier modified staged GFA")
            require(fasta_records(native / "extract/gplas_input/sample_contigs.fasta") ==
                    {n: seq for n, (_, seq) in nodes.items() if len(seq) >= args.min_length},
                    "Classifier modified extracted graph sequences")
            raw, predictions, mappings = classification_contract(native / "sample", nodes, args, args.sample_id, assembly)
            write_table(standard / "predictions.tsv", "predictions", predictions)
            write_table(standard / "nodes.tsv", "nodes", mappings)
            record["output_facts"] = dict(raw_label_counts=dict(Counter(r["final_classification"] for r in raw.values())),
                                          graph_nodes=len(nodes))
            products.update(classification_dir=str(native), predictions=str(native / "sample/sample_gplas.tab"))
        else:
            target = native / "classification_input"
            require(sha256(native / "input.gfa") == hashes[str(source)], "Binning modified staged GFA")
            for name in CLASSIFICATION_FILES:
                require(sha256(target / name) == hashes[str(native_input / name)], "Binning modified staged classification input")
            raw, predictions, mappings = classification_contract(target, nodes, args, args.sample_id, assembly)
            bins, links, audit = boundary_products(native, nodes, raw, args, args.sample_id, assembly,
                                                   record["run_id"], database_id,
                                                   classifier_version='1.0.1' if context['classification_provenance']=='verified_dag_stage' else None,
                                                   confirmed_no_walks=bool(reused and reused[1].get('output_facts', {}).get('no_walk_compatibility_applied')),
                                                   no_initial_seed_exit=255 if record.get('recognized_native_boundary') or
                                                       reused and reused[1].get('output_facts',{}).get('no_initial_seed_compatibility_applied') else None,
                                                   confirmed_no_initial_seeds=bool(reused and reused[1].get('output_facts',{}).get('no_initial_seed_compatibility_applied')))
            save_json(native / 'binning_audit.json', audit)
            for name, rows in (("bins", bins), ("bin_nodes", links), ("predictions", predictions), ("nodes", mappings)):
                write_table(standard / f"{name}.tsv", name, rows)
            write_table(standard / "samples.tsv", "samples", [dict(sample_id=args.sample_id, species=context['classified_species'],
                        entry_stage="assembly", selected_source="assembly", status="success" if bins else "success_zero_bins", reason=audit.get("completion_reason"),
                        target="matrix", planning_status="ready", capabilities=["cluster", "matrix"],
                        import_complete=False, bin_count=len(bins))])
            record["output_facts"] = dict(accepted_bins=len(bins), **audit)
            products.update(binning_dir=str(native), bins=str(standard / "bins.tsv"))
        unchanged(hashes)
        configuration_record(args)
        after = {}
        actual = environment_identity(tools, snapshot=after)
        after["captured_at"] = now()
        save_json(out / "environment_after.json", after)
        save_json(out / "environment_diff.json", changes(before, after))
        require(actual == identity, "Tool environment changed; see environment_diff.json")
        require(software == {p.name: sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in {".py", ".json"}},
                "Workflow source changed during execution")
        if reused:
            verify_outputs(old_root, old["outputs_sha256"], list(old["outputs_sha256"]))
            unchanged({str(old_root / "stage.json"): decision["stage_sha256"]})
        record.update(status="success", exit_code=0, products=products)
    except (ValueError, OSError, UnicodeError, csv.Error, EOFError) as error:
        record.update(status="failed", exit_code=2, products={})
        record["issues"].append(dict(severity="error", code=kind + "_failed", message=str(error), sample_id=args.sample_id))
    record["finished_at"] = now()
    zero = kind == 'bin' and record['status'] == 'success' and record.get('output_facts', {}).get('accepted_bins') == 0
    status = dict(sample_id=args.sample_id, stage=kind, status='success_zero_bins' if zero else record["status"], started_at=record["started_at"],
                  finished_at=record["finished_at"], exit_code=record["exit_code"],
                  reason=record.get('output_facts', {}).get('completion_reason') if record["status"] == "success" else record["issues"][0]["message"])
    write_table(out / "stage_status.tsv", "stage_status", [status])
    if kind == "bin" and record["status"] == "success":
        write_table(out / "standard/stage_status.tsv", "stage_status", [status])
    facts = record.get("output_facts", {})
    summary = [f"{kind}: {record['status']}", f"Sample: {args.sample_id}", f"Action: {decision['action']}",
               f"Decision: {decision['reason']}", f"Native directory: {native}",
               f"Classification provenance: {record['classification_provenance']}",
               f"Raw classifications: {json.dumps(facts.get('raw_label_counts', {}), sort_keys=True)}"]
    if kind == "bin" and record["status"] == "success":
        summary.extend([f"Accepted candidate bins: {facts['accepted_bins']}", "",
                        "Group\tKind\tNodes\tbp\tIncluded"])
        summary.extend(f"{g['group']}\t{g['kind']}\t{g['nodes']}\t{g['length_bp']}\t{g['included']}" for g in facts["groups"])
    if record["issues"]:
        summary.extend(item["message"] for item in record["issues"])
    summary.append("Predictions only; no complete-plasmid or truth-based accuracy claim.")
    (out / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
    record["outputs_sha256"] = {p.relative_to(out).as_posix(): sha256(p) for p in out.rglob("*")
                               if p.is_file() and p != out / "stage.json"}
    control_names = {'summary.txt', 'stage_status.tsv', 'environment_before.json', 'environment_after.json', 'environment_diff.json'}
    record['native_outputs'] = [name for name in record['outputs_sha256']
                                if name not in control_names and not name.startswith(('standard/', 'logs/'))]
    save_json(out / "stage.json", record)
    return record["status"] == "success", record


def stage_inputs(args, kind, root):
    require(bool(args.input) != bool(args.samplesheet), 'Provide --input or --samplesheet')
    source = Path(args.input or args.samplesheet).resolve()
    if args.samplesheet:
        require(not args.sample_id and not args.select_samples and not getattr(args, 'classification_dir', None),
                'Samplesheet cannot be combined with sample-id, selection or classification-dir')
        columns = ['sample_id', 'assembly_gfa'] + (['classification_dir'] if kind == 'bin' else [])
        with source.open(encoding='utf-8-sig', newline='') as handle:
            reader = csv.DictReader(handle, delimiter='\t', strict=True)
            require(reader.fieldnames == columns, 'Stage samplesheet requires exactly: ' + ', '.join(columns))
            rows = list(reader)
        require(rows and all(None not in r and all(r.values()) for r in rows), 'Empty or malformed stage samplesheet')
        for row in rows:
            for key in columns[1:]:
                row[key] = str((source.parent / row[key]).resolve())
    elif source.is_dir():
        require(not args.sample_id, '--sample-id is only for a single GFA')
        require(not root.is_relative_to(source) and not source.is_relative_to(root),
                'Input run and output must be separate, non-nested directories')
        assembly = source / 'assembly'
        require(assembly.is_dir(), 'Directory input requires an existing run with assembly/<sample>/assembly/assembly.gfa')
        candidates = {p.name: p for p in assembly.iterdir() if p.is_dir()}
        if args.select_samples:
            selected = args.select_samples.split(',')
            require(len(selected) == len(set(selected)), 'Duplicate selected sample IDs')
            require(set(selected) <= candidates.keys(), 'Selected samples missing from assembly directory')
        else:
            selected = sorted(candidates)
        classification = Path(getattr(args, 'classification_dir', None) or source / 'classification')
        rows = [dict(sample_id=s, assembly_gfa=str(candidates[s] / 'assembly/assembly.gfa'),
                     **({'classification_dir': str(classification / s)} if kind == 'bin' else {})) for s in selected]
    else:
        require(not args.select_samples, '--select-samples requires an existing run directory')
        require(args.sample_id, '--sample-id is required for a single GFA')
        rows = [dict(sample_id=args.sample_id, assembly_gfa=str(source))]
        if kind == 'bin':
            require(args.classification_dir, '--classification-dir is required for a single GFA')
            rows[0]['classification_dir'] = str(Path(args.classification_dir).resolve())
    require(rows, 'No selected GFA samples')
    for row in rows:
        row['assembly_gfa'] = str(Path(row['assembly_gfa']).resolve())
        if 'classification_dir' in row:
            row['classification_dir'] = str(Path(row['classification_dir']).resolve())
    sample_names([r['sample_id'] for r in rows])
    require(all(r['sample_id'] != 'cluster_id' for r in rows), 'Reserved sample ID: cluster_id')
    require(len({r['assembly_gfa'] for r in rows}) == len(rows), 'Same GFA supplied for multiple samples')
    for row in rows:
        graph = Path(row['assembly_gfa']).resolve()
        require(graph.is_file(), 'Missing GFA: ' + row['assembly_gfa'])
        require(not graph.is_relative_to(root), 'Output cannot contain inputs')
        for parent in graph.parents:
            if any((parent / name).is_file() for name in ('output_layout.json', 'stages.json', 'dag.json', 'workflow.json', 'run.json')):
                require(not root.is_relative_to(parent), 'Keep output outside the source run directory')
    return rows, source


def reuse_folder(source, root, kind, sample):
    if not source:
        return None
    old_root = Path(source).resolve()
    require(not root.is_relative_to(old_root) and not old_root.is_relative_to(root),
            'Output and reuse source must be separate, non-nested directories')
    path = old_root / 'stages.json'
    if not path.is_file():
        return str(old_root)
    try:
        state = json.loads(path.read_text(encoding='utf-8'))
        entry = state['samples'][sample]
        require(state['controller'] == 'standalone' and state['stage'] == kind, 'Different stage source')
        return str(checked_path(old_root, entry['directory']))
    except (ValueError, OSError, KeyError, TypeError):
        return str(old_root)


def stage(args, kind):
    """Single or multi-sample independent stage under the stage/sample layout."""
    root = Path(args.output).resolve()
    require(not root.exists(), f'Output already exists: {root}')
    rows, source = stage_inputs(args, kind, root)
    source_hash = sha256(source) if args.samplesheet else None
    preparation = []
    public_kind = 'classification' if kind == 'classify' else 'binning'
    for row in rows:
        sample = copy.copy(args)
        sample.input, sample.sample_id = row['assembly_gfa'], row['sample_id']
        sample.classification_dir = row.get('classification_dir')
        relative = f'provenance/work/{public_kind}/{sample.sample_id}/run-001'
        sample.output = str(root / relative)
        sample.reuse_from = reuse_folder(args.reuse_from, root, kind, sample.sample_id)
        context = _prepare_sample(sample, kind)
        preparation.append((row, sample, relative, context))
    context_plan = plan_source_context(source if args.input and source.is_dir() else None, rows, kind)
    root.mkdir(parents=True, exist_ok=False)
    initialize(root)
    for directory in ('qc', 'assembly', 'classification', 'binning', 'mash', 'network', 'manifests', 'logs', 'provenance'):
        (root / directory).mkdir(exist_ok=True)
    columns = ['sample_id', 'assembly_gfa'] + (['classification_dir'] if kind == 'bin' else [])
    with (root / 'manifests/selected_samples.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    (root / 'logs/invocation-001').mkdir(parents=True)
    state = dict(format=2, controller='standalone', software_version=__version__, stage=kind,
                 status='running', started_at=now(), finished_at=None, exit_code=None, issues=[], matrix=None,
                 argv=args.argv, configuration=configuration_record(args),
                 samples={r['sample_id']: dict(status='pending', directory=relative) for r, _, relative, _ in preparation},
                 source_context=[], stage_scope=kind,
                 stage_inventory={name: 'requested' if name == public_kind else
                                  'linked_source' if any(p['stage'] == name for p in context_plan) else
                                  'external_input' if name == 'assembly' or name == 'classification' and kind == 'bin' else
                                  'not_requested'
                                  for name in ('qc', 'assembly', 'classification', 'binning', 'mash', 'network')})
    entries = []

    def checkpoint():
        save_json(root / 'stages.json', state)
        save_json(root / 'logs/invocation-001/stages.json', state)
        statuses = [dict(sample_id=s, stage=kind, status=e['status'], reason=e.get('reason'),
                        started_at=e.get('started_at'), finished_at=e.get('finished_at'), exit_code=e.get('exit_code'))
                    for s, e in state['samples'].items()]
        write_table(root / 'stage_status.tsv', 'stage_status', statuses)

    checkpoint()
    try:
        state['source_context'] = link_source_context(root, context_plan)
        checkpoint()
        for row, sample, relative, context in preparation:
            entry = state['samples'][sample.sample_id]
            entry.update(status='running', started_at=now())
            checkpoint()
            require(attempt_directory(root, public_kind, sample.sample_id) == relative, 'Unexpected stage execution directory')
            ok, record = _sample_stage(sample, kind, context)
            entry.update(status=record['status'], finished_at=record['finished_at'], exit_code=record['exit_code'],
                         receipt=relative + '/stage.json', receipt_sha256=sha256(root / relative / 'stage.json'),
                         action=record['reuse']['action'])
            stage_view(root, kind, sample.sample_id, relative, record)
            entries.append(dict(sample_id=sample.sample_id, directory=relative, record=record))
            checkpoint()
            require(ok, sample.sample_id + ': ' + '; '.join(i['message'] for i in record['issues']))
        if source_hash:
            unchanged({str(source): source_hash})
        for _, _, _, context in preparation:
            unchanged(context['hashes'])
            require(context['software'] == {p.name: sha256(p) for p in Path(__file__).parent.iterdir()
                                            if p.suffix in {'.py', '.json'}}, 'Workflow source changed during cohort execution')
        configuration_record(args)
        publish_stage_results(root, kind, entries, context=state['source_context'])
        state.update(status='success', exit_code=0)
    except (ValueError, OSError, UnicodeError, csv.Error, EOFError) as error:
        state.update(status='failed', exit_code=2)
        state['issues'].append(dict(severity='error', code=kind + '_failed', message=str(error)))
        for entry in state['samples'].values():
            if entry['status'] == 'running':
                entry.update(status='failed', reason=str(error), finished_at=now(), exit_code=2)
            elif entry['status'] == 'pending':
                entry.update(status='not_analyzed', reason='upstream_failed')
    state['finished_at'] = now()
    checkpoint()
    return state['status'] == 'success', state


def classify(args):
    return stage(args, "classify")


def bin_sample(args):
    return stage(args, "bin")
