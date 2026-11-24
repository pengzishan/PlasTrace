"""Sequential A-backend integration. Native algorithms remain in the author tools.

Only sequence-bearing Unicycler LN/dp graphs, with validated LN:0 structural
connectors, are supported here. Each external stage must finish AND satisfy its
output contract before any downstream call.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
from types import SimpleNamespace
from uuid import uuid4

from . import __version__
from .contracts import SCHEMA, ZERO_LENGTH_CONNECTOR_REASON, configuration_record, read_table, sha256, valid_id, write_table
from .formats import check_fasta, check_gfa
from .network import mash, network
from .scan import now
from .reuse import environment_identity, identities, plan_reuse, copy_verified, adopt_mash, verify_outputs
from .environment import changes as environment_changes


def require(ok, message):
    if not ok:
        raise ValueError(message)


def save_json(path, value):
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def native_table(path, required, key):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        require(reader.fieldnames is not None and len(reader.fieldnames) == len(set(reader.fieldnames))
                and set(required) <= set(reader.fieldnames), f"{path}: missing/duplicate columns")
        rows = list(reader)
    require(all(None not in row and all(v is not None for v in row.values()) for row in rows),
            f"{path}: malformed rows")
    keys = [tuple(row[k] for k in key) for row in rows]
    require(len(keys) == len(set(keys)), f"{path}: duplicate rows")
    return rows


def fasta_records(path):
    check_fasta(path)
    records, name = {}, None
    with path.open(encoding="ascii") as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = ""
            elif line:
                records[name] += line
    return records


def graph_nodes(path):
    facts = check_gfa(path)
    require(facts["graph_adapter"] == "unicycler_candidate",
            "run currently requires numeric GFA segment IDs and ordered LN:i:length, dp:f:coverage tags")
    nodes = {}
    with path.open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith("S\t"):
                fields = line.rstrip("\r\n").split("\t")
                # Extra tags are not yet validated in downstream author's name parser.
                require(len(fields) == 5, "run currently supports exactly LN/dp segment tags; extra tags require adapter validation")
                name = "S" + fields[1] + "_" + "_".join(fields[3:])
                nodes[name] = (fields[1], fields[2])
    return nodes


def classification_contract(folder, nodes, args, sample, assembly):
    expected = {name: seq for name, (_, seq) in nodes.items() if len(seq) > args.min_length}
    require(expected, "No nodes above the strict plasmidCC length cutoff; zero-bin completion is not inferred")
    require(fasta_records(folder / "sample_filtered.fasta") == expected, "Classifier filtered FASTA differs from expected graph nodes")
    raw = native_table(folder / "sample_centrifuge_classified.txt",
                       ["readID", "chromosome_fraction", "plasmid_fraction", "final_classification"], ["readID"])
    compatible = native_table(folder / "sample_gplas.tab",
                              ["Contig_name", "Contig_length", "Prediction", "Prob_Chromosome", "Prob_Plasmid"], ["Contig_name"])
    raw_by_id = {r["readID"]: r for r in raw}
    require(set(raw_by_id) == {r["Contig_name"] for r in compatible} == set(expected),
            "Classification IDs are missing, extra or changed")
    for row in compatible:
        name = row["Contig_name"]
        source = raw_by_id[name]
        c, p = float(source["chromosome_fraction"]), float(source["plasmid_fraction"])
        require(all(math.isfinite(v) and 0 <= v <= 1 for v in (c, p)), "Invalid classification fraction")
        label = "plasmid" if p >= args.plasmid_cutoff else "chromosome" if p < args.chromosome_cutoff else "unclassified"
        require(source["final_classification"] == label, "Raw label disagrees with configured cutoffs")
        require(row["Prediction"] == ("Chromosome" if label == "chromosome" else "Plasmid")
                and float(row["Prob_Chromosome"]) == c and float(row["Prob_Plasmid"]) == p
                and int(row["Contig_length"]) == len(expected[name]), "gplas compatibility conversion changed")
    predictions, mappings = [], []
    for name, (node, seq) in nodes.items():
        source = raw_by_id.get(name)
        label = source["final_classification"] if source else "filtered"
        predictions.append(dict(sample_id=sample, assembly_id=assembly, node_id=node, classifier_record_id=name if source else None,
                                prediction=label, length=len(seq),
                                score_type="centrifuge_fraction_with_unclassified_override" if source else "not_scored",
                                score_chromosome=float(source["chromosome_fraction"]) if source else None,
                                score_plasmid=float(source["plasmid_fraction"]) if source else None,
                                prob_chromosome=None, prob_plasmid=None,
                                reason=ZERO_LENGTH_CONNECTOR_REASON if not seq else
                                       "plasmidCC_strict_length_filter" if not source else
                                       "raw_unclassified_exported_as_Plasmid_for_gplas" if label == "unclassified" else None))
        mappings.append(dict(sample_id=sample, assembly_id=assembly, graph_node_id=node, fasta_record_id=name,
                             mapping_type="gplas_unicycler_LN_dp", orientation="+",
                             sequence_sha256=hashlib.sha256(seq.encode("ascii")).hexdigest()))
    return raw_by_id, predictions, mappings


def extract_command(executable, graph, output, args):
    return [executable, "-i", str(graph), "-o", str(output), "-n", "sample",
            "-l", str(args.min_length), "--extract"]


def classify_command(executable, extracted, output, prefix, args):
    return [executable, "-i", str(extracted), "-o", str(output), "-n", "sample",
            "-p", str(prefix), "-t", str(args.threads), "-l", str(args.min_length),
            "-P", str(args.plasmid_cutoff), "-C", str(args.chromosome_cutoff), "-g", "-k"]


def bin_command(executable, graph, predictions, output, args):
    command = [executable, "-i", str(graph), "-P", str(predictions), "-o", str(output), "-n", "sample", "-k"]
    for flag, key in (("-l", "min_length"), ("-t", "bin_threshold"), ("-x", "walks"), ("-b", "bold_sd"),
                      ("-r", "repeat_sd"), ("-f", "walk_filter"), ("-e", "edge_threshold"), ("-q", "modularity")):
        command.extend([flag, str(getattr(args, key))])
    return command


def binning_contract(folder, nodes, raw, args, sample, assembly, run_id, database_id, *, classifier_version="1.0.1", allow_empty=False):
    detail = native_table(folder / "sample_results.tab",
                          ["Contig_name", "number", "length", "Bin", "Prediction", "Prob_Chromosome", "Prob_Plasmid"],
                          ["Contig_name", "Bin"])
    require(detail, "Empty final assignment table: not certified as zero bins; inspect native logs")
    membership = native_table(folder / "sample_bins.tab", ["number", "Bin"], ["number", "Bin"])
    groups = defaultdict(dict)
    for row in detail:
        name, group = row["Contig_name"], row["Bin"]
        require(name in raw and name in nodes and re.fullmatch(r"[A-Za-z0-9_.-]+", group), "Unknown bin node/group")
        number, seq = nodes[name]
        require(number == row["number"] and len(seq) == int(row["length"]), "Binner node ID/length changed")
        require(row["Prediction"] in {"Plasmid", "Chromosome", "Repeat"}, "Unknown binner role")
        require(float(row["Prob_Chromosome"]) == float(raw[name]["chromosome_fraction"])
                and float(row["Prob_Plasmid"]) == float(raw[name]["plasmid_fraction"]), "Binner changed classification scores")
        groups[group][name] = seq
    pairs = {(r["number"], r["Bin"]) for r in detail}
    require({(r["number"], r["Bin"]) for r in membership} <= pairs, "Membership contradicts final detail table")
    bins, links, summaries, expected_files = [], [], [], set()
    for group, seqs in sorted(groups.items()):
        path = folder / f"sample_bin_{group}.fasta"
        expected_files.add(path.name)
        require(fasta_records(path) == seqs, f"Bin {group}: FASTA sequences differ from final table or original graph")
        kind = ("predicted_bin" if re.fullmatch(r"\d+(?:\.0)?", group) else
                "isolated_candidate" if re.fullmatch(r"Isolated_\d+", group) else
                "unresolved_pool" if group in {"Unbinned", "Repeat_like"} else "unknown")
        require(kind != "unknown", f"Unknown final group type: {group}")
        included = kind == "predicted_bin" or (kind == "isolated_candidate" and args.include_isolated)
        summaries.append(dict(group=group, kind=kind, included=included, nodes=len(seqs),
                              length_bp=sum(map(len, seqs.values())),
                              original_labels=dict(Counter(raw[n]["final_classification"] for n in seqs)),
                              repeat_nodes=[nodes[r["Contig_name"]][0] for r in detail if r["Bin"] == group and r["Prediction"] == "Repeat"]))
        if not included:
            continue
        bin_id = f"{sample}::{group}"
        row = {key: None for key in SCHEMA["tables"]["bins"]["columns"]}
        row.update(bin_id=bin_id, sample_id=sample, fasta_path=str(path), sha256=sha256(path),
                   length_bp=sum(map(len, seqs.values())), contig_count=len(seqs), origin="native_prediction",
                   source_run_id=run_id, pair_id="A", classifier_backend="plasmidCC", binner_backend="gplasCC",
                   classifier_version=classifier_version, binner_version="1.0.1", database_id=database_id)
        bins.append(row)
        links.extend(dict(bin_id=bin_id, sample_id=sample, assembly_id=assembly, node_id=nodes[n][0]) for n in seqs)
    require(bins or allow_empty, "No accepted bins; residual-only/empty results are not certified as zero-bin success in this version")
    audit = dict(groups=summaries,
                 extra_fasta_ignored=sorted(p.name for p in folder.glob("sample_bin_*.fasta") if p.name not in expected_files),
                 raw_label_counts=dict(Counter(r["final_classification"] for r in raw.values())))
    return bins, links, audit


def inputs_for_run(args):
    require(bool(args.input) != bool(args.samplesheet), "Provide either --input with --sample-id, or --samplesheet")
    if args.input:
        records = [(args.sample_id, Path(args.input).resolve())]
    else:
        require(not args.sample_id, "--sample-id cannot be combined with --samplesheet")
        table = Path(args.samplesheet)
        with table.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            require(reader.fieldnames == ["sample_id", "assembly_gfa"], "Run samplesheet must have exactly sample_id<TAB>assembly_gfa")
            rows = list(reader)
        require(all(None not in r and r.get("assembly_gfa") for r in rows), "Malformed run samplesheet")
        records = [(r["sample_id"], (table.parent / r["assembly_gfa"]).resolve()) for r in rows]
    require(records and all(valid_id(s) and s != "cluster_id" for s, _ in records), "Invalid/missing sample ID")
    require(len({s for s, _ in records}) == len(records), "Duplicate sample IDs")
    require(len({p for _, p in records}) == len(records), "Same graph supplied for multiple samples")
    from .layout import sample_names
    sample_names([s for s, _ in records])
    return records


def run(args):
    from .layout import paths as layout_paths, analysis_files, publish_results, initialize, retire_view
    from .timeouts import Deadline, stage_timeout, validate_timeouts
    validate_timeouts(args)
    reuse_from = getattr(args, "reuse_from", None)
    plan_only = getattr(args, "reuse_plan_only", False)
    require(not plan_only or reuse_from, "--reuse-plan-only requires --reuse-from")
    for key in ("threads", "min_length", "walks", "bold_sd", "repeat_sd", "k", "sketch_size"):
        require(type(getattr(args, key)) is int and getattr(args, key) > 0, f"{key} must be positive")
    for key in ("plasmid_cutoff", "chromosome_cutoff", "bin_threshold", "walk_filter", "edge_threshold", "modularity", "threshold"):
        require(math.isfinite(getattr(args, key)) and 0 <= getattr(args, key) <= 1, f"{key} must be in 0..1")
    require(args.k <= 32 and args.chromosome_cutoff < args.plasmid_cutoff, "Invalid k or classification cutoffs")
    records = inputs_for_run(args)
    out = Path(args.output).resolve()
    require(not out.exists(), f"Output already exists: {out}")
    data_root = Path(getattr(args, '_layout_root', out)).resolve()
    shared_layout = data_root != out
    attempt_name = out.name if shared_layout else 'run-001'
    stage_paths = layout_paths(data_root, [s for s, _ in records], attempt_name)
    if shared_layout:
        require(out.parent == data_root / 'provenance/analysis', 'Invalid shared analysis record directory')
    mash_dir, network_dir = (data_root / stage_paths[k] for k in ('mash', 'network'))
    if reuse_from:
        reuse_root = Path(reuse_from).resolve()
        require(not out.is_relative_to(reuse_root) and not reuse_root.is_relative_to(out),
                "New output and reuse source must be separate, non-nested directories")
    # Native plasmidCC builds a shell command internally; do not pass unsafe paths.
    safe_path = re.compile(r"[\w./:\\-]+")
    prefix = str(Path(args.database_prefix).resolve())
    require(safe_path.fullmatch(str(out)) and safe_path.fullmatch(prefix),
            "Native author tools require output/database paths without spaces or shell metacharacters")
    database = [Path(prefix + f".{i}.cf") for i in (1, 2, 3)]
    require(all(p.is_file() and p.stat().st_size > 0 for p in database), "Missing/empty Centrifuge database index (.1/.2/.3.cf)")
    executables = {}
    for key in ("classifier", "binner", "mash_executable"):
        found = shutil.which(getattr(args, key))
        require(found is not None, f"Executable missing: {getattr(args, key)}")
        executables[key] = str(Path(found).resolve())
    env = os.environ.copy()
    env["PATH"] = str(Path(executables["classifier"]).parent) + os.pathsep + env.get("PATH", "")
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    env["PYTHONNOUSERSITE"] = "1"
    centrifuge = shutil.which("centrifuge", path=env["PATH"])
    require(centrifuge is not None, "Centrifuge is missing from classifier environment/PATH")
    executables["centrifuge"] = str(Path(centrifuge).resolve())
    fingerprint_paths = [p for _, p in records] + database + [Path(p) for p in executables.values()]
    if args.samplesheet:
        fingerprint_paths.append(Path(args.samplesheet))
    require(all(not p.is_relative_to(out) for p in fingerprint_paths), "Output cannot contain inputs/tools/database")
    fingerprints = {str(p): sha256(p) for p in fingerprint_paths}
    for _, path in records:
        graph_nodes(path)
        require(sha256(path) == fingerprints[str(path)], "Graph changed during preflight")
    database_id = "sha256:" + hashlib.sha256("".join(fingerprints[str(p)] for p in database).encode()).hexdigest()
    environment_before = {}
    environment = environment_identity(executables, snapshot=environment_before)
    environment_before['identity'] = environment
    environment_before['captured_at'] = now()
    reuse_identities = identities(args, records, fingerprints, database_id, executables, environment)
    reuse_report, old_record = (plan_reuse(reuse_root, reuse_identities, len(records)) if reuse_from else (None, None))
    if plan_only:
        out.mkdir(parents=True, exist_ok=False)
        save_json(out / "reuse_report.json", reuse_report)
        for stage, decision in reuse_report["stages"].items():
            print(f"{stage}: {decision['action']}: {'; '.join(decision['reasons'])}")
        return True, {"issues": [], "plan_only": True}
    out.mkdir(parents=True, exist_ok=False)
    if not shared_layout:
        initialize(out)
    for kind in ('classification', 'binning'):
        for sample, _ in records:
            retire_view(data_root, f'{kind}/{sample}')
    for kind in ('mash', 'network'):
        retire_view(data_root, kind)
    save_json(out / 'environment_before.json', environment_before)
    if reuse_report:
        save_json(out / "reuse_report.json", reuse_report)
    (out / "logs").mkdir()
    standard = out / "standard"
    standard.mkdir()
    run_id = uuid4().hex
    record = dict(run_id=run_id, software_version=__version__, status="running", started_at=now(), finished_at=None,
                  output_layout=2, artifact_root=str(data_root), stage_paths=stage_paths,
                  matrix=(network_dir / 'cluster_isolate_bin_derived.tsv').relative_to(data_root).as_posix(),
                  argv=args.argv, configuration=configuration_record(args), commands=[], issues=[],
                  input_sha256=fingerprints, executables=executables, database_id=database_id,
                  environment={k: env[k] for k in ("PATH", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
                  limitations=["GFA entry only; no QC/assembly", "no automatic resume or certified zero-bin path",
                               "gplas stochastic walks: no seed interface", "edge-threshold is passed but no core effect was verified",
                               "species/database compatibility is user-declared; classification accuracy is not measured"],
                  software_files_sha256={p.name: sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in {".py", ".json"}},
                  sample_audits={}, reuse_identities=reuse_identities, dependency_identity=environment,
                  reuse_source=reuse_report)
    stages = [dict(sample_id=s, stage=stage, status="pending", reason=None, started_at=None, finished_at=None, exit_code=None)
              for s, _ in records for stage in ("classify", "bin", "cluster", "matrix")]
    active = None
    active_budget = None
    record["stage_timeout_seconds"] = {s: stage_timeout(args, s) for s in ("classify", "bin", "mash")}

    def checkpoint():
        write_table(out / "stage_status.tsv", "stage_status", stages)
        save_json(out / "run.json", record)

    def execute(label, argv, cwd):
        budget = active_budget or Deadline(getattr(args, "timeout", None))
        wait_seconds = budget.remaining()
        command = dict(argv=argv, cwd=str(cwd), started_at=now(), finished_at=None, exit_code=None,
                       timeout_seconds=budget.seconds, wait_timeout_seconds=wait_seconds,
                       stdout=f"logs/{label}.stdout", stderr=f"logs/{label}.stderr")
        record["commands"].append(command)
        checkpoint()
        with (out / command["stdout"]).open("wb") as stdout, (out / command["stderr"]).open("wb") as stderr:
            # A separate process group lets a timeout terminate nested Centrifuge as well.
            process = subprocess.Popen(argv, cwd=cwd, stdout=stdout, stderr=stderr, env=env,
                                       start_new_session=(os.name == "posix"))
            try:
                command["exit_code"] = process.wait(timeout=wait_seconds)
            except subprocess.TimeoutExpired as error:
                if os.name == "posix":
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                else:
                    process.kill()
                command["exit_code"] = process.wait()
                command["timed_out"] = True
                command["termination_reason"] = "timeout"
                raise ValueError(f"{label}: timeout after {budget.seconds}s native-stage budget; see {command['stderr']}") from error
            finally:
                command["finished_at"] = now()
                checkpoint()
        require(command["exit_code"] == 0, f"{label}: exit {command['exit_code']}; see {command['stderr']}")
        return (out / command["stdout"]).read_text(encoding="utf-8", errors="replace")

    def start_stage(sample, stage):
        nonlocal active_budget
        active_budget = Deadline(stage_timeout(args, stage))
        row = next(r for r in stages if r["sample_id"] == sample and r["stage"] == stage)
        row.update(status="running", started_at=now())
        print(f"[{sample}] {stage}", flush=True)
        checkpoint()
        return row

    checkpoint()
    all_bins, bin_nodes, predictions, mappings, samples, input_rows, assemblies = [], [], [], [], [], [], []
    try:
        reused = {s for s, d in reuse_report["stages"].items() if d["action"] == "reuse"} if reuse_report else set()
        if reused:
            require(sha256(reuse_root / "run.json") == reuse_report["source_run_sha256"],
                    "Source run record changed after planning")
            old_root = Path(reuse_report['artifact_root'])
            replacements = []
            for kind in ('classification', 'binning'):
                for sample in stage_paths[kind]:
                    replacements.append((old_record['stage_paths'][kind][sample] + '/', stage_paths[kind][sample] + '/'))
            replacements.append((old_record['stage_paths']['mash'] + '/', stage_paths['mash'] + '/'))
            def renamed(name):
                for source, target in replacements:
                    if name.startswith(source):
                        return target + name[len(source):]
                raise ValueError('Unexpected reuse artifact: ' + name)
            for stage in ("classify", "bin", "mash"):
                if stage in reused:
                    copy_verified(old_root, data_root, old_record["outputs_sha256"],
                                  [n for n in reuse_report["stages"][stage]["verified_outputs"]
                                   if any(n.startswith(p) for p, _ in replacements)], rename=renamed)
        for key, name in (("classifier", "plasmidCC"), ("binner", "gplasCC")):
            if "bin" in reused or ("classify" in reused and key == "classifier"):
                continue
            text = execute(key + "_version", [executables[key], "--version"], out)
            require(re.search(rf"\b{re.escape(name)} version 1\.0\.1\s*$", text), f"Unsupported {name} version: {text.strip()}")
        if "classify" not in reused:
            execute("centrifuge_version", [executables["centrifuge"], "--version"], out)
        for index, (sample, source) in enumerate(records, 1):
            classify = data_root / stage_paths['classification'][sample]
            binned = data_root / stage_paths['binning'][sample]
            classify.mkdir(parents=True, exist_ok=True)
            graph = classify / "input.gfa"
            if "classify" not in reused:
                shutil.copyfile(source, graph)
            require(sha256(graph) == fingerprints[str(source)], "Input changed while staging")
            nodes = graph_nodes(graph)
            assembly = "sha256:" + fingerprints[str(source)]
            input_rows.append(dict(sample_id=sample, role="gfa", absolute_path=str(source), size_bytes=source.stat().st_size,
                                   sha256=fingerprints[str(source)], source_stage="assembly", source_run_id=None, selected=True))
            assemblies.append(dict(sample_id=sample, fasta_path=None, gfa_path=str(graph), assembler=None,
                                   assembler_version=None, assembly_id=assembly, validation_status="Unicycler_format_checked_origin_not_verified"))
            extract = classify / 'extract'
            for path in (extract, classify, binned):
                path.mkdir(parents=True, exist_ok=True)
            active = start_stage(sample, "classify")
            if "classify" not in reused:
                execute(f"{index:04d}_extract", extract_command(executables["binner"], graph, extract, args), extract)
            extracted = extract / "gplas_input/sample_contigs.fasta"
            require(fasta_records(extracted) == {n: seq for n, (_, seq) in nodes.items() if len(seq) >= args.min_length},
                    "Extracted node names/sequences differ from GFA")
            if "classify" not in reused:
                execute(f"{index:04d}_classify", classify_command(executables["classifier"], extracted, classify, prefix, args), classify)
            raw, pred, mapping = classification_contract(classify / "sample", nodes, args, sample, assembly)
            upstream_digests = {p: sha256(p) for p in (graph, extracted,
                                classify / "sample/sample_centrifuge_classified.txt", classify / "sample/sample_gplas.tab")}
            predictions.extend(pred); mappings.extend(mapping)
            active.update(status="success", finished_at=now(), exit_code=0,
                          reason="verified_reuse" if "classify" in reused else None)
            active = start_stage(sample, "bin")
            command = bin_command(executables["binner"], graph, classify / "sample/sample_gplas.tab", binned, args)
            if "bin" not in reused:
                execute(f"{index:04d}_bin", command, binned)
            require(all(sha256(p) == digest for p, digest in upstream_digests.items()), "Binning modified an upstream input")
            bins, links, audit = binning_contract(binned / "results", nodes, raw, args, sample, assembly, run_id, database_id)
            all_bins.extend(bins); bin_nodes.extend(links)
            record["sample_audits"][sample] = dict(classification_directory=str(classify), binning_directory=str(binned), **audit)
            active.update(status="success", finished_at=now(), exit_code=0,
                          reason="verified_reuse" if "bin" in reused else None)
            active = None
            samples.append(dict(sample_id=sample, species=args.species, entry_stage="assembly", selected_source="assembly",
                                status="success", reason=None, target="matrix", planning_status="ready",
                                capabilities=["classify", "bin", "cluster", "matrix"], import_complete=False, bin_count=len(bins)))
            checkpoint()
        for name, rows in (("samples", samples), ("inputs", input_rows), ("assemblies", assemblies), ("nodes", mappings),
                           ("predictions", predictions), ("bins", all_bins), ("bin_nodes", bin_nodes), ("stage_status", stages)):
            write_table(standard / f"{name}.tsv", name, rows)
        for sample, _ in records:
            start_stage(sample, "cluster")
        shared = dict(samples=str(standard / "samples.tsv"), bins=str(standard / "bins.tsv"),
                      stage_status=str(standard / "stage_status.tsv"), target="matrix", allow_partial=False, argv=args.argv)
        if "mash" in reused:
            adopt_mash(data_root, standard, reuse_report, stage_paths['mash'])
        else:
            ok, validation = mash(SimpleNamespace(**shared, output=str(mash_dir), executable=executables["mash_executable"],
                                                  k=args.k, sketch_size=args.sketch_size, threads=args.threads, timeout=stage_timeout(args, "mash"),
                                                  process_env=env))
            require(ok, "Mash failed: " + str(validation["issues"]))
        ok, validation = network(SimpleNamespace(**shared, output=str(network_dir), distances=str(mash_dir / 'distances.tsv'),
                                                 threshold=args.threshold, boundary=args.boundary, distance_origin="mash",
                                                 mash_run=str(mash_dir), sample_audits=record['sample_audits']))
        require(ok, "Network failed: " + str(validation["issues"]))
        for path, digest in fingerprints.items():
            require(sha256(path) == digest, f"Input/database/executable changed during run: {path}")
        configuration_record(args)
        environment_after = {}
        actual_environment = environment_identity(executables, snapshot=environment_after)
        environment_after['identity'] = actual_environment
        environment_after['captured_at'] = now()
        save_json(out / 'environment_after.json', environment_after)
        save_json(out / 'environment_diff.json', environment_changes(environment_before, environment_after))
        require(actual_environment == environment, "Tool environment changed during run; see environment_diff.json")
        require(identities(args, records, fingerprints, database_id, executables, environment) == reuse_identities,
                "Workflow source changed during run")
        if reused:
            require(sha256(reuse_root / "run.json") == reuse_report["source_run_sha256"],
                    "Source run record changed during reuse")
            for stage in reused:
                verify_outputs(Path(reuse_report['artifact_root']), old_record["outputs_sha256"],
                               reuse_report["stages"][stage]["verified_outputs"])
        stages[:] = read_table(network_dir / "stage_status.tsv", "stage_status")
        clusters = read_table(network_dir / "clusters.tsv", "clusters")
        summary = ["GFA -> plasmidCC -> gplasCC -> Mash -> network/matrix: PASS",
                   f"Verified reused stages: {', '.join(sorted(reused)) or 'none'}",
                   f"Samples: {len(samples)}; accepted bins: {len(all_bins)}; clusters: {len({r['cluster_id'] for r in clusters})}",
                   "Predictions only; no truth-based accuracy or complete-plasmid claim.",
                   "", f"{'Sample':<22} {'Group':<16} {'Type':<20} {'Nodes':>6} {'bp':>10} {'Use':>5}"]
        for sample, audit in record["sample_audits"].items():
            summary.append(f"Sample ID: {sample}; raw classifications: {audit['raw_label_counts']}")
            for g in audit["groups"]:
                summary.append(f"{sample[:22]:<22} {g['group'][:16]:<16} {g['kind']:<20} {g['nodes']:>6} {g['length_bp']:>10} {str(g['included']):>5}")
        (out / "summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
        print("\n".join(summary), flush=True)
        record.update(status="success", exit_code=0, distance_lineage="verified_native_mash")
        if not shared_layout:
            publish_results(data_root, out, record)
            record['matrix'] = 'results/cluster_isolate_bin_derived.tsv'
    except (ValueError, OSError, UnicodeError, csv.Error) as error:
        record["issues"].append(dict(severity="error", code="run_failed", message=str(error),
                                     sample_id=active["sample_id"] if active else None))
        record.update(status="failed", exit_code=2)
        for stage in stages:
            if stage["status"] == "running":
                stage.update(status="failed", reason=str(error), finished_at=now(), exit_code=2)
            elif stage["status"] == "pending":
                stage.update(status="not_analyzed", reason="upstream_failed")
        # A late provenance failure must not leave a publishable final matrix.
        record['matrix'] = None
        if network_dir.exists():
            rejected = network_dir.with_name(network_dir.name + '-rejected')
            network_dir.rename(rejected)
            stage_paths['network'] = rejected.relative_to(data_root).as_posix()
    record["finished_at"] = now()
    record["outputs_sha256"] = {p.relative_to(data_root).as_posix(): sha256(p)
                               for p in analysis_files(data_root, out, stage_paths)}
    checkpoint()
    return record["status"] == "success", record
