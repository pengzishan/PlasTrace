"""Discover, validate and fingerprint inputs without running analysis tools."""

from collections import defaultdict
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import tempfile
from urllib.parse import quote
from uuid import uuid4

from . import __version__
from .contracts import SCHEMA_VERSION, configuration_record, sha256, valid_id, write_table
from .formats import FASTA_SUFFIXES, READ_SUFFIXES, check_fasta, check_gfa, check_paired_fastq

FILE_ROLES = {"read1": "reads", "read2": "reads", "assembly_fasta": "assembly",
              "assembly_gfa": "assembly", "predictions": "classification"}
SHEET_FIELDS = set(FILE_ROLES) | {"sample_id", "bins_dir", "bins_complete", "source_run_id"}
TARGETS = ("scan", "classify", "bin", "cluster", "matrix", "report")


class ScanError(ValueError):
    pass


def now():
    return datetime.now(timezone.utc).isoformat()


def issue(issues, code, message, sample=None, severity="error"):
    issues.append({"severity": severity, "code": code, "sample_id": sample, "message": message})


def candidate():
    return {"files": defaultdict(list), "metadata": {}, "bins_dir": None,
            "complete": False, "source_run_id": None}


def table_rows(path):
    path = Path(path).resolve()
    if path.suffix.lower() not in {".tsv", ".csv"}:
        raise ScanError("Tables must be UTF-8 TSV/CSV; XLSX is not implemented")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t" if path.suffix.lower() == ".tsv" else ",")
        fields = reader.fieldnames
        if not fields or "sample_id" not in fields or len(fields) != len(set(fields)):
            raise ScanError(f"Missing sample_id or duplicate table headers: {path}")
        seen = set()
        rows = []
        for number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ScanError(f"Wrong column count: {path}:{number}")
            if any(any(c in value for c in "\r\n\t") for value in row.values()):
                raise ScanError(f"Multiline/tab cells are not supported: {path}:{number}")
            row = {key: value.strip() for key, value in row.items()}
            sample = row["sample_id"]
            if not valid_id(sample) or sample in seen:
                raise ScanError(f"Invalid or duplicate sample_id: {path}:{number}: {sample!r}")
            seen.add(sample)
            rows.append({key: (None if value in {"", "NA"} else value) for key, value in row.items()})
    return rows


def sheet_candidates(path):
    base = Path(path).resolve().parent
    result = {}
    for row in table_rows(path):
        sample = row["sample_id"]
        data = candidate()
        for role in FILE_ROLES:
            if row.get(role):
                data["files"][role].append((base / row[role]).resolve())
        if row.get("bins_dir"):
            data["bins_dir"] = (base / row["bins_dir"]).resolve()
        complete = row.get("bins_complete")
        if complete not in {None, "true", "false"}:
            raise ScanError(f"{sample}: bins_complete must be true, false or empty")
        if complete == "true" and data["bins_dir"] is None:
            raise ScanError(f"{sample}: bins_complete requires bins_dir")
        data["complete"] = complete == "true"
        data["source_run_id"] = row.get("source_run_id")
        data["metadata"] = {key: value for key, value in row.items() if key not in SHEET_FIELDS}
        result[sample] = data
    return result


def add_file(result, sample, role, path, issues):
    if not valid_id(sample):
        issue(issues, "invalid_sample_id", f"Invalid sample ID inferred from {path}")
        return
    result.setdefault(sample, candidate())["files"][role].append(path.resolve())


def discover(root, input_type, sample_id, issues):
    result = {}
    if root.is_file() and input_type == "assembly" and root.suffix.lower() in FASTA_SUFFIXES | {".gfa"}:
        sample = sample_id or root.stem
        if not sample_id and root.stem in {"assembly", "contigs", "scaffolds"}:
            issue(issues, "ambiguous_sample_id", "Provide --sample-id for a generic assembly filename")
        else:
            add_file(result, sample, "assembly_gfa" if root.suffix.lower() == ".gfa" else "assembly_fasta", root, issues)
        return result
    if not root.is_dir():
        issue(issues, "input_not_directory", f"Directory input required without a samplesheet: {root}")
        return result
    if input_type == "auto":
        folders = {name: root / name for name in ("fastq", "assembly", "plasmid_bins") if (root / name).is_dir()}
        if folders:
            if "fastq" in folders:
                discover_reads(folders["fastq"], result, issues)
            if "assembly" in folders:
                discover_assembly(folders["assembly"], result, issues)
            if "plasmid_bins" in folders:
                discover_bins(folders["plasmid_bins"], result, issues)
            if (root / "clusters").exists():
                issue(issues, "cluster_import_not_implemented", "Cluster-assignment import has a contract but is not implemented by scan", severity="warning")
            return result
        if root.name in {"fastq", "assembly", "plasmid_bins"}:
            input_type = {"fastq": "fastq", "assembly": "assembly", "plasmid_bins": "bins"}[root.name]
        elif any(p.is_file() and p.name.lower().endswith(READ_SUFFIXES) for p in root.iterdir()):
            input_type = "fastq"
        else:
            if (root / "clusters").exists():
                issue(issues, "cluster_import_not_implemented", "Cluster-assignment input is specified but its importer is not implemented yet")
            else:
                issue(issues, "ambiguous_input_role", "Use a standard input layout, --samplesheet, or --input-type (assembly/bins); FASTA extensions do not identify biological roles")
            return result
    if input_type == "fastq":
        discover_reads(root, result, issues, sample_id)
    elif input_type == "assembly":
        discover_assembly(root, result, issues, sample_id)
    else:
        discover_bins(root, result, issues, sample_id)
    return result


def discover_reads(root, result, issues, sample_id=None):
    nested_prefixes = defaultdict(set)
    for path in sorted(root.rglob("*")):
        if not path.is_file() or not path.name.lower().endswith(READ_SUFFIXES):
            continue
        relative = path.relative_to(root)
        if len(relative.parts) > 2:
            issue(issues, "unsupported_layout", f"FASTQ layout is deeper than one sample directory: {path}")
            continue
        stem = path.name
        for suffix in READ_SUFFIXES:
            if stem.lower().endswith(suffix):
                stem = stem[:-len(suffix)]
                break
        match = re.fullmatch(r"(.+)_(?:R)?([12])", stem)
        if path.parent == root:
            if not match:
                if sample_id and stem in {"R1", "R2"}:
                    sample, mate = sample_id, stem[-1]
                else:
                    issue(issues, "unrecognized_read_name", f"Cannot infer paired read role: {path}")
                    continue
            else:
                sample, mate = sample_id or match[1], match[2]
                if re.search(r"_L\d{3}$", match[1], re.IGNORECASE):
                    issue(issues, "ambiguous_lane", f"Lane-specific names need explicit sample mapping: {path}", sample)
        elif stem in {"R1", "R2"} or match:
            sample = path.parent.name
            mate = stem[-1] if stem in {"R1", "R2"} else match[2]
            prefix = "" if stem in {"R1", "R2"} else match[1]
            nested_prefixes[sample].add(prefix)
        else:
            issue(issues, "unrecognized_read_name", f"Sample subdirectories require R1/R2 file names: {path}")
            continue
        add_file(result, sample, f"read{mate}", path, issues)
    for sample, prefixes in nested_prefixes.items():
        if len(prefixes) > 1:
            issue(issues, "ambiguous_read_prefix", "Different read prefixes in one sample directory; provide a samplesheet", sample)


def discover_assembly(root, result, issues, sample_id=None):
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.suffix.lower() not in FASTA_SUFFIXES | {".gfa"}:
            continue
        if len(path.relative_to(root).parts) > 2:
            issue(issues, "unsupported_layout", f"Assembly layout is deeper than one sample directory: {path}")
            continue
        sample = path.parent.name if path.parent != root else (sample_id or path.stem)
        if path.parent == root and not sample_id and path.stem in {"assembly", "contigs", "scaffolds"}:
            issue(issues, "ambiguous_sample_id", f"Provide --sample-id or a samplesheet for {path}")
            continue
        add_file(result, sample, "assembly_gfa" if path.suffix.lower() == ".gfa" else "assembly_fasta", path, issues)


def discover_bins(root, result, issues, sample_id=None):
    for path in sorted(root.iterdir()):
        if path.is_dir():
            sample = path.name
            if valid_id(sample):
                data = result.setdefault(sample, candidate())
                data["bins_dir"] = path.resolve()
            else:
                issue(issues, "invalid_sample_id", f"Invalid sample directory: {path}")
        elif path.suffix.lower() in FASTA_SUFFIXES:
            if not sample_id:
                issue(issues, "ambiguous_sample_id", "Flat bins require --sample-id or a samplesheet")
            else:
                result.setdefault(sample_id, candidate())["bins_dir"] = root.resolve()


def merge_metadata(data, path, issues):
    extras = []
    if not path:
        return extras
    for row in table_rows(path):
        sample = row.pop("sample_id")
        if sample not in data:
            extras.append({"sample_id": sample, **row})
            continue
        for key, value in row.items():
            previous = data[sample]["metadata"].get(key)
            if previous is not None and value is not None and previous != value:
                issue(issues, "metadata_conflict", f"Conflicting metadata field: {key}", sample)
            elif value is not None:
                data[sample]["metadata"][key] = value
    return extras


def bin_files(path):
    if not path.is_dir():
        raise ValueError(f"Missing bins directory: {path}")
    if any(p.is_dir() for p in path.iterdir()):
        raise ValueError("Bins directory must contain bin files directly, not nested directories")
    files = [p.resolve() for p in sorted(path.iterdir()) if p.is_file() and p.suffix.lower() in FASTA_SUFFIXES]
    unbinned = [p for p in files if "unbinned" in p.stem.lower()]
    return [p for p in files if p not in unbinned], unbinned


def route(data, requested, issues, sample):
    available = []
    if data["files"].get("read1") or data["files"].get("read2"):
        available.append("reads")
    if data["files"].get("assembly_fasta") or data["files"].get("assembly_gfa"):
        available.append("assembly")
    if data["bins_dir"] is not None:
        available.append("bins")
    if requested:
        if requested not in available:
            issue(issues, "missing_entry_stage", f"Requested --from {requested} is unavailable", sample)
            return None
        return requested
    if len(available) > 1:
        issue(issues, "ambiguous_entry_stage", "Overlapping inputs require --from or a samplesheet containing only the selected source", sample)
        return None
    if not available:
        issue(issues, "no_sample_data", "Sample has no reads, assembly or bins input", sample)
        return None
    return available[0]


def analysis_stage_rows(sample, entry, status, reason, capabilities, target):
    """Explicitly distinguish planned, imported and unexecuted analysis stages."""
    path = {"reads": ["qc", "assemble", "classify", "bin", "cluster", "matrix", "report"],
            "assembly": ["classify", "bin", "cluster", "matrix", "report"],
            "bins": ["cluster", "matrix", "report"]}.get(entry, [])
    if entry == "assembly" and "bin" not in capabilities:
        path = ["classify", "report"]
    if entry == "bins" and "matrix" not in capabilities:
        path = ["cluster", "report"]
    if target in path:
        path = path[:path.index(target) + 1]
    rows = []
    for stage in ("qc", "assemble", "classify", "bin", "cluster", "matrix", "report"):
        stage_state, why = "not_analyzed", "not_in_selected_route"
        if status in {"failed", "not_analyzed"}:
            why = reason or "input_not_eligible"
        elif entry == "bins" and stage == "bin":
            stage_state, why = "imported", "external_unverified"
        elif target == "scan":
            why = "scan_only"
        elif stage in path:
            stage_state, why = "pending", None
        elif entry == "assembly" and stage in {"bin", "cluster", "matrix"} and "bin" not in capabilities:
            why = "missing_or_unverified_assembly_graph"
        elif entry == "bins" and stage == "matrix" and "matrix" not in capabilities:
            why = "incomplete_import"
        rows.append({"sample_id": sample, "stage": stage, "status": stage_state, "reason": why,
                     "started_at": None, "finished_at": None, "exit_code": None})
    return rows


def scan(args):
    root = Path(args.input).resolve()
    out = Path(args.output).resolve()
    if not root.exists():
        raise ScanError(f"Input path does not exist: {root}")
    if out == root or out.is_relative_to(root) or root.is_relative_to(out):
        raise ScanError("Input and output directories must be separate, non-nested paths")
    if out.exists():
        raise ScanError(f"Output already exists; choose a new run directory: {out}")
    if args.sample_id and not valid_id(args.sample_id):
        raise ScanError("Invalid --sample-id")
    if args.samplesheet and (args.input_type != "auto" or args.sample_id):
        raise ScanError("--samplesheet cannot be combined with --input-type/--sample-id")
    start = now()
    issues = []
    if args.samplesheet:
        data = sheet_candidates(args.samplesheet)
        ignored_issues = []
        discovered = discover(root, "auto", None, ignored_issues) if root.is_dir() else {}
        extra_samples = sorted(set(discovered) - set(data))
    else:
        data = discover(root, args.input_type, args.sample_id, issues)
        extra_samples = []
    if not data:
        issue(issues, "no_inputs", "No samples in the selected input scope")
    metadata_only = merge_metadata(data, args.metadata, issues)
    samples, inputs, stages, bins, details, overrides = [], [], [], [], {}, []
    used = {}
    for sample, item in sorted(data.items()):
        stage = route(item, args.from_stage, issues, sample)
        errors_before = sum(i["severity"] == "error" and i["sample_id"] == sample for i in issues)
        species = item["metadata"].get("species")
        if args.species is not None:
            if species != args.species:
                overrides.append({"sample_id": sample, "field": "species", "original": species, "effective": args.species, "source": "CLI"})
            species = args.species
        if not species and stage in {"reads", "assembly"}:
            issue(issues, "model_not_selected", "No species/model selected; scan does not select or validate databases", sample, "warning")
        for role, paths in item["files"].items():
            if len(paths) > 1:
                issue(issues, "duplicate_input_role", f"Multiple files for {role}; no lane or assembly merging is inferred", sample)
        if item["files"].get("predictions"):
            issue(issues, "prediction_mapping_unverified", "External predictions are fingerprinted only; format and node mapping validation belongs to the pending classify/bin adapter", sample, "warning")
        current = {}
        for role, paths in item["files"].items():
            for path in paths:
                if not path.is_file():
                    issue(issues, "missing_input_file", f"Missing {role}: {path}", sample)
                    continue
                key = str(path)
                if key in used and used[key] != (sample, role):
                    issue(issues, "reused_input_file", f"File also assigned to {used[key]}: {path}", sample)
                used[key] = (sample, role)
                try:
                    inputs.append({"sample_id": sample, "role": role, "absolute_path": key,
                                   "size_bytes": path.stat().st_size, "sha256": sha256(path),
                                   "source_stage": FILE_ROLES[role], "source_run_id": item["source_run_id"],
                                   "selected": FILE_ROLES[role] == stage})
                    current[role] = path
                except OSError as error:
                    issue(issues, "input_read_error", str(error), sample)
        info = {}
        capabilities = []
        sample_bins = []
        if stage is not None:
            try:
                if stage == "reads":
                    if "read1" not in current or "read2" not in current:
                        raise ValueError("Paired reads require both read1 and read2")
                    if current["read1"] == current["read2"]:
                        raise ValueError("read1 and read2 cannot point to the same file")
                    info = check_paired_fastq(current["read1"], current["read2"])
                    capabilities = ["classify", "bin", "cluster", "matrix", "report"]
                elif stage == "assembly":
                    if "assembly_fasta" in current:
                        info["fasta"] = check_fasta(current["assembly_fasta"])
                    if "assembly_gfa" in current:
                        info["gfa"] = check_gfa(current["assembly_gfa"])
                        if info["gfa"]["graph_adapter"] != "unicycler_candidate":
                            issue(issues, "graph_adapter_unverified", "GFA passes structural checks but requires a validated tool adapter", sample, "warning")
                        if "assembly_fasta" in current:
                            issue(issues, "fasta_graph_mapping_unverified", "Both files retained; sequence/path correspondence is not verified by scan. Graph-based execution must use sequences extracted from the selected graph", sample, "warning")
                    if not info:
                        raise ValueError("No readable assembly input")
                    capabilities = ["classify", "report"]
                    if info.get("gfa", {}).get("graph_adapter") == "unicycler_candidate":
                        capabilities = ["classify", "bin", "cluster", "matrix", "report"]
                else:
                    files, unbinned = bin_files(item["bins_dir"])
                    if unbinned:
                        issue(issues, "unbinned_excluded", "Unbinned FASTA sets are not imported as individual bins", sample, "warning")
                    if not files and not item["complete"]:
                        raise ValueError("Empty bins directory has no explicit complete-import declaration")
                    local_ids = set()
                    for path in files:
                        if path.stem in local_ids:
                            raise ValueError(f"Duplicate local bin name across file extensions: {path.stem}")
                        local_ids.add(path.stem)
                        facts = check_fasta(path)
                        fingerprint = sha256(path)
                        key = str(path)
                        if key in used:
                            raise ValueError(f"Bin file is assigned more than once: {path}")
                        used[key] = (sample, "bin_fasta")
                        inputs.append({"sample_id": sample, "role": "bin_fasta", "absolute_path": key,
                                       "size_bytes": path.stat().st_size, "sha256": fingerprint,
                                       "source_stage": "bins", "source_run_id": item["source_run_id"], "selected": True})
                        row = {key: None for key in ("source_run_id", "pair_id", "classifier_backend", "binner_backend", "classifier_version", "binner_version", "model_id", "database_id", "database_version")}
                        row.update({"bin_id": f"{quote(sample, safe='')}::{quote(path.stem, safe='')}",
                                    "sample_id": sample, "fasta_path": str(path), "sha256": fingerprint,
                                    "length_bp": facts["length_bp"], "contig_count": facts["record_count"],
                                    "origin": "external_unverified", "source_run_id": item["source_run_id"]})
                        sample_bins.append(row)
                    info = {"bin_count": len(files), "complete_import_declared": item["complete"]}
                    capabilities = ["cluster", "report"]
                    if item["complete"]:
                        capabilities.append("matrix")
            except (ValueError, OSError, EOFError, UnicodeError) as error:
                issue(issues, "invalid_input_content", str(error), sample)
        # Scan records capabilities only; execution also needs environments/models/resources.
        blocking = None
        if stage and args.target not in {"scan", "report"} and args.target not in capabilities:
            if stage == "assembly" and "assembly_gfa" not in current:
                blocking = "missing_assembly_graph"
            elif stage == "bins" and args.target == "matrix" and not item["complete"]:
                blocking = "incomplete_import"
            else:
                blocking = "unsupported_target_from_input"
            severity = "warning" if args.allow_partial else "error"
            issue(issues, blocking, f"Cannot reach target {args.target} from the selected input", sample, severity)
        sample_errors = [i for i in issues if i["sample_id"] == sample and i["severity"] == "error"]
        invalid = bool(sample_errors) and (errors_before > 0 or any(i["code"] != blocking for i in sample_errors))
        if invalid:
            planning, status, reason = "invalid", "failed", sample_errors[0]["code"]
            capabilities = []
        elif blocking:
            planning, status, reason = "blocked", "not_analyzed", blocking
        else:
            planning = "limited" if stage == "assembly" and "bin" not in capabilities else "ready"
            status, reason = ("imported", None) if stage == "bins" else ("pending", None)
        if not invalid:
            bins.extend(sample_bins)
        details[sample] = info
        samples.append({"sample_id": sample, "species": species, "entry_stage": stage,
                        "selected_source": stage, "status": status, "reason": reason, "target": args.target,
                        "planning_status": planning, "capabilities": capabilities,
                        "import_complete": stage == "bins" and item["complete"] and not invalid,
                        "bin_count": len(sample_bins) if stage == "bins" and not invalid else None})
        scan_ok = not sample_errors
        stages.append({"sample_id": sample, "stage": "scan", "status": "success" if scan_ok else "failed",
                       "reason": None if scan_ok else sample_errors[0]["code"], "started_at": start,
                       "finished_at": now(), "exit_code": 0 if scan_ok else 2})
        stages.extend(analysis_stage_rows(sample, stage, status, reason, capabilities, args.target))
    for row in sorted(metadata_only, key=lambda r: r["sample_id"]):
        sample = row["sample_id"]
        samples.append({"sample_id": sample, "species": row.get("species"), "entry_stage": None,
                        "selected_source": None, "status": "not_analyzed", "reason": "metadata_only",
                        "target": args.target, "planning_status": "excluded", "capabilities": [],
                        "import_complete": False, "bin_count": None})
        stages.append({"sample_id": sample, "stage": "scan", "status": "not_analyzed", "reason": "metadata_only",
                       "started_at": None, "finished_at": None, "exit_code": None})
        stages.extend(analysis_stage_rows(sample, None, "not_analyzed", "metadata_only", [], args.target))
    errors = [item for item in issues if item["severity"] == "error"]
    success = not errors
    if args.allow_partial and not any(row["planning_status"] in {"ready", "limited"} for row in samples):
        issue(issues, "no_eligible_samples", "Partial output has no valid input for the target")
        success = False
    validation = {"schema_version": SCHEMA_VERSION, "valid": success, "issues": issues,
                  "details": details, "extra_directory_samples_not_selected": extra_samples,
                  "scope": "input structure and target planning only; tool/model compatibility not verified"}
    config = {"input": str(root), "output": str(out), "samplesheet": str(Path(args.samplesheet).resolve()) if args.samplesheet else None,
              "metadata": str(Path(args.metadata).resolve()) if args.metadata else None,
              "input_type": args.input_type, "sample_id": args.sample_id, "from": args.from_stage,
              "target": args.target, "species": args.species, "allow_partial": args.allow_partial,
              "fastq_check": "full", "overrides": overrides}
    config["configuration"] = configuration_record(args)
    control_files = []
    if config["configuration"] and config["configuration"]["file"]:
        source = config["configuration"]["file"]
        control_files.append({"role": "config", "path": source["path"], "sha256": source["sha256"]})
    for role, value in (("samplesheet", args.samplesheet), ("metadata", args.metadata)):
        if value:
            path = Path(value).resolve()
            control_files.append({"role": role, "path": str(path), "sha256": sha256(path)})
    metadata = [{"sample_id": sample, **item["metadata"]} for sample, item in sorted(data.items())] + metadata_only
    payload = {"samples": sorted(samples, key=lambda row: row["sample_id"]),
               "inputs": sorted(inputs, key=lambda row: (row["sample_id"], row["role"], row["absolute_path"])),
               "stage_status": sorted(stages, key=lambda row: (row["sample_id"], row["stage"])),
               "bins": sorted(bins, key=lambda row: row["bin_id"])}
    publish(out, payload, validation, config, metadata, control_files, start, success, args.argv)
    return success, validation


def publish(out, payload, validation, config, metadata, control_files, start, success, argv):
    out.parent.mkdir(parents=True, exist_ok=True)
    lock = out.parent / f".{out.name}.scan.lock"
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError as error:
        raise ScanError(f"Output is locked by another scan: {lock}") from error
    os.close(descriptor)
    try:
        if out.exists():
            raise ScanError(f"Output already exists: {out}")
        temp = Path(tempfile.mkdtemp(prefix=f".{out.name}.scan-", dir=out.parent))
        for name, rows in payload.items():
            write_table(temp / f"{name}.tsv", name, rows)
        for filename, value in (("validation.json", validation), ("resolved_config.json", config), ("metadata.json", metadata)):
            (temp / filename).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        output_hashes = {path.name: sha256(path) for path in sorted(temp.iterdir())}
        stage = {"schema_version": SCHEMA_VERSION, "software_version": __version__, "stage": "scan",
                 "run_id": uuid4().hex,
                 "status": "success" if success else "failed", "exit_code": 0 if success else 2,
                 "started_at": start, "finished_at": now(), "argv": argv,
                 "effective_config": config, "control_files": control_files,
                 "outputs_sha256": output_hashes,
                 "software_files_sha256": {path.name: sha256(path) for path in sorted(Path(__file__).parent.iterdir()) if path.suffix in {".py", ".json"}},
                 "analysis_executed": False, "matrix_eligibility_not_established_for_pending_samples": True}
        (temp / "stage.json").write_text(json.dumps(stage, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        if out.exists():
            raise ScanError(f"Output appeared during scan; no overwrite: {out}")
        temp.rename(out)
    finally:
        lock.unlink(missing_ok=True)
