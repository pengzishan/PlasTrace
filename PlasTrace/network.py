"""Complete bin-distance tables -> components -> bin-derived presence matrix.

Mash execution and network computation remain independently callable stages.
Input identities are explicit bin IDs, never guessed from a filename.
"""

from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from uuid import uuid4

from . import __version__
from .contracts import SCHEMA, SCHEMA_VERSION, configuration_record, deserialize, read_table, sha256, write_table
from .formats import check_fasta
from .scan import now
from .timeouts import Deadline, stage_timeout, validate_timeouts
from .report import write_report


def convert_mash(raw_path, mapped_path, aliases):
    """Map exact staged file identifiers; require every diagonal, including n=1."""
    seen = set()
    with Path(raw_path).open(encoding="utf-8", newline="") as source, Path(mapped_path).open("w", encoding="utf-8", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(SCHEMA["tables"]["distances"]["columns"])
        for number, row in enumerate(csv.reader(source, delimiter="\t"), 1):
            if len(row) != 5 or row[0] not in aliases or row[1] not in aliases:
                raise ValueError(f"Raw Mash line {number}: wrong columns or unknown file identifier")
            if row[0] == row[1]:
                seen.add(row[0])
            writer.writerow([aliases[row[0]], aliases[row[1]], *row[2:]])
    if seen != set(aliases):
        raise ValueError("Mash output is missing self comparisons; a bin may have no valid k-mers")
    ids = set(aliases.values())
    return read_distances(mapped_path, ids, ids)


def mash(args):
    """Run version/sketch/dist, preserving logs on failure and publishing no false distances."""
    start = now()
    out = Path(args.output).resolve()
    if out.exists():
        raise ValueError(f"Output already exists: {out}")
    validate_timeouts(args)
    for key in ("k", "sketch_size", "threads"):
        if type(getattr(args, key)) is not int or getattr(args, key) <= 0:
            raise ValueError(f"{key} must be a positive integer")
    if args.k > 32:
        raise ValueError("This adapter supports nucleotide k values 1..32")
    sources = {key: Path(getattr(args, key)).resolve() for key in ("samples", "bins", "stage_status")}
    for path in sources.values():
        if out.is_relative_to(path.parent) or path.is_relative_to(out):
            raise ValueError("Output must be outside source-table directories")
    fingerprints = {key: sha256(path) for key, path in sources.items()}
    samples = read_table(sources["samples"], "samples")
    bins = verify_bins(read_table(sources["bins"], "bins"), sources["bins"].parent)
    stages = read_table(sources["stage_status"], "stage_status")
    selections = select_samples(samples, bins, stages, args.target)
    eligible = {r["sample_id"] for r in selections if r["included"]}
    if not eligible or (not args.allow_partial and any(not r["included"] for r in selections)):
        raise ValueError("Ineligible/no eligible samples; inspect upstream states or explicitly choose --allow-partial")
    selected = sorted((r for r in bins if r["sample_id"] in eligible), key=lambda r: r["bin_id"])
    for field in ("pair_id", "classifier_backend", "binner_backend", "classifier_version", "binner_version"):
        if len({r[field] for r in selected if r[field] is not None}) > 1:
            raise ValueError(f"Mixed analysis configurations: {field}")
    executable = shutil.which(args.executable) if selected else None
    if selected and executable is None:
        raise ValueError(f"Mash executable not found: {args.executable}; no distances were computed")
    if executable:
        executable = str(Path(executable).resolve())
    config = {key: getattr(args, key) for key in ("k", "sketch_size", "threads", "timeout", "target", "allow_partial")}
    config["configuration"] = configuration_record(args)
    config["executable"] = executable
    process_env = getattr(args, "process_env", None)
    config["thread_environment"] = {key: (process_env or os.environ).get(key) for key in
                                    ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")}
    out.parent.mkdir(parents=True, exist_ok=True)
    lock = out.parent / f".{out.name}.mash.lock"
    descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    os.close(descriptor)
    try:
        if out.exists():
            raise ValueError("Output appeared during preparation")
        work = Path(tempfile.mkdtemp(prefix=f".{out.name}.mash-", dir=out.parent))
        commands, issues = [], []
        version, details, normalized = None, {}, []
        budget = Deadline(stage_timeout(args, "mash"))
        config["stage_timeout_seconds"] = budget.seconds

        def execute(label, tail):
            argv = [executable, *tail]
            wait_seconds = budget.remaining()
            record = {"argv": argv, "cwd_at_execution": str(work), "started_at": now(),
                      "timeout_seconds": budget.seconds, "wait_timeout_seconds": wait_seconds,
                      "stdout": f"{label}.stdout", "stderr": f"{label}.stderr", "exit_code": None}
            commands.append(record)
            try:
                with (work / record["stdout"]).open("wb") as stdout, (work / record["stderr"]).open("wb") as stderr:
                    result = subprocess.run(argv, cwd=work, stdout=stdout, stderr=stderr, timeout=wait_seconds, check=False, env=process_env)
                record["exit_code"] = result.returncode
                if result.returncode:
                    raise ValueError(f"Mash {label} exited {result.returncode}; inspect {label}.stderr")
            except subprocess.TimeoutExpired as error:
                record["timed_out"] = True
                record["termination_reason"] = "timeout"
                raise ValueError(f"Mash {label} exceeded {budget.seconds}s native-stage budget") from error
            finally:
                record["finished_at"] = now()

        try:
            for key, path in sources.items():
                shutil.copyfile(path, work / f"source_{key}.tsv")
                if sha256(work / f"source_{key}.tsv") != fingerprints[key]:
                    raise ValueError(f"Input changed: {key}")
            for key, rows in (("samples", samples), ("bins", bins), ("stage_status", stages), ("sample_selection", selections)):
                write_table(work / f"{key}.tsv", key, rows)
            aliases = {}
            if selected:
                (work / "sequences").mkdir()
                for index, row in enumerate(selected, 1):
                    alias = f"sequences/bin_{index:06d}.fasta"
                    shutil.copyfile(row["fasta_path"], work / alias)
                    if sha256(work / alias) != row["sha256"]:
                        raise ValueError(f"Bin changed before sketching: {row['bin_id']}")
                    aliases[alias] = row["bin_id"]
                (work / "files.txt").write_text("\n".join(aliases) + "\n", encoding="ascii")
            (work / "bin_mapping.json").write_text(json.dumps(aliases, ensure_ascii=False, indent=2), encoding="utf-8")
            if selected:
                execute("version", ["--version"])
                version = (work / "version.stdout").read_text(encoding="utf-8").strip()
                if version != "2.3":
                    raise ValueError(f"Unvalidated Mash version {version!r}; this adapter currently requires 2.3")
                execute("sketch", ["sketch", "-p", str(args.threads), "-k", str(args.k), "-s", str(args.sketch_size), "-o", "bins", "-l", "files.txt"])
                if not (work / "bins.msh").is_file() or (work / "bins.msh").stat().st_size == 0:
                    raise ValueError("Mash returned success without a nonempty sketch")
                execute("dist", ["dist", "-p", str(args.threads), "bins.msh", "bins.msh"])
                normalized, details = convert_mash(work / "dist.stdout", work / "mapped_distances.tsv", aliases)
            for key, path in sources.items():
                if sha256(path) != fingerprints[key]:
                    raise ValueError(f"Input changed during execution: {key}")
            configuration_record(args)
        except (ValueError, OSError, UnicodeError, csv.Error) as error:
            issues.append({"severity": "error", "code": "mash_failed", "message": str(error)})
        success = not issues
        if success:
            write_table(work / "distances.tsv", "distances", normalized)
        validation = {"valid": success, "issues": issues, "details": details, "bins_selected": len(selected),
                      "distance_origin": "mash" if selected else "empty_cohort", "network_executed": False}
        for name, value in (("validation", validation), ("resolved_config", config)):
            (work / f"{name}.json").write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf-8")
        stage = {"stage": "mash", "run_id": uuid4().hex, "schema_version": SCHEMA_VERSION, "software_version": __version__,
                 "status": "success" if success else "failed", "exit_code": 0 if success else 2,
                 "started_at": start, "finished_at": now(), "argv": args.argv, "effective_config": config,
                 "tool_version": version, "commands": commands, "input_sha256": fingerprints,
                 "executable_sha256": sha256(executable) if executable else None,
                 "outputs_sha256": {p.relative_to(work).as_posix(): sha256(p) for p in sorted(work.rglob("*")) if p.is_file()},
                 "software_files_sha256": {p.name: sha256(p) for p in sorted(Path(__file__).parent.iterdir()) if p.suffix in {".py", ".json"}}}
        (work / "stage.json").write_text(json.dumps(stage, ensure_ascii=False, indent=2), encoding="utf-8")
        if out.exists():
            raise ValueError("Output appeared during execution")
        work.rename(out)
        return success, validation
    finally:
        lock.unlink(missing_ok=True)


def read_distances(path, known, selected):
    """Accept either pair direction and identical repeats; require a complete cohort."""
    columns = SCHEMA["tables"]["distances"]["columns"]
    pairs, diagonals = {}, {}
    duplicates = skipped = self_rows = 0
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        if reader.fieldnames != list(columns):
            raise ValueError("Distances require the five-column standard TSV header; raw Mash output is not yet supported")
        for number, raw in enumerate(reader, 2):
            try:
                if None in raw:
                    raise ValueError("extra cells")
                row = {key: deserialize(raw[key], kind) for key, kind in columns.items()}
                a, b = row["bin_a"], row["bin_b"]
                if a not in known or b not in known:
                    raise ValueError(f"unknown bin ID: {a}, {b}")
                match = re.fullmatch(r"([0-9]+)/([0-9]+)", row["shared_hashes"])
                if not match:
                    raise ValueError("shared_hashes must be matched/total")
                matched, total = map(int, match.groups())
                if total <= 0 or matched > total:
                    raise ValueError("invalid shared_hashes counts")
                row["shared_hashes"] = f"{matched}/{total}"
                a, b = sorted((a, b))
                row.update(bin_a=a, bin_b=b)
                if a == b:
                    if row["mash_distance"] != 0 or matched != total:
                        raise ValueError("self comparison must have distance zero and all hashes shared")
                    if a in diagonals and diagonals[a] != row:
                        raise ValueError("conflicting self comparisons")
                    diagonals[a] = row
                    self_rows += 1
                    continue
                key = (a, b)
                if key in pairs:
                    if pairs[key] != row:
                        raise ValueError(f"conflicting repeated/reverse comparison: {a}, {b}")
                    duplicates += 1
                else:
                    pairs[key] = row
            except (ValueError, TypeError) as error:
                raise ValueError(f"distances:{number}: {error}") from error
    retained = {}
    for key, row in pairs.items():
        if set(key) <= selected:
            retained[key] = row
        else:
            skipped += 1
    expected = len(selected) * (len(selected) - 1) // 2
    if len(retained) != expected:
        missing = []
        for key in combinations(sorted(selected), 2):
            if key not in retained:
                missing.append(key)
                if len(missing) == 10:
                    break
        raise ValueError(f"Incomplete distance table: expected {expected} unique pairs, found {len(retained)}; missing examples: {missing}")
    return [retained[key] for key in sorted(retained)], {
        "expected_pairs": expected, "observed_pairs": len(retained),
        "identical_duplicates_collapsed": duplicates, "self_rows_removed": self_rows,
        "excluded_cohort_pairs_removed": skipped,
    }


def select_samples(samples, bins, stages, target):
    """Validate foreign keys/counts and distinguish matrix eligibility from scan readiness."""
    sample_map = {row["sample_id"]: row for row in samples}
    stage_map = {(row["sample_id"], row["stage"]): row for row in stages}
    if any(row["sample_id"] not in sample_map for row in stages):
        raise ValueError("stage_status contains a sample absent from samples.tsv")
    counts = Counter()
    for row in bins:
        if row["sample_id"] not in sample_map:
            raise ValueError(f"Bin {row['bin_id']} refers to an unknown sample")
        counts[row["sample_id"]] += 1
    selections = []
    for sample, row in sorted(sample_map.items()):
        count = counts[sample]
        if row["bin_count"] is not None and row["bin_count"] != count:
            raise ValueError(f"{sample}: bin_count disagrees with bins.tsv")
        stage = stage_map.get((sample, "bin"))
        status = row["status"]
        reason = None
        if status in {"imported", "success", "success_zero_bins"}:
            if row["bin_count"] is None or stage is None:
                raise ValueError(f"{sample}: completed/imported sample requires bin_count and bin-stage evidence")
            if status == "imported":
                if stage["status"] != "imported":
                    raise ValueError(f"{sample}: imported sample lacks imported bin stage")
                if not row["import_complete"] and target == "matrix":
                    reason = "incomplete_import"
            else:
                expected = "success_zero_bins" if count == 0 else "success"
                if stage["status"] != expected or stage["exit_code"] != 0:
                    raise ValueError(f"{sample}: bin stage lacks validated {expected} with exit code 0")
                if status == "success_zero_bins" and count:
                    raise ValueError(f"{sample}: success_zero_bins has bins")
        else:
            reason = row["reason"] or f"sample_{status}"
        if reason is None and row["planning_status"] in {"invalid", "blocked", "excluded"}:
            raise ValueError(f"{sample}: completed/imported status conflicts with planning_status")
        if reason is None and target == "matrix" and sample == "cluster_id":
            raise ValueError("Sample ID cluster_id conflicts with the matrix row-key header")
        selections.append({"sample_id": sample, "input_status": status, "included": reason is None,
                           "reason": reason, "bin_count": row["bin_count"]})
    return selections


def verify_bins(bins, base):
    seen = set()
    verified = []
    for row in bins:
        path = (base / row["fasta_path"]).resolve()
        if path in seen:
            raise ValueError(f"One FASTA is assigned to multiple bins: {path}")
        seen.add(path)
        before = sha256(path)
        facts = check_fasta(path)
        if before != row["sha256"] or sha256(path) != before:
            raise ValueError(f"Bin FASTA content changed: {row['bin_id']}")
        if (facts["length_bp"], facts["record_count"]) != (row["length_bp"], row["contig_count"]):
            raise ValueError(f"Bin FASTA length/contig count disagrees with manifest: {row['bin_id']}")
        verified.append({**row, "fasta_path": str(path)})
    return verified


def components(bin_ids, distances, threshold, boundary):
    """Union-find keeps isolated bins and transitive connections, with stable IDs."""
    parent = {key: key for key in bin_ids}
    size = {key: 1 for key in bin_ids}

    def root(key):
        while parent[key] != key:
            parent[key] = parent[parent[key]]
            key = parent[key]
        return key

    edges = []
    for row in distances:
        distance = row["mash_distance"]
        if distance < threshold or (boundary == "le" and distance == threshold):
            a, b = row["bin_a"], row["bin_b"]
            edges.append({"bin_a": a, "bin_b": b, "distance": distance})
            left, right = root(a), root(b)
            if left != right:
                if size[left] < size[right]:
                    left, right = right, left
                parent[right] = left
                size[left] += size[right]
    groups = defaultdict(list)
    for key in sorted(parent):
        groups[root(key)].append(key)
    rows, used = [], set()
    for members in sorted(groups.values()):
        encoded = json.dumps(members, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
        cluster = "cluster_" + hashlib.sha256(encoded).hexdigest()[:16]
        if cluster in used:
            raise ValueError("Cluster identifier collision")
        used.add(cluster)
        for member in members:
            rows.append({"bin_id": member, "cluster_id": cluster, "cluster_size": len(members),
                         "cluster_type": "singleton" if len(members) == 1 else "non_singleton"})
    return sorted(edges, key=lambda r: (r["bin_a"], r["bin_b"])), sorted(rows, key=lambda r: r["bin_id"])


def matrix_rows(clusters, bins, sample_ids):
    owners = {row["bin_id"]: row["sample_id"] for row in bins}
    present = defaultdict(set)
    for row in clusters:
        present[row["cluster_id"]].add(owners[row["bin_id"]])
    return [[key, *(int(sample in present[key]) for sample in sample_ids)] for key in sorted(present)]


def write_cluster_labels(folder, clusters, bins, sample_ids, matrix=None):
    """Write cohort-local display labels, leaving canonical cluster IDs intact."""
    owners = {row['bin_id']: row['sample_id'] for row in bins}
    groups = defaultdict(list)
    for row in clusters:
        groups[row['cluster_id']].append(row['bin_id'])
    labels = {key: f'PC{number:03d}' for number, key in enumerate(sorted(groups), 1)}
    with (folder / 'cluster_labels.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['cluster_label', 'cluster_id', 'bin_count', 'sample_count'])
        for key in sorted(groups):
            members = groups[key]
            writer.writerow([labels[key], key, len(members), len({owners[b] for b in members})])
    if matrix is not None:
        path = folder / 'cluster_isolate_readable.tsv'
        with path.open('w', encoding='utf-8', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['cluster_id', *sample_ids])
            writer.writerows([labels[row[0]], *row[1:]] for row in matrix)


def verify_mash_lineage(args, sources, fingerprints):
    """Accept native provenance only when the recorded products and inputs still match."""
    if args.distance_origin != "mash":
        if getattr(args, "mash_run", None):
            raise ValueError("--mash-run requires --distance-origin mash")
        return False
    if not getattr(args, "mash_run", None):
        raise ValueError("distance-origin mash requires --mash-run")
    root = Path(args.mash_run).resolve()
    stage = json.loads((root / "stage.json").read_text(encoding="utf-8"))
    empty = stage.get('tool_version') is None and stage.get('commands') == []
    if (stage.get("stage"), stage.get("status"), stage.get('exit_code')) != ("mash", "success", 0) or (not empty and stage.get('tool_version')!='2.3'):
        raise ValueError("Missing successful Mash 2.3 provenance")
    outputs = stage.get("outputs_sha256", {})
    required = {'distances.tsv','bins.tsv','bin_mapping.json','validation.json'}
    if not empty:required.update({'dist.stdout','bins.msh'})
    if not required <= set(outputs):
        raise ValueError("Incomplete native Mash evidence")
    for name, digest in outputs.items():
        path = (root / name).resolve()
        if not path.is_relative_to(root) or sha256(path) != digest:
            raise ValueError(f"Changed/invalid native Mash product: {name}")
    if sources["distances"] != root / "distances.tsv":
        raise ValueError("Distance table is not the recorded native Mash product")
    if any(stage.get("input_sha256", {}).get(k) != fingerprints[k] for k in ("samples", "bins", "stage_status")):
        raise ValueError("Native Mash inputs differ from network cohort")
    if empty:
        validation=json.loads((root/'validation.json').read_text(encoding='utf-8'))
        if (not validation.get('valid') or validation.get('bins_selected')!=0 or validation.get('distance_origin')!='empty_cohort'
                or read_table(root/'bins.tsv','bins') or read_table(root/'distances.tsv','distances')
                or json.loads((root/'bin_mapping.json').read_text(encoding='utf-8'))):
            raise ValueError('Invalid empty-cohort Mash evidence')
    return True


def network(args):
    start = now()
    out = Path(args.output).resolve()
    sources = {name: Path(getattr(args, name)).resolve() for name in ("samples", "bins", "stage_status", "distances")}
    if out.exists():
        raise ValueError(f"Output already exists: {out}")
    for path in sources.values():
        if not path.is_file():
            raise ValueError(f"Missing input: {path}")
        if path.is_relative_to(out):
            raise ValueError("Output cannot contain an input")
        if out.is_relative_to(path.parent):
            raise ValueError("Place output outside source-table directories")
    if not math.isfinite(args.threshold) or not 0 <= args.threshold <= 1:
        raise ValueError("Distance threshold must be finite and between 0 and 1")
    fingerprints = {name: sha256(path) for name, path in sources.items()}
    config = {**{name: str(path) for name, path in sources.items()}, "output": str(out),
              "threshold": args.threshold, "boundary": args.boundary, "target": args.target,
              "allow_partial": args.allow_partial, "distance_origin": args.distance_origin,
              "p_value_filter": None, "distance_completeness": "all_unordered_pairs_in_selected_cohort"}
    issues, selection, samples, bins, distances, edges, clusters = [], [], [], [], [], [], []
    all_bins, stages = [], []
    sample_ids, matrix = [], []
    details = {}
    lineage_verified = False
    try:
        lineage_verified = verify_mash_lineage(args, sources, fingerprints)
        samples = read_table(sources["samples"], "samples")
        bins = read_table(sources["bins"], "bins")
        stages = read_table(sources["stage_status"], "stage_status")
        if not samples:
            raise ValueError("Empty sample manifest")
        selection = select_samples(samples, bins, stages, args.target)
        bins = verify_bins(bins, sources["bins"].parent)
        all_bins = bins
        for row in bins:
            if out == Path(row["fasta_path"]).parent or out in Path(row["fasta_path"]).parents:
                raise ValueError("Output cannot contain a bin FASTA")
        sample_ids = [row["sample_id"] for row in selection if row["included"]]
        if not sample_ids:
            raise ValueError("No eligible samples for the requested target")
        excluded = [row for row in selection if not row["included"]]
        if excluded and not args.allow_partial:
            raise ValueError("Ineligible samples block a complete result; inspect sample_selection.tsv and explicitly use --allow-partial to exclude them")
        known_bins = {row["bin_id"] for row in bins}
        bins = [row for row in bins if row["sample_id"] in sample_ids]
        # Models may differ by species, but different A/B backends or versions
        # must not be silently combined into one analysis cohort.
        signature_fields = ("pair_id", "classifier_backend", "binner_backend", "classifier_version", "binner_version")
        for field in signature_fields:
            values = {row[field] for row in bins if row[field] is not None}
            if len(values) > 1:
                raise ValueError(f"Mixed analysis configurations in {field}: {sorted(values)}")
        selected_bins = {row["bin_id"] for row in bins}
        distances, details = read_distances(sources["distances"], known_bins, selected_bins)
        edges, clusters = components(selected_bins, distances, args.threshold, args.boundary)
        if args.target == "matrix":
            matrix = matrix_rows(clusters, bins, sample_ids)
    except (ValueError, OSError, UnicodeError, csv.Error) as error:
        issues.append({"severity": "error", "code": "network_validation_failed", "message": str(error)})
    # Copying inputs below checks these digests again, so provenance never points
    # at a silently changed control file. Errors do not publish analysis tables.
    success = not issues
    validation = {"schema_version": SCHEMA_VERSION, "valid": success, "issues": issues,
                  "details": details, "included_samples": sample_ids,
                  "excluded_samples": [row for row in selection if not row["included"]],
                  "scope": "distance-table graph computation; no Mash/classification/binning execution",
                  "distance_origin": args.distance_origin,
                  "distance_to_sequence_correspondence_verified": lineage_verified}
    payload = {"sample_selection": selection}
    if success:
        payload.update(samples=sorted(samples, key=lambda r: r["sample_id"]),
                       bins=sorted(all_bins, key=lambda r: r["bin_id"]),
                       distances=distances, edges=edges, clusters=clusters)
    stage_rows = [row for row in stages if row["stage"] not in {"cluster", "matrix"}] if success else []
    for row in selection:
        for stage in ("cluster", "matrix"):
            executed = success and row["included"] and (stage == "cluster" or args.target == "matrix")
            reason = None if executed else (row["reason"] or ("validation_failed" if not success else "target_cluster_only"))
            stage_rows.append({"sample_id": row["sample_id"], "stage": stage,
                               "status": "success" if executed else "not_analyzed", "reason": reason,
                               "started_at": start if executed else None, "finished_at": now() if executed else None,
                               "exit_code": 0 if executed else None})
    payload["stage_status"] = sorted(stage_rows, key=lambda r: (r["sample_id"], r["stage"]))
    summary = {"distance_origin": args.distance_origin, "included_samples": len(sample_ids),
               "excluded_samples": len(validation["excluded_samples"]),
               "bins": len(bins) if success else None, "edges": len(edges) if success else None,
               "clusters": len({r["cluster_id"] for r in clusters}) if success else None,
               "singleton_clusters": sum(r["cluster_size"] == 1 for r in clusters) if success else None,
               "matrix_written": success and args.target == "matrix",
               "zero_bin_samples": [r["sample_id"] for r in selection if r["included"] and r["bin_count"] == 0],
               "note": "Components may contain pairs above the threshold through transitive links; 0 means not detected in valid/complete bin results."}
    config["configuration"] = configuration_record(args)
    if lineage_verified:
        evidence = json.loads((Path(args.mash_run)/'stage.json').read_text(encoding='utf-8'))
        settings = evidence['effective_config']
        config['mash_parameters'] = {key:settings.get(key) for key in ('k','sketch_size','threads')}
        config['mash_parameters']['version'] = evidence.get('tool_version')
    publish_network(out, payload, matrix, sample_ids, validation, summary, config, sources,
                    fingerprints, start, args.argv, success, sample_audits=getattr(args, 'sample_audits', None))
    return success, validation


def publish_network(out, payload, matrix, sample_ids, validation, summary, config, sources, fingerprints, start, argv, success, *, sample_audits=None):
    out.parent.mkdir(parents=True, exist_ok=True)
    lock = out.parent / f".{out.name}.network.lock"
    descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    os.close(descriptor)
    try:
        if out.exists():
            raise ValueError(f"Output already exists: {out}")
        temp = Path(tempfile.mkdtemp(prefix=f".{out.name}.network-", dir=out.parent))
        for name, path in sources.items():
            destination = temp / f"source_{name}.tsv"
            shutil.copyfile(path, destination)
            if sha256(destination) != fingerprints[name] or sha256(path) != fingerprints[name]:
                raise ValueError(f"Source changed during processing: {path}")
        for name, rows in payload.items():
            write_table(temp / f"{name}.tsv", name, rows)
        if summary["matrix_written"]:
            with (temp / SCHEMA["matrix"]["filename"]).open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(["cluster_id", *sample_ids])
                writer.writerows(matrix)
        if success:
            write_cluster_labels(temp, payload['clusters'], payload['bins'], sample_ids,
                                 matrix if summary['matrix_written'] else None)
        write_report(temp, payload, matrix, sample_ids, validation, summary, config, sources, fingerprints,
                     sample_audits=sample_audits)
        for name, value in (("validation", validation), ("summary", summary), ("resolved_config", config)):
            (temp / f"{name}.json").write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        stage = {"schema_version": SCHEMA_VERSION, "software_version": __version__, "stage": "network",
                 "run_id": uuid4().hex, "status": "success" if success else "failed", "exit_code": 0 if success else 2,
                 "started_at": start, "finished_at": now(), "argv": argv, "effective_config": config,
                 "control_files": [{"role": key, "path": str(sources[key]), "sha256": value} for key, value in fingerprints.items()],
                 "outputs_sha256": {path.name: sha256(path) for path in sorted(temp.iterdir())},
                 "software_files_sha256": {path.name: sha256(path) for path in sorted(Path(__file__).parent.iterdir()) if path.suffix in {".py", ".json"}},
                 "executed_stages": (["cluster", "matrix"] if config["target"] == "matrix" else ["cluster"]) if success else [],
                 "external_tools_executed": [], "distance_origin": config["distance_origin"]}
        if config.get("configuration") and config["configuration"]["file"]:
            source = config["configuration"]["file"]
            stage["control_files"].append({"role": "config", "path": source["path"], "sha256": source["sha256"]})
        (temp / "stage.json").write_text(json.dumps(stage, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        if out.exists():
            raise ValueError(f"Output appeared during computation: {out}")
        temp.rename(out)
    finally:
        lock.unlink(missing_ok=True)
