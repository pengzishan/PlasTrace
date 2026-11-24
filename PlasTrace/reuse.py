"""Conservative, content-verified reuse of formal run outputs."""
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import shutil

from .contracts import sha256, read_table
from .layout import artifact_root


ENVIRONMENT_IDENTITY_POLICY = "managed-content-fontconfig-runtime-cache-v2"
_FONTCONFIG_CACHE = re.compile(r"var/cache/fontconfig/(?P<key>[0-9a-f]{32}-(?:le|be)(?:32|64))\.cache-(?P<version>[1-9][0-9]*)")


def is_fontconfig_runtime_cache(name):
    """Recognize only Fontconfig's generated cache names at its exact location.

    Fonts, XML configuration, tools, libraries, package metadata, unrelated files
    in var/cache/fontconfig remain dependencies. Cache links need separate validation.
    Official cache naming: https://fontconfig.pages.freedesktop.org/fontconfig/fontconfig-user.html
    """
    return isinstance(name, str) and _FONTCONFIG_CACHE.fullmatch(name) is not None


def fontconfig_runtime_entries(files, links):
    """Recognize regular caches and direct, same-key compatibility aliases only.

    Link resolution/containment is checked by the caller. The recorded target
    must also be a regular cache with identical bytes, and the literal link
    must be its basename: no path traversal, alias chains or alternate roots.
    """
    runtime_links = {}
    for name, link in links.items():
        source = _FONTCONFIG_CACHE.fullmatch(name)
        target_name = link.get('target', '')
        target = _FONTCONFIG_CACHE.fullmatch(target_name)
        if (source and target and source['key'] == target['key']
                and int(source['version']) < int(target['version'])
                and link.get('text') == target_name.rsplit('/', 1)[-1]
                and target_name not in links and name in files and target_name in files
                and files[name] == files[target_name]):
            runtime_links[name] = link
    runtime_files = {name: value for name, value in files.items()
                     if is_fontconfig_runtime_cache(name) and (name not in links or name in runtime_links)}
    return runtime_files, runtime_links


def environment_content_identity(files, links):
    """Keep cache bytes/validated aliases audited but outside dependency identity."""
    runtime_files, runtime_links = fontconfig_runtime_entries(files, links)
    dependencies = {name: value for name, value in files.items() if name not in runtime_files}
    dependency_links = {name: value for name, value in links.items() if name not in runtime_links}
    return dict(sha256=digest({"files": dependencies, "links": dependency_links}), files=len(dependencies))


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=True).encode()).hexdigest()


def environment_identity(executables, *, snapshot=None):
    """Hash actual managed-environment contents, not just launcher scripts.

    Unmanaged environments remain runnable but cannot certify reuse. Bytecode is
    excluded because imports regenerate it. Precisely named Fontconfig runtime
    caches remain fully audited but are not dependency contents. No subprocess
    or analysis is run. A policy change invalidates older reuse identities.
    """
    cache, result = {}, {}
    if snapshot is not None:
        snapshot.update(format=1, prefixes={})
    external = {k: os.environ.get(k) for k in
                ("PYTHONPATH", "PYTHONHOME", "LD_LIBRARY_PATH", "LD_PRELOAD")}
    for key, executable in executables.items():
        prefix = Path(executable).parent.parent
        if prefix not in cache:
            details = dict(files={}, links={}, file_metadata={}, unsupported_links=[])
            if snapshot is not None:
                snapshot['prefixes'][str(prefix)] = details
            if not (prefix / "conda-meta").is_dir():
                cache[prefix] = None
                details['managed'] = False
            else:
                details['managed'] = True
                files = {}
                links = {}
                unsupported = False
                for path in sorted(prefix.rglob("*")):
                    if "__pycache__" in path.parts or path.suffix in {".pyc", ".pyo"}:
                        continue
                    if path.is_symlink():
                        try:
                            target = path.resolve(strict=True)
                        except (OSError, RuntimeError):
                            unsupported = True
                            details['unsupported_links'].append(str(path))
                            continue
                        if not target.is_relative_to(prefix.resolve()):
                            unsupported = True
                            details['unsupported_links'].append(str(path))
                            continue
                        links[path.relative_to(prefix).as_posix()] = {
                            "text": os.readlink(path),
                            "target": target.relative_to(prefix.resolve()).as_posix(),
                        }
                        # Canonical target contents are visited under their real
                        # location. Do not recurse through aliases or cycles.
                        if path.is_dir():
                            continue
                    if path.is_file():
                        files[path.relative_to(prefix).as_posix()] = sha256(path)
                        if snapshot is not None:
                            stat = path.stat()
                            details['file_metadata'][path.relative_to(prefix).as_posix()] = {
                                'size': stat.st_size, 'mtime_ns': stat.st_mtime_ns}
                runtime_files, runtime_links = fontconfig_runtime_entries(files, links)
                details.update(files=files, links=links,
                    runtime_cache_files=runtime_files, runtime_cache_links=runtime_links,
                    identity_policy=ENVIRONMENT_IDENTITY_POLICY)
                cache[prefix] = None if unsupported else {"prefix": str(prefix), **environment_content_identity(files, links)}
        result[key] = None if any(external.values()) else cache[prefix]
    system = list(os.uname()) if hasattr(os, "uname") else list(sys.getwindowsversion())
    identity = {"format": 2, "policy": ENVIRONMENT_IDENTITY_POLICY,
                "tools": result, "platform": [sys.platform, sys.version, system],
                "environment": external}
    if snapshot is not None:
        snapshot['identity'] = identity
    return identity


PARAMETERS = {
    "classify": ("species", "min_length", "plasmid_cutoff", "chromosome_cutoff", "threads"),
    "bin": ("min_length", "bin_threshold", "walks", "bold_sd", "repeat_sd",
            "walk_filter", "edge_threshold", "modularity", "include_isolated"),
    "mash": ("k", "sketch_size", "threads"),
    "network": ("threshold", "boundary"),
}


def identities(args, records, fingerprints, database_id, executables, environment):
    code = Path(__file__).parent
    common = {name: sha256(code / name) for name in
              ("run.py", "reuse.py", "layout.py", "contracts.py", "formats.py", "scan.py", "schema_v01.json")}
    result = {}
    for stage, keys in PARAMETERS.items():
        tools = {"classify": ("classifier", "binner", "centrifuge"),
                 "bin": ("binner",), "mash": ("mash_executable",), "network": ()}[stage]
        result[stage] = {
            "parameters": {k: getattr(args, k) for k in keys},
            "software": {**common, **({"network.py": sha256(code / "network.py")}
                                     if stage in {"mash", "network"} else {})},
            "tools": {k: {"path": executables[k], "sha256": fingerprints[executables[k]],
                          "environment": environment["tools"][k]} for k in tools},
            "runtime": {k: environment[k] for k in ("platform", "environment")},
        }
        if stage == "classify":
            result[stage].update(inputs=[{"sample_id": s, "sha256": fingerprints[str(p)]}
                                        for s, p in records], database_id=database_id)
    return result


def checked_path(root, name):
    if not isinstance(name, str):
        raise ValueError("Recorded output name must be a string")
    path = (root / name).resolve()
    if Path(name).is_absolute() or not path.is_relative_to(root) or path == root:
        raise ValueError(f"Unsafe recorded output path: {name}")
    return path


def verify_outputs(root, outputs, names):
    if not names:
        raise ValueError("No recorded outputs for stage")
    for name in names:
        path = checked_path(root, name)
        if not path.is_file() or sha256(path) != outputs[name]:
            raise ValueError(f"Missing or changed output: {name}")


def plan_reuse(root, current, sample_count):
    root = Path(root).resolve()
    report = {"format": 1, "source": str(root), "source_run_sha256": None, "stages": {},
              "issues": [], "execution_policy": "recompute_in_new_directory",
              "output_audit": {"checked": 0, "errors": []}}
    old = {}
    try:
        report["source_run_sha256"] = sha256(root / "run.json")
        old = json.loads((root / "run.json").read_text(encoding="utf-8"))
        if not isinstance(old, dict):
            raise ValueError("run.json must be an object")
        if old.get("status") != "success" or old.get("exit_code") != 0:
            raise ValueError("Source run did not finish successfully")
        if not isinstance(old.get("reuse_identities"), dict):
            raise ValueError("Source lacks stage/dependency identities (legacy run); cannot certify reuse")
    except (OSError, ValueError, UnicodeError) as error:
        report["issues"].append(str(error))
        if not isinstance(old, dict):
            old = {}
    upstream = bool(report["issues"])
    receipt_root = root
    try:
        root = artifact_root(receipt_root, old)
    except (ValueError, KeyError) as error:
        report['issues'].append(str(error))
        upstream = True
    report['artifact_root'] = str(root)
    outputs = old.get("outputs_sha256", {})
    if isinstance(outputs, dict):
        for name in outputs:
            try:
                verify_outputs(root, outputs, [name])
                report["output_audit"]["checked"] += 1
            except (OSError, ValueError) as error:
                report["output_audit"]["errors"].append(str(error))
    else:
        report["output_audit"]["errors"].append("Missing/invalid output manifest")
    for stage in PARAMETERS:
        reasons = list(report["issues"]) if upstream else []
        if upstream and not reasons:
            reasons = ["Upstream stage requires recomputation"]
        if not reasons:
            previous = old["reuse_identities"].get(stage)
            if previous != current[stage]:
                reasons.append("Input, parameters, software or dependency identity changed")
            if any(v["environment"] is None for v in current[stage]["tools"].values()):
                reasons.append("Managed dependency identity unavailable")
        names = []
        if not reasons:
            try:
                if not isinstance(outputs, dict):
                    raise ValueError("Missing output manifest")
                if stage in {"classify", "bin"}:
                    status_name = (receipt_root / 'standard/stage_status.tsv').relative_to(root).as_posix()
                    if status_name not in outputs:
                        raise ValueError("Missing standard stage-status evidence")
                    verify_outputs(root, outputs, [status_name])
                    statuses = read_table(root / status_name, "stage_status")
                    expected_samples = {r["sample_id"] for r in current["classify"]["inputs"]}
                    completed = [r["sample_id"] for r in statuses
                                 if r["stage"] == stage and r["status"] == "success" and r["exit_code"] == 0]
                    if set(completed) != expected_samples or len(completed) != len(expected_samples):
                        raise ValueError(f"Missing successful {stage} state for cohort")
                    if stage == "classify":
                        names.append(status_name)
                    for index, sample in enumerate(r['sample_id'] for r in current['classify']['inputs']):
                        if old.get('output_layout') == 2:
                            kind = 'classification' if stage == 'classify' else 'binning'
                            base = old['stage_paths'][kind][sample] + '/'
                            prefixes = [base]
                            required = ([base + 'input.gfa', base + 'extract/gplas_input/sample_contigs.fasta',
                                         base + 'sample/sample_filtered.fasta', base + 'sample/sample_centrifuge_classified.txt',
                                         base + 'sample/sample_gplas.tab'] if stage == 'classify' else
                                        [base + 'results/sample_results.tab', base + 'results/sample_bins.tab'])
                        else:
                            base = f"sample_{index + 1:04d}/"
                            kinds = ('extract', 'classify') if stage == 'classify' else ('binning',)
                            prefixes = [base + k + '/' for k in kinds]
                            required = ([base + 'input.gfa', base + 'extract/gplas_input/sample_contigs.fasta',
                                         base + 'classify/sample/sample_filtered.fasta', base + 'classify/sample/sample_centrifuge_classified.txt',
                                         base + 'classify/sample/sample_gplas.tab'] if stage == 'classify' else
                                        [base + 'binning/results/sample_results.tab', base + 'binning/results/sample_bins.tab'])
                        if not set(required) <= outputs.keys():
                            raise ValueError(f"Incomplete {stage} output manifest")
                        names += [n for n in outputs if any(n.startswith(p) for p in prefixes)]
                        names += [n for n in required if n not in names]
                else:
                    stage_base = old.get('stage_paths', {}).get(stage, stage)
                    names = [n for n in outputs if n.startswith(stage_base + "/")]
                    required = ([f"{stage_base}/{n}" for n in
                                 ("stage.json", "distances.tsv", "bins.msh", "dist.stdout", "bin_mapping.json")]
                                if stage == "mash" else [f"{stage_base}/stage.json", f"{stage_base}/cluster_isolate_bin_derived.tsv"])
                    if not set(required) <= outputs.keys():
                        raise ValueError(f"Incomplete {stage} output manifest")
                    receipt = json.loads(checked_path(root, stage_base + "/stage.json").read_text(encoding="utf-8"))
                    if not isinstance(receipt, dict) or receipt.get("status") != "success" or receipt.get("exit_code") != 0:
                        raise ValueError(f"Source {stage} did not succeed")
                verify_outputs(root, outputs, names)
            except (OSError, ValueError, UnicodeError) as error:
                reasons.append(str(error))
        reusable = not reasons
        # Rebuild these cheap derived tables so paths and provenance describe
        # this invocation, even when all computational products are reusable.
        action = "reuse" if reusable and stage != "network" else "recompute"
        if reusable and stage == "network":
            reasons.append("Regenerate inexpensive network/matrix with current paths and provenance")
        report["stages"][stage] = {"action": action, "reasons": reasons or ["Identity and output hashes match"],
                                   "verified_outputs": names if reusable else []}
        upstream = upstream or not reusable
    return report, old


def copy_verified(root, destination, outputs, names, rename=None):
    """Copy only manifested files, checking both ends; never scan-import extras."""
    for name in names:
        source = checked_path(root, name)
        if sha256(source) != outputs[name]:
            raise ValueError(f"Source changed after planning: {name}")
        target = checked_path(destination, rename(name) if rename else name)
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists():
            raise ValueError(f"Reuse target exists: {target}")
        shutil.copyfile(source, target)
        if sha256(target) != outputs[name]:
            raise ValueError(f"Reuse copy mismatch: {name}")


def adopt_mash(out, standard, report, relative='mash'):
    """Retain the original receipt and explicitly record the table rebinding."""
    root = out / relative
    receipt_path = root / "stage.json"
    original = json.loads(receipt_path.read_text(encoding="utf-8"))
    if original.get("stage") != "mash" or original.get("tool_version") != "2.3":
        raise ValueError("Invalid reused Mash identity")
    for key in ("samples", "bins", "stage_status"):
        if sha256(root / f"source_{key}.tsv") != original.get("input_sha256", {}).get(key):
            raise ValueError(f"Reused Mash source table mismatch: {key}")
    current_bins = read_table(standard / "bins.tsv", "bins")
    old_bins = read_table(root / "source_bins.tsv", "bins")
    fields = ("bin_id", "sample_id", "sha256", "length_bp", "contig_count",
              "database_id", "pair_id", "classifier_version", "binner_version")
    signature = lambda rows: sorted(tuple(r[k] for k in fields) for r in rows)
    if signature(current_bins) != signature(old_bins):
        raise ValueError("Reused Mash bin identities differ from validated current bins")
    mapping = json.loads((root / "bin_mapping.json").read_text(encoding="utf-8"))
    hashes = {r["bin_id"]: r["sha256"] for r in current_bins}
    if set(mapping.values()) != set(hashes) or len(mapping) != len(hashes):
        raise ValueError("Incomplete reused Mash sequence mapping")
    for name, bin_id in mapping.items():
        if sha256(checked_path(root, name)) != hashes[bin_id]:
            raise ValueError(f"Reused Mash sequence mismatch: {bin_id}")
    archive = root / "reused_stage_original.json"
    if archive.exists():
        archive = root / ("reused_stage_" + sha256(receipt_path) + ".json")
    archive.write_bytes(receipt_path.read_bytes())
    receipt = dict(original)
    receipt["reuse_source"] = {"run": report["source"], "run_sha256": report["source_run_sha256"],
                             "stage_run_id": original["run_id"], "commands_executed_here": []}
    receipt["commands"] = []
    receipt["input_sha256"] = {}
    for key in ("samples", "bins", "stage_status"):
        source = standard / f"{key}.tsv"
        receipt["input_sha256"][key] = sha256(source)
        for name in (f"{key}.tsv", f"source_{key}.tsv"):
            shutil.copyfile(source, root / name)
    receipt["outputs_sha256"] = {p.relative_to(root).as_posix(): sha256(p)
                                for p in root.rglob("*") if p.is_file() and p != receipt_path}
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
