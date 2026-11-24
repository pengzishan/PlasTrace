"""Verified immutable releases and one stable launcher; no environment installation."""
import json
import os
from pathlib import Path
import re
import shutil
import sys
from uuid import uuid4

from .contracts import sha256
from .run import require, save_json
from .scan import now


LAUNCHER = '''import json, os, sys
from pathlib import Path
root = Path(__file__).resolve().parents[1]
selection = json.loads((root / "current.json").read_text(encoding="utf-8"))
python = selection["python"]
os.environ["PATH"] = str(Path(python).parent) + os.pathsep + os.environ.get("PATH", "")
os.execv(python, [python, str(root / selection["release"] / "scripts/PlasTrace.py"), *sys.argv[1:]])
'''


def release_name(manifest):
    """Resolve an immutable deployment identity without changing software version."""
    version = manifest.get("version")
    require(isinstance(version, str) and re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+(?:[A-Za-z0-9_.-]*)", version) is not None,
            "Invalid release version")
    if "revision" not in manifest:
        return version
    revision = manifest["revision"]
    require(isinstance(revision, str) and len(revision) <= 32
            and re.fullmatch(r"[a-z][a-z0-9]*(?:-[a-z0-9]+)*", revision) is not None,
            "Invalid release revision; use a lowercase identifier such as r2")
    return version + "-" + revision


def verify(source):
    source = Path(source).resolve()
    manifest = json.loads((source / "bundle_manifest.json").read_text(encoding="utf-8"))
    release_name(manifest)
    require(manifest["files_sha256"], "Empty release manifest")
    for name, expected in manifest["files_sha256"].items():
        p = (source / name).resolve()
        require(not Path(name).is_absolute() and p.is_relative_to(source) and p != source, "Unsafe manifest path")
        require(sha256(p) == expected, f"Release file changed/missing: {name}")
    actual = {p.relative_to(source).as_posix() for p in source.rglob("*")
              if p.is_file() and "__pycache__" not in p.relative_to(source).parts and p.suffix not in {".pyc", ".pyo"}}
    require(actual == set(manifest["files_sha256"]) | {"bundle_manifest.json"}, "Release contains unrecorded files")
    return manifest


def stage(source, root):
    source, root = Path(source).resolve(), Path(root).resolve()
    require(not root.is_relative_to(source) and not source.is_relative_to(root / "releases"),
            "Stage from an incoming bundle, outside the destination releases")
    require(root != root.parent, "Deployment root cannot be a filesystem root")
    manifest = verify(source)
    root.mkdir(parents=True, exist_ok=True)
    marker = root / "layout.json"
    if marker.exists():
        require(json.loads(marker.read_text(encoding="utf-8")) == {"format": 1, "application": "PlasTrace"}, "Unrecognized deployment root")
    else:
        require(set(p.name for p in root.iterdir()) <= {"incoming"}, "Root contains unmanaged files; choose a separate PlasTrace root")
        save_json(marker, {"format": 1, "application": "PlasTrace"})
    for name in ("releases", "bin", "runs", "logs", "activation_history"):
        (root / name).mkdir(exist_ok=True)
    target = root / "releases" / release_name(manifest)
    if target.exists():
        require(verify(target) == manifest, "Release identifier already exists with different content; use a new revision")
        return target
    temporary = root / "releases" / (".staging-" + uuid4().hex)
    temporary.mkdir()
    for name in [*manifest["files_sha256"], "bundle_manifest.json"]:
        output = temporary / name
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / name, output)
    verify(temporary)
    temporary.rename(target)
    return target


def activate(root, release, evidence):
    root, release, evidence = Path(root).resolve(), Path(release).resolve(), Path(evidence).resolve()
    require(json.loads((root / "layout.json").read_text(encoding="utf-8")) == {"format": 1, "application": "PlasTrace"},
            "Unrecognized deployment root")
    require(release.parent == root / "releases", "Release is outside deployment root")
    manifest = verify(release)
    report = json.loads(evidence.read_text(encoding="utf-8"))
    require(report.get("status") == "passed" and report.get("check_kind") == "real_snakemake_simulated_tools"
            and report.get("software_version") == manifest["version"] and report.get("scenarios_passed") == 5
            and report.get("snakemake_version") == "9.27.0", "Missing matching passed scheduler evidence")
    require(report.get("source_sha256") == manifest["files_sha256"], "Scheduler evidence does not match release contents")
    python = str(Path(sys.executable).resolve())
    require(not any(c in python for c in "\r\n"), "Invalid interpreter path")
    launcher = root / "bin/PlasTrace"
    text = "#!" + python + "\n" + LAUNCHER
    if launcher.exists():
        existing = launcher.read_text(encoding="utf-8")
        require(existing.partition("\n")[2] == LAUNCHER, "Refuse to replace unmanaged launcher")
    temporary = launcher.with_name("PlasTrace." + uuid4().hex + ".tmp")
    temporary.write_text(text, encoding="utf-8", newline="\n")
    temporary.chmod(0o755)
    temporary.replace(launcher)
    selection = dict(version=manifest["version"], release=release.relative_to(root).as_posix(), python=python,
                     activated_at=now(), evidence=str(evidence), evidence_sha256=sha256(evidence))
    if "revision" in manifest:
        selection["revision"] = manifest["revision"]
    save_json(root / "activation_history" / (uuid4().hex + ".json"), selection)
    save_json(root / "current.json", selection)
    return selection
