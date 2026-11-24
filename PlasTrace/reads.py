"""Paired reads -> QC -> original Unicycler assembly; no algorithm substitutes."""
import copy
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
from uuid import uuid4

from . import __version__
from .contracts import configuration_record, sha256, valid_id, write_table, read_table
from .formats import check_paired_fastq
from .run import require, save_json, graph_nodes, fasta_records, run
from .scan import now
from .timeouts import Deadline, stage_timeout, validate_timeouts


TRIM_GALORE_VERSION = "2.3.0"


def paired_inputs(args):
    require(args.read1 and args.read2, "Both --read1 and --read2 are required")
    require(valid_id(args.sample_id) and args.sample_id != "cluster_id", "Invalid/missing sample ID")
    paths = [Path(args.read1).resolve(), Path(args.read2).resolve()]
    require(paths[0] != paths[1], "R1 and R2 must be distinct files")
    out = Path(args.output).resolve()
    require(not out.exists(), f"Output already exists: {out}")
    require(all(not p.is_relative_to(out) for p in paths), "Output cannot contain input reads")
    validate_timeouts(args)
    for key in ("threads",):
        require(type(getattr(args, key)) is int and getattr(args, key) > 0, f"{key} must be positive")
    hashes = {str(p): sha256(p) for p in paths}
    facts = check_paired_fastq(*paths)
    unchanged(hashes)
    return paths, hashes, facts


def unchanged(hashes):
    for path, expected in hashes.items():
        require(sha256(path) == expected, f"Input/tool changed during execution: {path}")


def tool_path(value):
    found = shutil.which(value)
    require(found is not None, f"Executable missing: {value}")
    return str(Path(found).resolve())


def execute(record, out, label, argv, timeout, env, *, cwd=None):
    limit = timeout.seconds if isinstance(timeout, Deadline) else timeout
    wait_seconds = timeout.remaining() if isinstance(timeout, Deadline) else timeout
    cwd = out if cwd is None else cwd
    command = dict(argv=argv, cwd=str(cwd), started_at=now(), finished_at=None,
                   exit_code=None, timeout_seconds=limit, wait_timeout_seconds=wait_seconds,
                   stdout=f"logs/{label}.stdout", stderr=f"logs/{label}.stderr")
    record["commands"].append(command)
    save_json(out / "stage.json", record)
    with (out / command["stdout"]).open("wb") as stdout, (out / command["stderr"]).open("wb") as stderr:
        process = subprocess.Popen(argv, cwd=cwd, stdout=stdout, stderr=stderr, env=env,
                                   start_new_session=os.name == "posix")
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
            raise ValueError(f"{label} timed out after {limit}s native-stage budget; see {command['stderr']}") from error
        finally:
            command["finished_at"] = now()
            save_json(out / "stage.json", record)
    require(command["exit_code"] == 0, f"{label} exited {command['exit_code']}; see {command['stderr']}")
    return ((out / command["stdout"]).read_text(encoding="utf-8", errors="replace") +
            (out / command["stderr"]).read_text(encoding="utf-8", errors="replace"))


def assembly_contract(folder):
    graph = graph_nodes(folder / "assembly.gfa")
    expected = {node: seq for node, seq in graph.values() if len(seq) >= 100}
    require(fasta_records(folder / "assembly.fasta") == expected,
            "Unicycler FASTA differs from GFA nodes >=100 bp")
    return dict(graph_nodes=len(graph), fasta_records=len(expected),
                graph_length_bp=sum(len(seq) for _, seq in graph.values()),
                zero_length_graph_node_ids=sorted(node for node, seq in graph.values() if not seq),
                fasta_min_length=100, graph_adapter="unicycler_LN_dp",
                original_files_preserved=True, biological_accuracy_evaluated=False)


def stage(args, kind):
    paths, hashes, facts = paired_inputs(args)
    if kind == "qc":
        require(type(args.quality) is int and 0 < args.quality <= 93, "quality must be 1..93")
        require(type(args.read_min_length) is int and args.read_min_length > 0, "read_min_length must be positive")
        executable = tool_path(args.trim_galore)
        version = TRIM_GALORE_VERSION
    else:
        require(type(args.assembly_memory_gb) is int and args.assembly_memory_gb > 0, "assembly_memory_gb must be positive")
        require(args.assembly_mode in {"normal", "conservative", "bold"}, "Invalid assembly mode")
        executable = tool_path(args.unicycler)
        version = "0.5.1"
    hashes[executable] = sha256(executable)
    out = Path(args.output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out / "logs").mkdir()
    env = os.environ.copy()
    env["PATH"] = str(Path(executable).parent) + os.pathsep + env.get("PATH", "")
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", PYTHONNOUSERSITE="1")
    keys = ("quality", "read_min_length") if kind == "qc" else ("assembly_memory_gb", "assembly_mode")
    record = dict(stage=kind, run_id=uuid4().hex, software_version=__version__,
                  sample_id=args.sample_id, started_at=now(), finished_at=None, status="running",
                  exit_code=None, issues=[], commands=[], input_sha256=hashes,
                  input_facts=facts, executable=executable, tool_version=None, expected_tool_version=version,
                  configuration=configuration_record(args),
                  effective_config={k: getattr(args, k) for k in (*keys, "threads", "timeout")},
                  environment={k: env[k] for k in ("PATH", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "PYTHONNOUSERSITE")},
                  software_files_sha256={p.name: sha256(p) for p in Path(__file__).parent.glob("*.py")})
    budget = Deadline(stage_timeout(args, kind))
    record["effective_config"]["stage_timeout_seconds"] = budget.seconds
    save_json(out / "stage.json", record)
    try:
        text = execute(record, out, "version", [executable, "--version"], budget, env)
        require(re.search(r"(?<![\d.])" + re.escape(version) + r"(?![\d.])", text),
                f"Unvalidated tool version; require {version}: {text.strip()}")
        record["tool_version"] = version
        if kind == "qc":
            # Fixed basename + forced plain output avoids input-extension/naming ambiguity.
            native = out / "trimmed"
            argv = [executable, "--paired", "--phred33", "--cores", "1", "--quality", str(args.quality),
                    "--length", str(args.read_min_length), "--basename", "sample", "--dont_gzip",
                    "--output_dir", str(native), *map(str, paths)]
            execute(record, out, "trim", argv, budget, env)
            pairs = [native / "sample_val_1.fq", native / "sample_val_2.fq"]
            record["output_facts"] = check_paired_fastq(*pairs)
            require(record["output_facts"]["read_pairs"] <= facts["read_pairs"], "QC produced more pairs than input")
            record["products"] = {"read1": str(pairs[0]), "read2": str(pairs[1])}
            record["effective_config"]["qc_cores"] = 1
        else:
            native = out / "assembly"
            argv = [executable, "-1", str(paths[0]), "-2", str(paths[1]), "-o", str(native),
                    "--threads", str(args.threads), "--mode", args.assembly_mode,
                    "--min_fasta_length", "100", "--keep", "1",
                    "--spades_options", f"-m {args.assembly_memory_gb}"]
            execute(record, out, "assemble", argv, budget, env)
            record["output_facts"] = assembly_contract(native)
            record["products"] = {"fasta": str(native / "assembly.fasta"), "gfa": str(native / "assembly.gfa")}
            write_table(out / "assemblies.tsv", "assemblies", [dict(sample_id=args.sample_id,
                        fasta_path=record["products"]["fasta"], gfa_path=record["products"]["gfa"],
                        assembler="Unicycler", assembler_version=version,
                        assembly_id="sha256:" + sha256(native / "assembly.gfa"),
                        validation_status="FASTA_GFA_sequence_mapping_verified")])
        unchanged(hashes)
        configuration_record(args)
        record.update(status="success", exit_code=0)
    except (ValueError, OSError, UnicodeError, EOFError) as error:
        record.update(status="failed", exit_code=2)
        record["issues"].append(dict(severity="error", code=kind + "_failed", message=str(error)))
    record["finished_at"] = now()
    # TSV cells contain a one-line summary; stage.json and native logs retain
    # the complete diagnostic, including multi-line version banners.
    reason = None if record["status"] == "success" else (
        " ".join(record["issues"][0]["message"].split()) or kind + "_failed")
    write_table(out / "stage_status.tsv", "stage_status", [dict(sample_id=args.sample_id, stage=kind,
                status=record["status"], exit_code=record["exit_code"], started_at=record["started_at"],
                finished_at=record["finished_at"], reason=reason)])
    record["outputs_sha256"] = {p.relative_to(out).as_posix(): sha256(p) for p in out.rglob("*")
                               if p.is_file() and p.name != "stage.json"}
    save_json(out / "stage.json", record)
    return record["status"] == "success", record


def qc(args):
    return stage(args, "qc")


def assemble(args):
    return stage(args, "assemble")


def run_reads(args):
    from .layout import initialize, sample_names, attempt_directory, publish_results, preparation_view
    require(not args.input and not args.samplesheet, "FASTQ entry cannot be combined with GFA input/samplesheet")
    require(not args.reuse_from and not args.reuse_plan_only,
            "FASTQ-stage reuse is not implemented; --reuse-from currently requires GFA entry")
    _, hashes, facts = paired_inputs(args)
    # Fail on missing tools/database before spending time on QC/assembly.
    for key in ("trim_galore", "unicycler", "classifier", "binner", "mash_executable"):
        tool_path(getattr(args, key))
    require(all(Path(args.database_prefix + f".{i}.cf").is_file() for i in (1, 2, 3)),
            "Missing Centrifuge database index")
    sample_names([args.sample_id])
    out = Path(args.output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    initialize(out)
    directories = {kind: attempt_directory(out, kind, args.sample_id) for kind in ('qc', 'assemble', 'analysis')}
    record = dict(entry_stage="reads", run_id=uuid4().hex, software_version=__version__,
                  status="running", started_at=now(), finished_at=None, issues=[],
                  configuration=configuration_record(args), input_sha256=hashes,
                  input_facts=facts, stages={}, limitations=["Single paired sample; no reads-stage reuse",
                  "Sequential driver, not a complete Snakemake DAG", "No biological accuracy certification"])
    save_json(out / "run.json", record)
    try:
        child = copy.copy(args)
        child.configuration = None  # Parent retains original user configuration; stages record effective values.
        child.output = str(out / directories['qc'])
        ok, receipt = qc(child)
        record["stages"]["qc"] = receipt
        preparation_view(out, 'qc', args.sample_id, Path(child.output), receipt)
        save_json(out / "run.json", record)
        require(ok, f"QC failed; inspect {directories['qc']}/stage.json")
        child.read1, child.read2 = receipt["products"]["read1"], receipt["products"]["read2"]
        child.output = str(out / directories['assemble'])
        ok, receipt = assemble(child)
        record["stages"]["assemble"] = receipt
        preparation_view(out, 'assemble', args.sample_id, Path(child.output), receipt)
        save_json(out / "run.json", record)
        require(ok, f"Assembly failed; inspect {directories['assemble']}/stage.json")
        child.input = receipt["products"]["gfa"]
        child.output = str(out / directories['analysis'])
        child._layout_root = str(out)
        child.read1 = child.read2 = None
        ok, receipt = run(child)
        record["stages"]["analysis"] = {"path": directories['analysis'] + '/run.json', "status": receipt["status"]}
        require(ok, f"Downstream analysis failed; inspect {directories['analysis']}/run.json")
        # Recheck all upstream products after downstream work, not merely reads.
        for name in ("qc", "assemble"):
            for relative, expected in record["stages"][name]["outputs_sha256"].items():
                require(sha256(out / directories[name] / relative) == expected, f"Upstream output changed: {name}/{relative}")
        unchanged(hashes)
        configuration_record(args)
        record.update(status="success", exit_code=0,
                      matrix='results/cluster_isolate_bin_derived.tsv')
        publish_results(out, out / directories['analysis'], receipt,
                        [(args.sample_id, kind, directories[kind], record['stages'][kind]) for kind in ('qc', 'assemble')])
    except (ValueError, OSError, UnicodeError, EOFError) as error:
        record.update(status="failed", exit_code=2)
        record["issues"].append(dict(severity="error", code="reads_run_failed", message=str(error)))
        record['matrix'] = None
    record["finished_at"] = now()
    rows = []
    for name in ("qc", "assemble", "classify", "bin", "cluster", "matrix"):
        location = out / directories[name] / 'stage_status.tsv' if name in {'qc', 'assemble'} else out / directories['analysis'] / 'stage_status.tsv'
        existing = read_table(location, "stage_status") if location.exists() else []
        found = next((r for r in existing if r["stage"] == name), None)
        rows.append(found or dict(sample_id=args.sample_id, stage=name, status="not_analyzed",
                    reason="upstream_failed", started_at=None, finished_at=None, exit_code=None))
    if record["status"] == "failed":
        for row in rows:
            if row["stage"] in {"cluster", "matrix"} and row["status"] == "success":
                row.update(status="failed", reason="parent_provenance_failure", exit_code=2)
    write_table(out / "stage_status.tsv", "stage_status", rows)
    record["outputs_sha256"] = {p.relative_to(out).as_posix(): sha256(p) for p in out.rglob("*")
                               if p.is_file() and p != out / "run.json"}
    save_json(out / "run.json", record)
    return record["status"] == "success", record
