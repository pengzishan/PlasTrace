import argparse
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import sys

from . import __version__
from .scan import ScanError, TARGETS, scan
from .network import network, mash
from .run import run
from .reads import qc, assemble, run_reads
from .workflow import workflow
from .dag import dag, worker_main
from .timeouts import TIMEOUT_OPTIONS
from .environment import audit as environment_audit
from .stages import classify, bin_sample


PATH_OPTIONS = {"input", "output", "samplesheet", "metadata", "samples", "bins", "stage_status", "distances", "database_prefix", "mash_run", "reuse_from", "read1", "read2", "source_run", "baseline_snapshot", "classification_dir"}


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate configuration key: {key}")
        result[key] = value
    return result


def read_settings(sections, filename=None):
    """Validate all configured sections without requiring run-specific inputs."""
    document, origin = {}, None
    if filename:
        path = Path(filename).resolve()
        if path.suffix.lower() != ".json":
            raise ValueError("Configuration currently requires UTF-8 JSON; YAML loading is not implemented")
        raw = path.read_bytes()
        document = json.loads(raw.decode("utf-8-sig"), object_pairs_hook=unique_object)
        if not isinstance(document, dict) or set(document) - set(sections):
            raise ValueError("Configuration root must contain only supported sections: " + ", ".join(sections))
        origin = {"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "document": document}
    defaults, configured = {}, {}
    for name, command in sections.items():
        actions = {a.dest: a for a in command._actions if a.dest not in {"help", "config"}}
        values = document.get(name, {})
        if not isinstance(values, dict) or set(values) - set(actions):
            raise ValueError(f"{name}: unknown configuration fields or non-object section")
        defaults[name] = {key: a.default for key, a in actions.items()}
        configured[name] = {}
        for key, value in values.items():
            action = actions[key]
            if key == 'adopt_run':
                raise ValueError('--adopt-run is a per-project CLI option, not a site configuration setting')
            if isinstance(action, argparse.BooleanOptionalAction):
                valid = type(value) is bool
            elif action.type is float:
                valid = type(value) in {int, float} and math.isfinite(value) and 0 <= value <= 1
            elif action.type is int:
                valid = ((value is None or type(value) is int and value >= 0) if key in TIMEOUT_OPTIONS
                         else type(value) is int and value > 0)
            else:
                valid = isinstance(value, str) and bool(value.strip()) and not any(c in value for c in "\x00\r\n\t")
            if not valid or (action.choices is not None and value not in action.choices):
                raise ValueError(f"{name}.{key}: invalid value/type: {value!r}")
            if key in PATH_OPTIONS:
                value = str((Path(origin["path"]).parent / value).resolve())
            configured[name][key] = value
    return defaults, configured, origin


def selected_config(explicit=None, argv=()):
    if explicit:
        return explicit
    if any(flag in argv for flag in ('--help', '-h', '--version')):
        return None
    return os.environ.get('PlasTrace_CONFIG') or None


def configured_args(parser, sections, argv):
    """Merge explicit CLI > selected command configuration > defaults."""
    bootstrap = argparse.ArgumentParser(add_help=False)
    bootstrap.add_argument("--config")
    initial, _ = bootstrap.parse_known_args(argv)
    defaults, configured, origin = read_settings(sections, selected_config(initial.config, argv))
    for name, command in sections.items():
        actions = {a.dest: a for a in command._actions if a.dest not in {"help", "config"}}
        for key, action in actions.items():
            if key in configured[name]:
                action.required = False
            action.default = argparse.SUPPRESS
    explicit = vars(parser.parse_args(argv))
    command = explicit["command"]
    merged = {**defaults[command], **configured[command], **explicit}
    sources = {key: ("cli" if key in explicit else "config" if key in configured[command] else "default")
               for key in defaults[command]}
    for key in PATH_OPTIONS & merged.keys():
        if merged[key] is not None:
            merged[key] = str(Path(merged[key]).resolve())
    if command == 'dag' and not merged.get('output'):
        source = merged.get('input') or merged.get('samplesheet')
        if source:
            source = Path(source).resolve()
            base = Path.cwd()
            if source.is_dir() and base.is_relative_to(source):
                base = source.parent
            label = source.stem if source.is_file() else source.name
            label = ''.join(c if c.isalnum() or c in '-_.' else '_' for c in label)[:64] or 'input'
            token = hashlib.sha256(str(source).encode()).hexdigest()[:8]
            merged['output'] = str((base / 'PlasTrace_results' / (label + '_' + token)).resolve())
            sources['output'] = 'derived'
    args = argparse.Namespace(**merged)
    args.configuration = {"format_version": 1, "command": command, "file": origin,
                          "values": {key: merged[key] for key in defaults[command]}, "sources": sources,
                          "precedence": ["cli", "config", "default"], "profile": None}
    return args


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    original_argv = list(argv)
    if argv and argv[0].startswith('-') and argv[0] not in {'-h','--help','--version'}:
        explicit_start = any(a in {'--entry-stage','--from'} or a.startswith(('--entry-stage=','--from=')) for a in argv)
        argv = ['dag','--split-stages',*([] if explicit_start else ['--entry-stage','auto']),*argv]
    if argv and argv[0] == "_dag-worker":
        return worker_main(argv[1:])
    parser = argparse.ArgumentParser(prog="PlasTrace", description=f"PlasTrace {__version__}: reads, assembly graphs or existing results to candidate plasmid cluster matrices and offline reports",
        epilog="Default workflow: PlasTrace --input INPUT --output OUTPUT [--from reads|assembly|classification|bins]. Subcommands below remain available.")
    parser.add_argument("--version", action="version", version=f"PlasTrace {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)
    initializer = commands.add_parser('configure', help='Create reusable settings and an isolated Linux launcher from existing configuration')
    initializer.add_argument('--from-config', required=True, help='Existing JSON configuration; never modified')
    initializer.add_argument('--from-section', default='dag')
    initializer.add_argument('--profile', required=True, help='New profile directory outside the release')
    inspector = commands.add_parser('show-config', help='Show effective settings without executing analysis')
    inspector.add_argument('--command', dest='target_command', required=True,
                           choices=('scan','network','mash','run','qc','assemble','workflow','dag','classify','bin'))
    inspector.add_argument('--config', help='Explicit configuration overrides the launcher-selected profile')
    inspector.add_argument('--check-paths', action='store_true', help='Check tool/database-file presence; never execute tools')
    inspector.add_argument('--from', '--entry-stage', dest='entry_stage',
                           choices=('auto','reads','assembly','classification','bins'), default=argparse.SUPPRESS,
                           help='Override the inspected DAG start; later/auto starts require --split-stages')
    inspector.add_argument('--split-stages', action=argparse.BooleanOptionalAction, default=argparse.SUPPRESS,
                           help='Inspect the split DAG, matching the explicit dag command')
    context_input = inspector.add_mutually_exclusive_group()
    context_input.add_argument('-i', '--input', default=argparse.SUPPRESS,
                               help='Read-only input context for automatic entry detection')
    context_input.add_argument('--samplesheet', default=argparse.SUPPRESS,
                               help='Read-only input manifest context for automatic entry detection')
    inspector.add_argument('--classification-dir', default=argparse.SUPPRESS)
    inspector.add_argument('--bins-complete', action=argparse.BooleanOptionalAction, default=argparse.SUPPRESS)
    inspector.add_argument('--workflow-target', choices=('assemble','matrix'), default=argparse.SUPPRESS)
    inspector.add_argument('--read1', default=argparse.SUPPRESS)
    inspector.add_argument('--read2', default=argparse.SUPPRESS)
    auditor = commands.add_parser('environment-audit', help='Read-only environment evidence for a finished run; never rerun or adopt results')
    auditor.add_argument('--source-run', required=True, help='Existing directory containing run.json')
    auditor.add_argument('--baseline-snapshot', help='Optional earlier audit snapshot; requires its SHA256')
    auditor.add_argument('--baseline-sha256', help='Expected SHA256 of the supplied earlier audit snapshot')
    auditor.add_argument('-o', '--output', required=True, help='New evidence directory outside the run and environments')
    scanner = commands.add_parser("scan", help="Discover, validate and fingerprint inputs without running analysis tools")
    scanner.add_argument("-i", "--input", required=True, help="Standard input root, or a role directory")
    scanner.add_argument("-o", "--output", required=True, help="New output directory; existing results are never overwritten")
    scanner.add_argument("--samplesheet", help="UTF-8 TSV/CSV with sample_id and input paths, relative to the table")
    scanner.add_argument("--metadata", help="Optional metadata TSV/CSV; cannot enlarge analysis scope")
    scanner.add_argument("--input-type", choices=("auto", "fastq", "assembly", "bins"), default="auto")
    scanner.add_argument("--sample-id", help="Explicit ID for flat single-sample inputs")
    scanner.add_argument("--from", dest="from_stage", choices=("reads", "assembly", "bins"), help="Resolve overlapping input stages explicitly")
    scanner.add_argument("--target", choices=TARGETS, default="scan", help="Check reachability only; does not execute the target (default: scan)")
    scanner.add_argument("--species", help="Explicit species override; original metadata is preserved")
    scanner.add_argument("--allow-partial", action=argparse.BooleanOptionalAction, default=False, help="Exclude structurally valid samples unable to reach target; malformed inputs remain errors")
    graph = commands.add_parser("network", help="Group existing bins using a complete standard distance table; optionally build a matrix")
    graph.add_argument("--samples", required=True, help="Standard samples.tsv from scan or a validated upstream adapter")
    graph.add_argument("--bins", required=True, help="Standard bins.tsv; FASTA paths are relative to this table")
    graph.add_argument("--stage-status", required=True, help="Standard stage_status.tsv with bin-stage evidence")
    graph.add_argument("--distances", required=True, help="Standard five-column TSV using explicit bin IDs; not raw Mash output")
    graph.add_argument("-o", "--output", required=True, help="New directory outside source-table directories")
    graph.add_argument("--threshold", type=float, default=0.01, help="Distance boundary (default 0.01; not an optimized value)")
    graph.add_argument("--boundary", choices=("le", "lt"), default="le", help="le: <= threshold; lt: < threshold")
    graph.add_argument("--target", choices=("cluster", "matrix"), default="matrix")
    graph.add_argument("--allow-partial", action=argparse.BooleanOptionalAction, default=False, help="Explicitly exclude ineligible samples before building the graph")
    graph.add_argument("--distance-origin", choices=("synthetic", "external_unverified", "mash"), required=True, help="mash requires matching --mash-run evidence")
    graph.add_argument("--mash-run", help="Completed native Mash adapter output; required for origin mash")
    masher = commands.add_parser("mash", help="Compute whole-bin distances with Mash 2.3")
    for key in ("samples", "bins", "stage-status"):
        masher.add_argument("--" + key, required=True, help="Standard upstream table")
    masher.add_argument("-o", "--output", required=True)
    masher.add_argument("--executable", default="mash", help="Mash executable name on PATH or absolute path")
    masher.add_argument("--k", type=int, default=21)
    masher.add_argument("--sketch-size", type=int, default=10000)
    masher.add_argument("--threads", type=int, default=4)
    masher.add_argument("--timeout", type=int, default=0, help="Native stage budget in seconds; 0 disables (default)")
    masher.add_argument("--target", choices=("cluster", "matrix"), default="matrix", help="Select sample eligibility only; no network execution")
    masher.add_argument("--allow-partial", action=argparse.BooleanOptionalAction, default=False)
    runner = commands.add_parser("run", help="Run A: Unicycler-format GFA -> plasmidCC -> gplasCC -> Mash -> matrix")
    runner.add_argument("-i", "--input", help="Single original Unicycler-format GFA")
    runner.add_argument("--sample-id", help="Required with --input")
    runner.add_argument("--samplesheet", help="TSV with exactly sample_id,assembly_gfa columns; paths relative to table")
    runner.add_argument("-o", "--output", required=True, help="New run directory; no overwrite or automatic resume")
    runner.add_argument("--reuse-from", help="Existing formal run directory; verify actual files before reusing stages")
    runner.add_argument("--reuse-plan-only", action=argparse.BooleanOptionalAction, default=False,
                        help="Write reuse_report.json only; execute no analysis tools (requires --reuse-from)")
    runner.add_argument("--species", required=True, help="Declared species for this cohort; must match the chosen database")
    runner.add_argument("--database-prefix", required=True, help="Existing Centrifuge index prefix, without .1.cf etc.")
    runner.add_argument("--classifier", default="plasmidCC", help="plasmidCC 1.0.1 executable")
    runner.add_argument("--binner", default="gplas", help="gplasCC 1.0.1 executable")
    runner.add_argument("--mash-executable", default="mash", help="Mash 2.3 executable")
    for option, default in (("threads", 1), ("min-length", 1000),
                            ("walks", 20), ("bold-sd", 5), ("repeat-sd", 2),
                            ("k", 21), ("sketch-size", 10000)):
        runner.add_argument("--" + option, type=int, default=default)
    runner.add_argument("--timeout", type=int, default=0, help="Fallback native-stage budget in seconds; 0 disables (default)")
    for name in ("qc", "assembly", "classify", "bin", "mash"):
        runner.add_argument("--" + name + "-timeout", type=int, default=None,
                            help="Override this stage's budget in seconds; 0 disables; omitted inherits --timeout")
    for option, default in (("plasmid-cutoff", .7), ("chromosome-cutoff", .3),
                            ("bin-threshold", .5), ("walk-filter", .1),
                            ("edge-threshold", .1), ("modularity", .2), ("threshold", .01)):
        runner.add_argument("--" + option, type=float, default=default)
    runner.add_argument("--boundary", choices=("le", "lt"), default="le")
    runner.add_argument("--include-isolated", action=argparse.BooleanOptionalAction, default=True,
                        help="Include native Isolated_N candidates; residual pools never become bins")
    quality = commands.add_parser("qc", help="Validate and trim a paired FASTQ sample with Trim Galore 2.3.0")
    assembler = commands.add_parser("assemble", help="Assemble paired reads with Unicycler 0.5.1; preserve original GFA/FASTA")
    classifier = commands.add_parser("classify", help="Classify one existing GFA with plasmidCC; no binning or Mash")
    binner = commands.add_parser("bin", help="Bin one existing GFA using existing plasmidCC classification; only gplas is required")
    for command in (classifier, binner):
        command.add_argument("-i", "--input", help="Existing GFA, or existing run with assembly/<sample>/assembly/assembly.gfa")
        command.add_argument("--sample-id", help="Required only for a single GFA")
        command.add_argument("--samplesheet", help="TSV: sample_id,assembly_gfa; bin also requires classification_dir")
        command.add_argument("--select-samples", help="Optional comma-separated sample IDs from an existing input run")
        command.add_argument("-o", "--output", required=True, help="One new run root; all samples share stage/sample directories and results/")
        command.add_argument("--binner", default="gplas", help="gplasCC 1.0.1 (used for node extraction in classify)")
        command.add_argument("--min-length", type=int, default=1000)
        command.add_argument("--plasmid-cutoff", type=float, default=.7)
        command.add_argument("--chromosome-cutoff", type=float, default=.3)
        command.add_argument("--timeout", type=int, default=0, help="Native stage budget in seconds; 0 disables (default)")
        command.add_argument("--reuse-from", help="Verify a successful same-version standalone stage in another directory before reuse")
    classifier.add_argument("--species", required=True, help="Declared species matching the chosen database")
    classifier.add_argument("--database-prefix", required=True, help="Existing Centrifuge index prefix")
    classifier.add_argument("--classifier", default="plasmidCC", help="plasmidCC 1.0.1 executable")
    classifier.add_argument("--threads", type=int, default=1)
    binner.add_argument("--classification-dir",
                        help="Existing classification/<sample> or its sample/ subfolder; requires raw labels, filtered FASTA and gplas table")
    for option, default in (("walks", 20), ("bold-sd", 5), ("repeat-sd", 2)):
        binner.add_argument("--" + option, type=int, default=default)
    for option, default in (("bin-threshold", .5), ("walk-filter", .1), ("edge-threshold", .1), ("modularity", .2)):
        binner.add_argument("--" + option, type=float, default=default)
    binner.add_argument("--include-isolated", action=argparse.BooleanOptionalAction, default=True)
    for command in (quality, assembler):
        command.add_argument("--sample-id", required=True)
        command.add_argument("-o", "--output", required=True, help="New output directory")
        command.add_argument("--threads", type=int, default=1)
        command.add_argument("--timeout", type=int, default=0, help="Native stage budget in seconds; 0 disables (default)")
    for command in (quality, assembler, runner):
        command.add_argument("--read1", required=command is not runner, help="Paired FASTQ R1 (plain or gzip)")
        command.add_argument("--read2", required=command is not runner, help="Paired FASTQ R2 (plain or gzip)")
    for command in (quality, runner):
        command.add_argument("--trim-galore", default="trim_galore", help="Trim Galore 2.3.0 executable; QC uses one worker")
        command.add_argument("--quality", type=int, default=20)
        command.add_argument("--read-min-length", type=int, default=20)
    for command in (assembler, runner):
        command.add_argument("--unicycler", default="unicycler", help="Unicycler 0.5.1 executable; its environment bin is prepended to PATH")
        command.add_argument("--assembly-memory-gb", type=int, default=6, help="SPAdes memory budget in GB, not scheduler memory")
        command.add_argument("--assembly-mode", choices=("normal", "conservative", "bold"), default="normal")
    batch = commands.add_parser("workflow", parents=[copy.deepcopy(runner)], add_help=False,
                                help="Sequential batch QC/assembly and cohort analysis with verified recovery")
    for action in batch._actions:
        if action.dest in {"species", "database_prefix"}:
            action.required = False
        if action.dest == "samplesheet":
            action.required = False
            action.help = "TSV with sample_id,read1,read2; paths relative to the table"
        if action.dest == "input":
            action.help = "FASTQ directory; sample IDs come from filenames or sample subdirectories"
        if action.dest in {"sample_id", "read1", "read2", "reuse_from", "reuse_plan_only"}:
            action.help = argparse.SUPPRESS
        if action.dest == "output":
            action.help = "New workflow directory, or existing workflow directory with --resume"
    batch.add_argument("--workflow-target", choices=("assemble", "matrix"), default="matrix")
    batch.add_argument("--select-samples", help="Optional comma-separated sample IDs from --input")
    batch.add_argument("--resume", action=argparse.BooleanOptionalAction, default=False,
                       help="Reopen this workflow directory; verify successful stages before skipping")
    scheduler = commands.add_parser("dag", parents=[copy.deepcopy(batch)], add_help=False,
                                    help="Snakemake QC/assembly/cohort rules with verified recovery")
    scheduler.add_argument("--snakemake", default="snakemake", help="Existing Snakemake 9.27.0 executable")
    scheduler.add_argument('--split-stages',action=argparse.BooleanOptionalAction,default=False,
                           help='Schedule classify and bin per sample before shared Mash/network; separate resume state')
    scheduler.add_argument('--entry-stage','--from',choices=('auto','reads','assembly','classification','bins'),default='reads',
                           help='Start from reads, GFA, GFA plus existing classification, or completed bins; continue to matrix')
    scheduler.add_argument('--classification-dir',help='Existing classification root (or single-sample classification directory) with classification entry')
    scheduler.add_argument('--bins-complete',action=argparse.BooleanOptionalAction,default=False,
                           help='Declare complete external bins when no standard completion tables exist')
    scheduler.add_argument('--batch',action=argparse.BooleanOptionalAction,default=False,
                           help='Process all samples in sequential batches within this invocation, then finalize the complete cohort automatically')
    scheduler.add_argument('--batch-size',type=int,default=10,
                           help='Maximum unfinished samples scheduled in each internal batch (default: 10)')
    scheduler.add_argument('--adopt-run',action='append',
                           help='Verify and reuse successful upstream stages from a compatible finished split DAG, including failed runs; repeat for more runs')
    for action in scheduler._actions:
        if action.dest == 'output':
            action.required = False
            action.help = 'Output project; defaults to PlasTrace_results/<input-name>_<path-hash> in the current directory'
    for name, default in (("cores", 1), ("memory-mb", 8192), ("qc-memory-mb", 2048),
                          ("assembly-memory-mb", 8192), ("analysis-memory-mb", 4096)):
        scheduler.add_argument("--" + name, type=int, default=default)
    for command in (scanner, graph, masher, runner, quality, assembler, batch, scheduler, auditor, classifier, binner):
        command.add_argument("--config", help="UTF-8 JSON with command sections; explicit CLI values take precedence")
    raw_argv = sys.argv[1:] if argv is None else argv
    sections = {"scan": scanner, "network": graph, "mash": masher, "run": runner,
                "qc": quality, "assemble": assembler, "workflow": batch, "dag": scheduler,
                "environment-audit": auditor, "classify": classifier, "bin": binner}
    try:
        if raw_argv and raw_argv[0] in {'configure', 'show-config'}:
            from .profiles import configure, show_configuration
            special = parser.parse_args(raw_argv)
            result = configure(special, sections) if special.command == 'configure' else show_configuration(special, sections)
            print(json.dumps(result, ensure_ascii=False, indent=2))
            return 0 if result['status'] == 'passed' else 2
        args = configured_args(parser, sections, raw_argv)
    except (ValueError, OSError, UnicodeError) as error:
        print(f"Configuration error: {error}", file=sys.stderr)
        return 2
    args.argv = ["PlasTrace", *original_argv]
    try:
        if args.command=='dag' and not args.split_stages and (args.entry_stage!='reads' or args.classification_dir or args.bins_complete):
            raise ValueError('Later/automatic entry stages require --split-stages (enabled by the default no-subcommand entry)')
        runner_function = run_reads if args.command == "run" and (args.read1 or args.read2) else run
        if args.command == 'dag' and args.batch and not args.split_stages:
            raise ValueError('--batch requires the default split-stage workflow')
        if args.command == 'dag' and args.adopt_run and not args.split_stages:
            raise ValueError('--adopt-run requires the default split-stage workflow')
        if args.command == 'dag' and args.configuration['sources'].get('output') == 'derived':
            print('Output project: ' + args.output, flush=True)
        success, result = {"scan": scan, "network": network, "mash": mash, "run": runner_function,
                           "qc": qc, "assemble": assemble, "workflow": workflow, "dag": dag,
                           "environment-audit": environment_audit, "classify": classify, "bin": bin_sample}[args.command](args)
    except (ScanError, ValueError, OSError, UnicodeError, EOFError) as error:
        print(f"{args.command} could not complete: {error}", file=sys.stderr)
        return 2
    print(f"{args.command} {'passed' if success else 'failed'}: {args.output}")
    for item in result["issues"]:
        print(f"[{item['severity']}] {item.get('sample_id') or 'input'}: {item['code']}: {item['message']}",
              file=sys.stderr if args.command in {'classify', 'bin'} and item['severity'] == 'error' else sys.stdout)
    if args.command == 'environment-audit':
        print('Evidence collection only. See environment_audit.json; old results are not certified or modified.')
    elif args.command == "scan":
        print("No classification, binning, clustering or matrix analysis was run.")
    elif args.command == "network":
        print("No Mash, classification or binning tools were run. See sample_selection.tsv for inclusion/exclusion.")
    elif args.command == "mash":
        print("See stage.json for actual external commands and status. No classification, binning or network was run.")
    elif args.command == "workflow":
        print("See workflow.json for decisions and failures; only its current matrix pointer is authoritative.")
    elif args.command == "dag":
        print("See dag.json for current status, results/ for published tables, and logs/invocation-NNN/ for Snakemake logs. No cross-node executor is used.")
    elif args.command in {"qc", "assemble"}:
        print("See stage.json for tool commands, validated products and status. No classification or binning was run.")
    elif args.command in {"classify", "bin"}:
        public = 'classification' if args.command == 'classify' else 'binning'
        print(f'See stages.json and {public}/<sample>/stage.json for status; results/ contains the summary, standard tables and result_index.tsv. Candidate bins are predictions.')
    elif result.get("entry_stage") == "reads":
        print("See run.json and stage_status.tsv; on success the matrix is results/cluster_isolate_bin_derived.tsv.")
    elif result.get("plan_only"):
        print("Plan only: see reuse_report.json. No analysis tools were executed.")
    else:
        print("See run.json and results/summary.txt; final matrix is in results/ on success. Predictions are not validated plasmid truth.")
    return 0 if success else 2
