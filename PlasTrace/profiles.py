"""Reusable settings and an isolated launcher; no tool installation or activation."""
import json
import os
from pathlib import Path
import shlex
import shutil
import sys
from types import SimpleNamespace

from . import __version__
from .contracts import sha256
from .run import require
from .scan import now

TOOLS = {'classifier','binner','mash_executable','executable','trim_galore','unicycler','snakemake'}
SITE_KEYS = TOOLS | {
    'species','database_prefix','threads','quality','read_min_length','assembly_memory_gb','assembly_mode',
    'min_length','plasmid_cutoff','chromosome_cutoff','walks','bold_sd','repeat_sd','bin_threshold',
    'walk_filter','edge_threshold','modularity','include_isolated','k','sketch_size','threshold','boundary',
    'timeout','qc_timeout','assembly_timeout','classify_timeout','bin_timeout','mash_timeout',
    'cores','memory_mb','qc_memory_mb','assembly_memory_mb','analysis_memory_mb',
}

LAUNCHER = '''import json, os, sys
from pathlib import Path
root = Path(__file__).resolve().parents[1]
profile = json.loads((root / "profile.json").read_text(encoding="utf-8"))
if profile.get("application") != "PlasTrace profile" or profile.get("status") != "ready":
    raise SystemExit("Incomplete PlasTrace profile")
python = profile["python"]
env = os.environ.copy()
for key in ("PYTHONPATH", "PYTHONHOME", "LD_LIBRARY_PATH", "LD_PRELOAD"):
    env.pop(key, None)
env.update(PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1",
           PlasTrace_CONFIG=str(root / "config.json"))
env["PATH"] = str(Path(python).parent) + os.pathsep + env.get("PATH", "")
argv = [python, "-I", "-B", "-u", str(Path(profile["release"]) / "scripts/PlasTrace.py"), *sys.argv[1:]]
if os.name == "nt":
    import subprocess
    raise SystemExit(subprocess.run(argv, env=env, check=False).returncode)
os.execve(python, argv, env)
'''


def path_checks(values, *, require_model=False):
    """Existence/readiness only: no version probes or dependency certification."""
    checks, issues = {}, []
    for name in sorted(TOOLS & values.keys()):
        value = values[name]
        found = shutil.which(value)
        checks[name] = dict(requested=value, resolved=str(Path(found).resolve()) if found else None,
                            available=bool(found))
        if not found:
            issues.append('Executable not found: ' + name + '=' + value)
    prefix = values.get('database_prefix')
    if require_model and not values.get('species'):
        issues.append('Declared species is required')
    if require_model and not prefix:
        issues.append('Database prefix is required')
    if prefix:
        files = [Path(prefix + f'.{n}.cf') for n in (1,2,3)]
        checks['database_prefix'] = dict(prefix=prefix, files={str(p):p.is_file() and p.stat().st_size > 0 for p in files})
        if not all(checks['database_prefix']['files'].values()):
            issues.append('Missing/empty database index files')
    return checks, issues


def configure(args, sections):
    from .cli import read_settings
    source, profile = Path(args.from_config).resolve(), Path(args.profile).resolve()
    release = Path(__file__).resolve().parents[1]
    require(not profile.exists(), 'Profile already exists; choose a new directory: ' + str(profile))
    require(not profile.is_relative_to(release) and not release.is_relative_to(profile),
            'Keep profiles separate from the immutable release')
    require((release / 'scripts/PlasTrace.py').is_file(), 'Configure requires a source-release directory')
    _, original, origin = read_settings(sections, source)
    require(args.from_section in original and original[args.from_section], 'Missing/empty source section: ' + args.from_section)
    common = {k:v for k,v in original[args.from_section].items() if k in SITE_KEYS}
    settings = {}
    for command, parser in sections.items():
        supported = {a.dest for a in parser._actions}
        inherited = {k:v for k,v in common.items() if k in supported}
        if command == 'mash' and 'mash_executable' in common:
            inherited['executable'] = common['mash_executable']
        if 'mash_executable' in supported and args.from_section == 'mash' and 'executable' in common:
            inherited['mash_executable'] = common['executable']
        timeout_key = ('assembly' if command == 'assemble' else command) + '_timeout'
        if command in {'qc','assemble','classify','bin','mash'} and common.get(timeout_key) is not None:
            inherited['timeout'] = common[timeout_key]
        inherited.update({k:v for k,v in original[command].items() if k in SITE_KEYS})
        if command=='classify' and not {'species','database_prefix','classifier'} & inherited.keys():
            continue  # Mash/bin-only settings do not declare an available classifier/model.
        for key in TOOLS & inherited.keys():
            value = inherited[key]
            if '/' in value or '\\' in value:
                inherited[key] = str((source.parent / value).resolve())
            else:
                found = shutil.which(value)
                if found:
                    inherited[key] = str(Path(found).resolve())
        if inherited:
            settings[command] = inherited
    checks, issues = {}, []
    for command, values in settings.items():
        checked = dict(values)
        if command == 'classify':
            checked.setdefault('classifier','plasmidCC')
            checked.setdefault('binner','gplas')
        checks[command], problems = path_checks(checked, require_model=command == 'classify')
        issues.extend(command + ': ' + problem for problem in problems)
    require('classify' in settings or settings.get('mash',{}).get('executable'),
            'Source settings need classification/model configuration or a Mash executable for existing bins')
    require(not issues, '; '.join(issues))
    require(sha256(source) == origin['sha256'], 'Source configuration changed while configuring')
    manifest = None
    if (release / 'bundle_manifest.json').exists():
        from .release import verify
        manifest = verify(release)
    python = str(Path(sys.executable).resolve())
    profile.mkdir(parents=True,exist_ok=False)
    (profile / 'bin').mkdir()
    (profile / 'config.json').write_text(json.dumps(settings,ensure_ascii=False,indent=2)+'\n',encoding='utf-8',newline='\n')
    (profile / 'bin/_launch.py').write_text(LAUNCHER,encoding='utf-8',newline='\n')
    shell = ('#!/bin/sh\n'
             'unset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH LD_PRELOAD\n'
             'exec ' + shlex.quote(python) + ' -I -B -u ' + shlex.quote(str(profile / 'bin/_launch.py')) + ' "$@"\n')
    entry = profile / 'bin/PlasTrace'
    entry.write_text(shell,encoding='utf-8',newline='\n')
    entry.chmod(0o755)
    record = dict(format=1,application='PlasTrace profile',status='ready',software_version=__version__,
                  created_at=now(),release=str(release),release_verified=manifest is not None,
                  revision=manifest.get('revision') if manifest else None,python=python,
                  source_config=dict(path=str(source),sha256=origin['sha256'],section=args.from_section),
                  config_sha256=sha256(profile/'config.json'),configured_sections=sorted(settings),path_checks=checks,
                  limitations=['Linux shell entry; no dependency installation or tool version validation',
                               'File presence does not certify database compatibility',
                               'Global current.json and stable launcher are unchanged'])
    # Ready marker last: an incomplete setup cannot silently become a runnable profile.
    (profile / 'profile.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf-8',newline='\n')
    return dict(status='passed',profile=str(profile),launcher=str(entry),config=str(profile/'config.json'),
                release=str(release),issues=[],scope='Configuration and file presence only; no analysis executed')


def dependency_scope(command, values):
    """Select declared dependencies only; do not resolve tools or run probes."""
    from .entries import infer_entry
    from .split_dag import STAGE_TOOLS, sample_steps

    entry = None
    if command == 'dag':
        entry = values['entry_stage']
        split = values['split_stages']
        require(split or (entry == 'reads' and not values['classification_dir'] and not values['bins_complete']),
                'Later/automatic entry stages require --split-stages (matching the explicit dag command)')
        if split:
            require(values['workflow_target'] == 'matrix',
                    'Split stages currently target matrix; use the original DAG for assemble-only')
            if entry == 'auto':
                require(not (values['input'] and values['samplesheet']), 'Use only one of --input or --samplesheet')
                entry = infer_entry(SimpleNamespace(**values))
            require(not values['classification_dir'] or entry == 'classification',
                    '--classification-dir requires classification entry')
            require(not values['bins_complete'] or entry == 'bins', '--bins-complete requires bins entry')
            stages = (*sample_steps(entry), 'analysis')
        else:
            stages = ('qc', 'assemble') + (('classify', 'bin', 'analysis') if values['workflow_target'] == 'matrix' else ())
    elif command == 'workflow':
        entry = 'reads'
        stages = ('qc', 'assemble') + (('classify', 'bin', 'analysis') if values['workflow_target'] == 'matrix' else ())
    elif command == 'run':
        entry = 'reads' if values['read1'] or values['read2'] else 'assembly'
        stages = (('qc', 'assemble') if entry == 'reads' else ()) + ('classify', 'bin', 'analysis')
    else:
        stages = {'qc': ('qc',), 'assemble': ('assemble',), 'classify': ('classify',),
                  'bin': ('bin',), 'mash': (), 'scan': (), 'network': ()}[command]
    tools = {key for stage in stages for key in STAGE_TOOLS[stage]}
    if command == 'dag':
        tools.add('snakemake')
    if command == 'mash':
        tools.add('executable')
    return dict(entry_stage=entry, stages=list(stages), tools=sorted(tools),
                requires_model='classify' in stages)


def show_configuration(args, sections):
    from .cli import PATH_OPTIONS, read_settings, selected_config
    defaults, configured, origin = read_settings(sections, selected_config(args.config))
    command = args.target_command
    values = {**defaults[command],**configured[command]}
    sources = {k:'config' if k in configured[command] else 'default' for k in values}
    for key in ('entry_stage','split_stages','input','samplesheet','classification_dir',
                'bins_complete','workflow_target','read1','read2'):
        if hasattr(args, key):
            require(key in values, '--' + key.replace('_','-') + ' is not supported for ' + command)
            value = getattr(args, key)
            values[key] = str(Path(value).resolve()) if key in PATH_OPTIONS else value
            sources[key] = 'cli'
    checks, issues = ({}, [])
    scope = None
    if args.check_paths:
        scope = dependency_scope(command, values)
        checked = {key:values[key] for key in scope['tools']}
        if scope['requires_model']:
            checked.update(species=values.get('species'), database_prefix=values.get('database_prefix'))
        checks, issues = path_checks(checked, require_model=scope['requires_model'])
    return dict(status='failed' if issues else 'passed',command=command,software_version=__version__,
                configuration=dict(file=origin,values=values,sources=sources),
                dependency_scope=scope,path_checks=checks,issues=issues,analysis_executed=False,
                scope='Settings and optional file presence only; no native commands or database hashing')
