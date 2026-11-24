"""Readable output paths and verified, small result views (layout version 2)."""
import csv
import json
import os
from pathlib import Path
import re
import shutil

from .contracts import sha256, valid_id


VERSION = 2


def sample_names(samples):
    seen = set()
    for sample in samples:
        if (not valid_id(sample) or sample.endswith('.') or sample.casefold() in seen
                or sample.split('.')[0].upper() in {'CON', 'PRN', 'AUX', 'NUL',
                    *(f'COM{i}' for i in range(1, 10)), *(f'LPT{i}' for i in range(1, 10))}):
            raise ValueError(f'Unsafe, duplicate or case-colliding sample directory: {sample}')
        seen.add(sample.casefold())


def initialize(root, resume=False):
    marker = root / 'output_layout.json'
    expected = {'format': VERSION, 'application': 'PlasTrace results', 'style': 'stage-sample'}
    if resume:
        if not marker.is_file() or json.loads(marker.read_text(encoding='utf-8')) != expected:
            raise ValueError('Resume requires the supported stage/sample output layout; use a new output for older layouts')
    else:
        marker.write_text(json.dumps(expected) + '\n', encoding='utf-8')


def next_directory(root, parent, prefix='run', create=False):
    """Called under the controller lock; atomic mkdir also protects invocations."""
    base = root / parent
    base.mkdir(parents=True, exist_ok=True)
    for number in range(1, 1000000):
        relative = Path(parent) / f'{prefix}-{number:03d}'
        path = root / relative
        if path.exists():
            continue
        if create:
            try:
                path.mkdir()
            except FileExistsError:
                continue
        return relative.as_posix()
    raise ValueError('Too many execution attempts')


def attempt_directory(root, stage, sample):
    parent = 'provenance/analysis' if stage == 'analysis' else f'provenance/work/{"assembly" if stage == "assemble" else stage}/{sample}'
    return next_directory(root, parent)


def paths(root, samples, attempt='run-001'):
    sample_names(samples)
    if not re.fullmatch(r'run-\d{3,6}', attempt):
        raise ValueError('Invalid analysis attempt name')
    return dict(classification={s: f'provenance/work/classification/{s}/{attempt}' for s in samples},
                binning={s: f'provenance/work/binning/{s}/{attempt}' for s in samples},
                mash=f'provenance/work/mash/{attempt}', network=f'provenance/work/network/{attempt}')


def artifact_root(receipt_folder, record):
    receipt_folder = Path(receipt_folder).resolve()
    if record.get('output_layout') != VERSION:
        return receipt_folder
    root = Path(record['artifact_root']).resolve()
    # Only the run root itself or its precisely named analysis receipt may own
    # this manifest. Never accept arbitrary external roots from a receipt.
    if receipt_folder != root:
        relative = receipt_folder.relative_to(root).as_posix()
        if not re.fullmatch(r'provenance/analysis/(?:run|attempt)-\d{3,6}', relative):
            raise ValueError('Invalid analysis receipt/artifact root relationship')
    return root


def public_directory(stage, sample=None):
    stage = 'assembly' if stage == 'assemble' else stage
    return f'{stage}/{sample}' if sample else stage


def retire_view(root, relative):
    """Move only a managed view; backing products and receipts never move."""
    path = root / relative
    if not path.exists():
        return
    marker = path / '.PlasTrace-view.json'
    if not marker.is_file() or json.loads(marker.read_text(encoding='utf-8')).get('format') != 1:
        raise ValueError(f'Refuse to replace an unmanaged result directory: {relative}')
    if path.is_symlink() or not path.resolve().is_relative_to(root):
        raise ValueError('Result view escapes its output root')
    archived = root / next_directory(root, 'provenance/views/history/' + relative)
    path.rename(archived)


def publish_view(root, relative, source, outputs):
    """Expose verified files directly under stage/sample without copying reads.

    Hard links are supported on the target Linux filesystems and Windows NTFS.
    They are ordinary directory entries sharing bytes with immutable provenance
    products. No symlink privileges or repeated large-file copies are needed.
    """
    source = Path(source).resolve()
    if not source.is_relative_to(root) or source == root:
        raise ValueError('Invalid stage view source')
    expected = dict(format=1, source=source.relative_to(root).as_posix(), outputs_sha256=outputs)
    destination = root / relative
    if not destination.resolve().is_relative_to(root):
        raise ValueError('Stage view destination escapes its output root')
    marker = destination / '.PlasTrace-view.json'
    if marker.is_file() and json.loads(marker.read_text(encoding='utf-8')) == expected:
        actual = {p.relative_to(destination).as_posix() for p in destination.rglob('*') if p.is_file()}
        if actual == set(outputs) | {'.PlasTrace-view.json'} and all(
                (destination / name).is_file() and sha256(destination / name) == digest
                for name, digest in outputs.items()):
            return
    pending = root / next_directory(root, 'provenance/views/pending', create=True)
    for name, digest in outputs.items():
        file = (source / name).resolve()
        if Path(name).is_absolute() or not file.is_relative_to(source) or sha256(file) != digest:
            raise ValueError('Invalid or changed stage view product: ' + name)
        target = pending / name
        target.parent.mkdir(parents=True, exist_ok=True)
        try:
            os.link(file, target)
        except OSError as error:
            raise ValueError('Output filesystem must support hard links for stage/sample views') from error
    (pending / '.PlasTrace-view.json').write_text(json.dumps(expected, indent=2) + '\n', encoding='utf-8')
    retire_view(root, relative)
    destination.parent.mkdir(parents=True, exist_ok=True)
    pending.rename(destination)


def preparation_view(root, stage, sample, folder, record):
    folder = Path(folder)
    outputs = dict(record['outputs_sha256'])
    for name in ('stage.json', 'stage_status.tsv'):
        if (folder / name).is_file():
            outputs[name] = sha256(folder / name)
    publish_view(root, public_directory(stage, sample), folder, outputs)


def analysis_files(root, receipt_folder, stage_paths):
    folders = [receipt_folder, *(root / p for kind in ('classification', 'binning')
                               for p in stage_paths[kind].values()),
               root / stage_paths['mash'], root / stage_paths['network']]
    # Direct GFA runs have receipt_folder == root: only visit current outputs.
    if receipt_folder == root:
        folders = [root / n for n in ('standard', 'logs', 'manifests', 'results')]
        folders += [root / p for kind in ('classification', 'binning') for p in stage_paths[kind].values()]
        folders += [root / stage_paths['mash'], root / stage_paths['network']]
        files = {p for p in root.iterdir() if p.is_file() and p.name not in ('run.json', 'stage_status.tsv')}
    else:
        files = set()
    for folder in folders:
        if folder.exists():
            files.update(p for p in folder.rglob('*') if p.is_file() and p != receipt_folder / 'run.json'
                         and p != receipt_folder / 'stage_status.tsv')
    return sorted(files)


def invalidate_results(root, invocation):
    """Preserve the previous view, but never present it as the current run."""
    current = root / 'results'
    if current.exists():
        target = root / 'provenance/published' / Path(invocation).name
        target.parent.mkdir(parents=True, exist_ok=True)
        current.rename(target)
    pending = root / '.results-pending'
    if pending.exists():
        target = root / 'provenance/published' / ('pending-' + Path(invocation).name)
        target.parent.mkdir(parents=True, exist_ok=True)
        pending.rename(target)
    # A previous network must not remain at the fixed public path while the
    # current invocation is still running or has failed upstream.
    for kind in ('classification', 'binning'):
        parent = root / kind
        if parent.exists():
            for path in sorted(parent.iterdir()):
                if (path / '.PlasTrace-view.json').is_file():
                    retire_view(root, path.relative_to(root).as_posix())
    for kind in ('mash', 'network'):
        if (root / kind / '.PlasTrace-view.json').is_file():
            retire_view(root, kind)


def publish_results(root, receipt_folder, record, preparation=()):
    """Publish only after the caller has verified the entire current execution."""
    if record.get('status') != 'success':
        raise ValueError('Cannot publish unsuccessful analysis')
    source_root = artifact_root(receipt_folder, record)
    if source_root != root:
        raise ValueError('Result publication root differs from verified artifacts')
    manifest = record.get('outputs_sha256')
    if not manifest:
        manifest = {p.relative_to(root).as_posix(): sha256(p)
                    for p in analysis_files(root, receipt_folder, record['stage_paths'])}
    aliases = []
    for kind in ('classification', 'binning'):
        for sample, directory in record['stage_paths'][kind].items():
            aliases.append((directory, public_directory(kind, sample)))
    aliases += [(record['stage_paths'][kind], kind) for kind in ('mash', 'network')]
    for directory, public in aliases:
        prefix = directory + '/'
        publish_view(root, public, root / directory,
                     {name[len(prefix):]: digest for name, digest in manifest.items() if name.startswith(prefix)})
    for sample, kind, directory, receipt in preparation:
        preparation_view(root, kind, sample, root / directory, receipt)

    def visible(name):
        for directory, public in aliases:
            if name.startswith(directory + '/'):
                return public + name[len(directory):]
        return name
    temporary = root / '.results-pending'
    if temporary.exists() or (root / 'results').exists():
        raise ValueError('Result publication destination already exists')
    temporary.mkdir()
    try:
        network = root / record['stage_paths']['network']
        sources = {'summary.txt': receipt_folder / 'summary.txt',
                   **{name: network / name for name in ('clusters.tsv', 'edges.tsv', 'cluster_isolate_bin_derived.tsv')},
                   'sample_status.tsv': network / 'sample_selection.tsv'}
        for name in ('cluster_labels.tsv', 'cluster_isolate_readable.tsv', 'report.html', 'report.json', 'unbinned_fragments.tsv'):
            if (network / name).is_file():
                sources[name] = network / name
        sources.update({f'standard/{p.name}': p for p in (receipt_folder / 'standard').glob('*.tsv')})
        for name, path in sources.items():
            # The final run manifest is assembled by run() after its own publish;
            # a controller receives an already manifested analysis receipt.
            expected = manifest.get(path.relative_to(root).as_posix())
            if expected is None or sha256(path) != expected:
                raise ValueError(f'Changed result source: {path}')
            target = temporary / name
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
            if sha256(path) != sha256(target):
                raise ValueError(f'Result copy changed: {path}')
        index = []
        for kind in ('classification', 'binning'):
            for sample, relative in record['stage_paths'][kind].items():
                for name, digest in sorted(manifest.items()):
                    if name.startswith(relative + '/'):
                        p = root / name
                        if sha256(p) != digest:
                            raise ValueError(f'Changed analysis artifact: {p}')
                        index.append((sample, kind, 'success', Path(relative).name, p.name,
                                      visible(name), digest))
        for kind in ('mash', 'network'):
            relative = record['stage_paths'][kind]
            for name, digest in sorted(manifest.items()):
                if name.startswith(relative + '/'):
                    p = root / name
                    if sha256(p) != digest:
                        raise ValueError(f'Changed analysis artifact: {p}')
                    index.append(('', kind, 'success', Path(relative).name, p.name, visible(name), digest))
        for name, digest in sorted(manifest.items()):
            p = root / name
            if p.is_relative_to(receipt_folder / 'logs') or p.is_relative_to(receipt_folder / 'standard'):
                if sha256(p) != digest:
                    raise ValueError(f'Changed analysis record: {p}')
                index.append(('', 'provenance', 'success', receipt_folder.name, p.name, name, digest))
        for sample, kind, directory, receipt in preparation:
            for relative, digest in receipt['outputs_sha256'].items():
                p = root / directory / relative
                if sha256(p) != digest:
                    raise ValueError(f'Changed preparation artifact: {p}')
                index.append((sample, kind, 'success', Path(directory).name, p.name,
                              public_directory(kind, sample) + '/' + relative, digest))
        with (temporary / 'result_index.tsv').open('w', encoding='utf-8', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['sample_id', 'stage', 'status', 'execution_id', 'role', 'relative_path', 'sha256'])
            writer.writerows(index)
        (temporary / 'status.json').write_text(json.dumps(dict(status='success', output_layout=VERSION,
            analysis_receipt=(receipt_folder / 'run.json').relative_to(root).as_posix(),
            matrix='results/cluster_isolate_bin_derived.tsv'), indent=2) + '\n', encoding='utf-8')
        temporary.rename(root / 'results')
    except BaseException:
        # Keep diagnostic files for the next invocation to archive; a partial
        # view is never renamed into results/.
        raise
