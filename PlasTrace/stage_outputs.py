"""Independent-stage adapters using the stage/sample layout publisher."""
import csv
import json
import os
from pathlib import Path

from .contracts import sha256
from .layout import VERSION, public_directory, publish_view, attempt_directory
from .reuse import checked_path


def plan_source_context(source_root, rows, kind):
    """Fingerprint available upstream views without rerunning their tools.

    Full source runs retain their QC/assembly/classification context by hard link.
    Partial returned archives remain usable, with missing source files recorded.
    These are references to an earlier run, not newly executed successful stages.
    """
    if source_root is None:
        return []
    plans = []
    stages = ('qc', 'assembly', 'classification') if kind == 'bin' else ('qc', 'assembly')
    for row in rows:
        for stage in stages:
            source = source_root / stage / row['sample_id']
            marker = source / '.PlasTrace-view.json'
            receipt = source / 'stage.json'
            if receipt.is_file():
                source_record = json.loads(receipt.read_text(encoding='utf-8'))
                if source_record.get('status') != 'success' or source_record.get('exit_code') != 0:
                    raise ValueError('Source stage is not successful: ' + str(receipt))
            if marker.is_file():
                manifest_path = marker
                value = json.loads(marker.read_text(encoding='utf-8'))
                if value.get('format') != 1:
                    raise ValueError('Unrecognized source view: ' + str(marker))
                outputs = value['outputs_sha256']
            elif receipt.is_file():
                manifest_path = receipt
                value = json.loads(receipt.read_text(encoding='utf-8'))
                if value.get('status') != 'success' or value.get('exit_code') != 0:
                    raise ValueError('Source stage is not successful: ' + str(receipt))
                outputs = {**value['outputs_sha256'], 'stage.json': sha256(receipt)}
            else:
                continue
            if not isinstance(outputs, dict) or not outputs:
                raise ValueError('Empty source context manifest: ' + str(manifest_path))
            available, missing = {}, []
            for name, expected in outputs.items():
                file = checked_path(source, name)
                if not file.is_file():
                    missing.append(name)
                elif sha256(file) != expected:
                    raise ValueError('Changed upstream context artifact: ' + str(file))
                else:
                    available[name] = expected
            if available:
                plans.append(dict(stage=stage, sample_id=row['sample_id'], source_directory=str(source),
                                  source_manifest=str(manifest_path), source_manifest_sha256=sha256(manifest_path),
                                  outputs=available, missing_source_files=sorted(missing)))
    return plans


def link_source_context(root, plans):
    linked = []
    for plan in plans:
        if sha256(plan['source_manifest']) != plan['source_manifest_sha256']:
            raise ValueError('Source context manifest changed')
        relative = attempt_directory(root, plan['stage'], plan['sample_id'])
        folder = root / relative
        folder.mkdir()
        source = Path(plan['source_directory'])
        for name, expected in plan['outputs'].items():
            file, target = checked_path(source, name), checked_path(folder, name)
            if sha256(file) != expected:
                raise ValueError('Source context changed while linking: ' + str(file))
            target.parent.mkdir(parents=True, exist_ok=True)
            try:
                os.link(file, target)
            except OSError as error:
                raise ValueError('Upstream context requires same-filesystem hard links; choose an output on the source filesystem') from error
            if sha256(target) != expected:
                raise ValueError('Linked source context changed: ' + str(target))
        publish_view(root, public_directory(plan['stage'], plan['sample_id']), folder, plan['outputs'])
        linked.append(dict(stage=plan['stage'], sample_id=plan['sample_id'], action='linked_source',
                           source_directory=plan['source_directory'], source_manifest=plan['source_manifest'],
                           source_manifest_sha256=plan['source_manifest_sha256'], directory=relative,
                           linked_files=len(plan['outputs']), complete_source_view=not plan['missing_source_files'],
                           missing_source_files=plan['missing_source_files'], executed_here=False))
    (root / 'manifests/source_context.json').write_text(json.dumps(linked, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    return linked


def stage_view(root, kind, sample, directory, record):
    """Use the common verified hard-link view for a standalone stage receipt."""
    source = root / directory
    public = public_directory('classification' if kind == 'classify' else 'binning', sample)
    outputs = {}
    manifest = {**record['outputs_sha256'], 'stage.json': sha256(source / 'stage.json')}
    for name, digest in manifest.items():
        if name.startswith('standard/') or name == 'summary.txt':
            continue
        outputs[name] = digest
    publish_view(root, public, source, outputs)


def publish_stage_results(root, kind, entries, *, context=()):
    """Central results for independent classify/bin, with no matrix claim."""
    from .contracts import read_table, write_table
    if not entries or any(e['record']['status'] != 'success' for e in entries):
        raise ValueError('Cannot publish unsuccessful independent stages')
    pending = root / '.results-pending'
    if pending.exists() or (root / 'results').exists():
        raise ValueError('Result publication destination already exists')
    pending.mkdir()
    standard = pending / 'standard'
    standard.mkdir()
    tables, statuses, index = {}, [], []
    summary = [f'{kind}: success', f'Samples: {len(entries)}',
               'Candidate bins are predictions; no biological truth evaluation.',
               'This independent stage does not compute Mash, clusters or a matrix.', '']
    for entry in entries:
        sample, directory, record = entry['sample_id'], entry['directory'], entry['record']
        folder = root / directory
        if json.loads((folder / 'stage.json').read_text(encoding='utf-8')) != record:
            raise ValueError('Changed stage receipt: ' + str(folder / 'stage.json'))
        for name, digest in record['outputs_sha256'].items():
            if sha256(folder / name) != digest:
                raise ValueError('Changed stage artifact: ' + str(folder / name))
        stage_view(root, kind, sample, directory, record)
        public = public_directory('classification' if kind == 'classify' else 'binning', sample)
        marker = json.loads((root / public / '.PlasTrace-view.json').read_text(encoding='utf-8'))
        for name, digest in sorted(marker['outputs_sha256'].items()):
            index.append((sample, kind, record['status'], Path(directory).name, Path(name).name,
                          public + '/' + name, digest))
        recorded_tables = {name for name in record['outputs_sha256'] if name.startswith('standard/')
                           and len(Path(name).parts) == 2 and name.endswith('.tsv')}
        actual_tables = {p.relative_to(folder).as_posix() for p in (folder / 'standard').glob('*.tsv')}
        if actual_tables != recorded_tables:
            raise ValueError('Unrecorded or missing standard table in stage: ' + str(folder))
        for name in sorted(recorded_tables):
            table = folder / name
            tables.setdefault(table.stem, []).extend(read_table(table, table.stem))
        facts = record.get('output_facts', {})
        count = facts.get('accepted_bins')
        statuses.append(dict(sample_id=sample, input_status='success', included=True, reason=None, bin_count=count))
        summary.append(f'{sample}: success; action={record["reuse"]["action"]}; accepted candidate bins={count if count is not None else "not a bin stage"}')
    for item in context:
        if sha256(item['source_manifest']) != item['source_manifest_sha256']:
            raise ValueError('Changed linked source manifest: ' + item['source_manifest'])
        public = public_directory(item['stage'], item['sample_id'])
        marker = json.loads((root / public / '.PlasTrace-view.json').read_text(encoding='utf-8'))
        for name, digest in sorted(marker['outputs_sha256'].items()):
            if sha256(root / public / name) != digest:
                raise ValueError('Changed linked source context: ' + str(root / public / name))
            index.append((item['sample_id'], item['stage'], 'linked_source', 'source', Path(name).name,
                          public + '/' + name, digest))
    for name, rows in tables.items():
        write_table(standard / f'{name}.tsv', name, rows)
    write_table(pending / 'sample_status.tsv', 'sample_selection', statuses)
    (pending / 'summary.txt').write_text('\n'.join(summary) + '\n', encoding='utf-8')
    for path in sorted(pending.rglob('*')):
        if path.is_file():
            relative = 'results/' + path.relative_to(pending).as_posix()
            index.append(('', kind, 'success', 'cohort', path.name, relative, sha256(path)))
    with (pending / 'result_index.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['sample_id', 'stage', 'status', 'execution_id', 'role', 'relative_path', 'sha256'])
        writer.writerows(index)
    (pending / 'status.json').write_text(json.dumps(dict(status='success', output_layout=VERSION,
        stage=kind, receipt='stages.json', matrix=None), indent=2) + '\n', encoding='utf-8')
    pending.rename(root / 'results')


