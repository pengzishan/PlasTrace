"""Read-only dependency evidence; never repairs environments or adopts results."""
from datetime import datetime
import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import posixpath

from .contracts import sha256
from .reuse import ENVIRONMENT_IDENTITY_POLICY, environment_identity, fontconfig_runtime_entries


def changes(before, after):
    """Compare content, not timestamps. Missing legacy details remain unknown."""
    old, new = before.get('identity', {}), after.get('identity', {})
    report = dict(identity_equal=old == new, tools={}, prefix_differences={},
                  platform_equal=old.get('platform') == new.get('platform'),
                  environment_variables_equal=old.get('environment') == new.get('environment'),
                  identity_policy_before=old.get('policy', 'legacy-all-files'),
                  identity_policy_after=new.get('policy', 'legacy-all-files'),
                  runtime_cache_only=False,
                  per_file_baseline_available='prefixes' in before)
    for key in sorted(set(old.get('tools', {})) | set(new.get('tools', {}))):
        a, b = old.get('tools', {}).get(key), new.get('tools', {}).get(key)
        report['tools'][key] = dict(before=a, after=b,
            comparison='unverifiable' if a is None or b is None else 'same' if a == b else 'different')
    if 'prefixes' in before:
        for prefix in sorted(set(before['prefixes']) | set(after.get('prefixes', {}))):
            a, b = before['prefixes'].get(prefix, {}), after.get('prefixes', {}).get(prefix, {})
            diff = {}
            for field in ('files', 'links'):
                left, right = a.get(field, {}), b.get(field, {})
                diff[field] = dict(added=sorted(right.keys() - left.keys()),
                    removed=sorted(left.keys() - right.keys()),
                    changed=[dict(path=k, before=left[k], after=right[k])
                             for k in sorted(left.keys() & right.keys()) if left[k] != right[k]])
            diff['unsupported_links_before'] = a.get('unsupported_links', [])
            diff['unsupported_links_after'] = b.get('unsupported_links', [])
            # Classify each side independently: a cache alias redirected to a
            # dependency must never be hidden as a cache-only change.
            old_runtime = fontconfig_runtime_entries(a.get('files', {}), a.get('links', {}))
            new_runtime = fontconfig_runtime_entries(b.get('files', {}), b.get('links', {}))
            for field, left, right in zip(('files', 'links'), old_runtime, new_runtime):
                for category, runtime in (('runtime_cache_', True), ('dependency_', False)):
                    diff[category + field] = dict(
                        added=[p for p in diff[field]['added'] if (p in right) == runtime],
                        removed=[p for p in diff[field]['removed'] if (p in left) == runtime],
                        changed=[row for row in diff[field]['changed']
                                 if (row['path'] in left and row['path'] in right) == runtime])
            report['prefix_differences'][prefix] = diff
        differences = list(report['prefix_differences'].values())
        changed = lambda section: any(section[field] for field in ('added', 'removed', 'changed'))
        report['runtime_cache_only'] = bool(
            old.get('policy') == new.get('policy') == ENVIRONMENT_IDENTITY_POLICY
            and report['identity_equal'] and report['platform_equal'] and report['environment_variables_equal']
            and any(changed(d['runtime_cache_files']) or changed(d['runtime_cache_links']) for d in differences)
            and not any(changed(d['dependency_files']) or changed(d['dependency_links'])
                        or d['unsupported_links_before'] != d['unsupported_links_after'] for d in differences))
    return report


def package_evidence(snapshot, started, finished):
    """Installed package records and mtime clues are not historical truth."""
    start, end = datetime.fromisoformat(started).timestamp(), datetime.fromisoformat(finished).timestamp()
    results = {}
    for prefix, data in snapshot['prefixes'].items():
        files = data['files']
        evidence = dict(packages=[], metadata_errors=[], checked_files=0, missing_files=[],
                        content_mismatches=[], without_comparable_hash=0, present_links=[],
                        mtime_within_run=[], untracked_files=[])
        tracked = set()
        for name in sorted(files):
            if not name.startswith('conda-meta/') or not name.endswith('.json'):
                continue
            path = Path(prefix) / name
            try:
                raw = path.read_bytes()
                if hashlib.sha256(raw).hexdigest() != files[name]:
                    raise ValueError('Metadata changed during audit')
                record = json.loads(raw)
                evidence['packages'].append({k: record.get(k) for k in ('name', 'version', 'build')})
                tracked.update(record.get('files', []))
                for entry in record.get('paths_data', {}).get('paths', []):
                    item = entry['_path']
                    tracked.add(item)
                    # Relocated prefixes invalidate the archive hash. Only use
                    # an installed hash or an explicitly unrelocated hardlink.
                    expected = entry.get('sha256_in_prefix')
                    if not expected and not entry.get('prefix_placeholder') and entry.get('path_type') == 'hardlink':
                        expected = entry.get('sha256')
                    if item in data.get('links', {}) and item not in files:
                        evidence['present_links'].append(dict(path=item, **data['links'][item]))
                    elif not expected:
                        evidence['without_comparable_hash'] += 1
                    elif item not in files:
                        if '__pycache__' not in Path(item).parts and not item.endswith(('.pyc', '.pyo')):
                            evidence['missing_files'].append(item)
                    else:
                        evidence['checked_files'] += 1
                        if files[item] != expected:
                            evidence['content_mismatches'].append(dict(path=item, expected=expected, actual=files[item]))
            except (ValueError, KeyError, TypeError, OSError) as error:
                evidence['metadata_errors'].append(dict(path=name, error=str(error)))
        evidence['untracked_files'] = sorted(n for n in files if n not in tracked and not n.startswith('conda-meta/'))
        evidence['mtime_within_run'] = [dict(path=n, **v) for n, v in data['file_metadata'].items()
                                       if start <= v['mtime_ns'] / 1e9 <= end]
        results[prefix] = evidence
    return results


def pip_evidence(snapshot):
    """Compare installed RECORD hashes; never import packages or invoke pip."""
    results = {}
    for prefix, data in snapshot['prefixes'].items():
        result = dict(distributions=[], checked_files=0, missing_files=[], content_mismatches=[],
                      skipped_without_hash=0, skipped_bytecode=0, record_errors=[])
        for name, snapshot_hash in data['files'].items():
            if not name.endswith('.dist-info/RECORD'):
                continue
            try:
                raw = (Path(prefix) / name).read_bytes()
                if hashlib.sha256(raw).hexdigest() != snapshot_hash:
                    raise ValueError('RECORD changed during audit')
                result['distributions'].append(name.rsplit('/', 1)[0])
                base = name.rsplit('/', 2)[0]
                for row in csv.reader(io.StringIO(raw.decode('utf-8')), strict=True):
                    if len(row) != 3:
                        raise ValueError('RECORD must have three columns')
                    path = posixpath.normpath(posixpath.join(base, row[0]))
                    if path.startswith(('../', '/')) or path == '..' or '\\' in path:
                        raise ValueError('RECORD path escapes environment or has unsupported separators')
                    if '__pycache__' in Path(path).parts or path.endswith(('.pyc', '.pyo')):
                        result['skipped_bytecode'] += 1
                        continue
                    if not row[1]:
                        result['skipped_without_hash'] += 1
                        continue
                    algorithm, encoded = row[1].split('=', 1)
                    if algorithm != 'sha256':
                        raise ValueError('Unsupported RECORD hash algorithm: ' + algorithm)
                    expected = base64.b64decode(encoded + '=' * (-len(encoded) % 4), altchars=b'-_', validate=True)
                    if len(expected) != 32:
                        raise ValueError('Invalid RECORD SHA256 length')
                    if path not in data['files']:
                        result['missing_files'].append(dict(record=name, path=path))
                    else:
                        result['checked_files'] += 1
                        if data['files'][path] != expected.hex():
                            result['content_mismatches'].append(dict(record=name, path=path,
                                expected=expected.hex(), actual=data['files'][path]))
            except (OSError, ValueError, UnicodeError, csv.Error) as error:
                result['record_errors'].append(dict(record=name, error=str(error)))
        results[prefix] = result
    return results


def audit(args):
    from .run import require, save_json
    from .scan import now
    from .layout import artifact_root
    source = Path(args.source_run).resolve()
    receipt = source / 'run.json'
    original_hash = sha256(receipt)
    record = json.loads(receipt.read_text(encoding='utf-8'))
    data_root = artifact_root(source, record)
    require(record.get('status') in {'success', 'failed'} and record.get('finished_at'),
            'Audit requires a finished run, not an active run')
    tools = record['executables']
    require(tools and all(isinstance(p, str) and Path(p).is_absolute() for p in tools.values()),
            'Recorded executable paths must be absolute')
    out = Path(args.output).resolve()
    protected = [data_root, *(Path(p).parent.parent.resolve() for p in tools.values())]
    supplied = getattr(args, 'baseline_snapshot', None)
    expected_baseline = getattr(args, 'baseline_sha256', None)
    require(bool(supplied) == bool(expected_baseline), 'Provide both --baseline-snapshot and --baseline-sha256')
    comparison_baseline = None
    if supplied:
        path = Path(supplied).resolve()
        require(sha256(path) == expected_baseline, 'Supplied snapshot checksum mismatch')
        comparison_baseline = json.loads(path.read_text(encoding='utf-8'))
        require(comparison_baseline.get('format') == 1 and 'prefixes' in comparison_baseline
                and 'identity' in comparison_baseline, 'Invalid supplied snapshot')
        protected.append(path.parent)
    require(not out.exists() and all(not out.is_relative_to(p) and not p.is_relative_to(out) for p in protected),
            'Audit output must be new and separate from the source run and tool environments')
    out.mkdir(parents=True)
    report = dict(status='running', issues=[], started_at=now(), source_run=str(source),
                  source_run_sha256=original_hash, source_run_status=record['status'],
                  scope='Read-only evidence collection; no analysis, repair, activation or result adoption',
                  limitations=['Current snapshot is not the snapshot at the failed run end',
                               'mtime and installed-package comparisons are clues, not proof of changes during the run',
                               'Untracked files may belong to pip packages; they are not automatically invalid'])
    save_json(out / 'environment_audit.json', report)
    try:
        current = {}
        environment_identity(tools, snapshot=current)
        current['captured_at'] = now()
        save_json(out / 'environment_current.json', current)
        before = {'identity': record['dependency_identity']}
        baseline = source / 'environment_before.json'
        if baseline.exists():
            expected = record.get('outputs_sha256', {}).get(baseline.relative_to(data_root).as_posix())
            require(expected and sha256(baseline) == expected, 'Baseline snapshot hash missing or changed')
            before = json.loads(baseline.read_text(encoding='utf-8'))
            require(before['identity'] == record['dependency_identity'], 'Baseline identity contradicts run receipt')
        report['comparison_to_run_start'] = changes(before, current)
        report['package_evidence'] = package_evidence(current, record['started_at'], record['finished_at'])
        report['pip_evidence'] = pip_evidence(current)
        if comparison_baseline is not None:
            report['supplied_baseline'] = dict(path=str(Path(supplied).resolve()), sha256=expected_baseline,
                captured_at=comparison_baseline.get('captured_at'))
            report['comparison_to_supplied_snapshot'] = changes(comparison_baseline, current)
        repeated = {}
        environment_identity(tools, snapshot=repeated)
        repeated['captured_at'] = now()
        save_json(out / 'environment_recheck.json', repeated)
        report['stability_during_audit'] = changes(current, repeated)
        require(sha256(receipt) == original_hash, 'Source run receipt changed during audit')
        report.update(status='collected', finished_at=now())
    except (OSError, ValueError, KeyError, TypeError) as error:
        report.update(status='failed', finished_at=now())
        report['issues'].append(dict(severity='error', code='environment_audit_failed', message=str(error)))
    save_json(out / 'environment_audit.json', report)
    return report['status'] == 'collected', report
