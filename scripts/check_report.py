"""Render and check a new report from verified existing results; no native tools."""
import argparse
import base64
import csv
import json
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PlasTrace.contracts import read_table, sha256
from PlasTrace.network import matrix_rows, write_cluster_labels
from PlasTrace.report import result_files, write_report, fragment_records


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verified_stage(folder):
    receipt = folder/'stage.json'
    record = json.loads(receipt.read_text(encoding='utf-8'))
    require(record.get('status') == 'success' and record.get('exit_code') == 0,
            'Source stage did not succeed: '+str(folder))
    hashes = {receipt:sha256(receipt)}
    require(record.get('outputs_sha256'), 'Missing source output hashes')
    for name, expected in record['outputs_sha256'].items():
        path = (folder/name).resolve()
        require(path.is_relative_to(folder) and path != folder, 'Unsafe source product: '+name)
        require(sha256(path) == expected, 'Changed source product: '+name)
        hashes[path] = expected
    return record, hashes


def check(source, output):
    source, output = Path(source).resolve(), Path(output).resolve()
    code = Path(__file__).resolve().parents[1]
    require(not output.exists(), 'Use a new output directory')
    for protected in (source, code):
        require(not output.is_relative_to(protected) and not protected.is_relative_to(output),
                'Keep output separate from source results and release')
    folder = source/'network'
    stage, guards = verified_stage(folder)
    require(stage.get('stage') == 'network', 'Not a network receipt')
    required = {'validation.json','summary.json','resolved_config.json',
                'samples.tsv','bins.tsv','clusters.tsv','edges.tsv','sample_selection.tsv',
                'stage_status.tsv','cluster_isolate_bin_derived.tsv'}
    require(required <= set(stage['outputs_sha256']), 'Source receipt omits report inputs')
    validation = json.loads((folder/'validation.json').read_text(encoding='utf-8'))
    summary = json.loads((folder/'summary.json').read_text(encoding='utf-8'))
    config = json.loads((folder/'resolved_config.json').read_text(encoding='utf-8'))
    require(validation.get('valid') is True and summary.get('matrix_written') is True,
            'This acceptance requires a successful existing matrix')
    payload = {name:read_table(folder/(name+'.tsv'),name)
               for name in ('samples','bins','clusters','edges','sample_selection','stage_status')}
    if 'report.json' in stage['outputs_sha256']:
        payload['unresolved_candidates'] = json.loads((folder/'report.json').read_text(encoding='utf-8')).get('unresolved_candidates', [])
    if not payload.get('unresolved_candidates'):
        # Accepted older reports have only a summary; recover the structured
        # details from their verified binning products without rerunning tools.
        audits = {}
        for row in payload['sample_selection']:
            sample = row['sample_id']
            binning = source/'binning'/sample
            audit_path = binning/'binning_audit.json'
            if not audit_path.is_file():
                continue
            bin_stage, bin_guards = verified_stage(binning)
            require(bin_stage.get('sample_id') == sample and bin_stage.get('stage') == 'bin',
                    'Mismatched binning receipt: '+sample)
            require('binning_audit.json' in bin_stage['outputs_sha256'], 'Unrecorded binning audit: '+sample)
            guards.update(bin_guards)
            audits[sample] = json.loads(audit_path.read_text(encoding='utf-8'))
        payload['unresolved_candidates'] = fragment_records(audits, [r['sample_id'] for r in payload['sample_selection']])
    canonical = folder/'cluster_isolate_bin_derived.tsv'
    with canonical.open(encoding='utf-8',newline='') as handle:
        rows = list(csv.reader(handle,delimiter='\t'))
    require(rows and rows[0][0] == 'cluster_id', 'Invalid matrix header')
    samples = [r['sample_id'] for r in payload['sample_selection'] if r['included']]
    require(rows[0][1:] == samples, 'Matrix sample selection mismatch')
    matrix = [[r[0],*(int(v) for v in r[1:])] for r in rows[1:]]
    require(matrix == matrix_rows(payload['clusters'],payload['bins'],samples),
            'Matrix differs from cluster membership')
    require(summary['bins'] == len(payload['clusters'])
            and summary['clusters'] == len(matrix) and summary['edges'] == len(payload['edges']),
            'Summary counts differ from source tables')
    mash_receipt = source/'mash/stage.json'
    if config.get('distance_origin') == 'mash':
        mash, hashes = verified_stage(mash_receipt.parent)
        require(mash.get('stage') == 'mash', 'Not a Mash receipt')
        guards.update(hashes)
        settings = mash['effective_config']
        config['mash_parameters'] = {k:settings.get(k) for k in ('k','sketch_size','threads')}
        config['mash_parameters']['version'] = mash.get('tool_version')
    controls = stage['control_files']
    sources = {r['role']:r['path'] for r in controls}
    fingerprints = {r['role']:r['sha256'] for r in controls}
    config['report_note'] = '本报告由已完成且通过文件摘要核验的结果生成；未重新运行生物分析。'
    output.mkdir(parents=True,exist_ok=False)
    for name in ('clusters.tsv','edges.tsv','cluster_isolate_bin_derived.tsv'):
        shutil.copyfile(folder/name,output/name)
        require(sha256(output/name) == sha256(folder/name), 'Result copy mismatch: '+name)
    write_cluster_labels(output,payload['clusters'],payload['bins'],samples,matrix)
    write_report(output,payload,matrix,samples,validation,summary,config,sources,fingerprints)
    files = result_files(output,json.loads((output/'report.json').read_text(encoding='utf-8')))
    require(len(files) == (7 if payload.get('unresolved_candidates') else 6), 'Missing report files')
    for item in files:
        require(base64.b64decode(item['content']) == (output/item['name']).read_bytes(),
                'Embedded save differs from original: '+item['name'])
    page = (output/'report.html').read_text(encoding='utf-8')
    require('id="network"' not in page and 'data-preview=' in page and 'data-save=' in page,
            'Report interface does not match the accepted design')
    for path, expected in guards.items():
        require(sha256(path) == expected, 'Source changed while rendering: '+str(path))
    record = dict(status='passed',check_kind='verified_existing_results_report',
        scope='Read-only source receipt verification and display conversion; not biological reanalysis.',
        source=str(source),native_commands_executed=[],source_files_unchanged=len(guards),
        matrix_sha256=sha256(canonical),samples=samples,bins=summary['bins'],
        clusters=len(matrix),edges=summary['edges'],file_count=len(files),
        outputs_sha256={p.name:sha256(p) for p in sorted(output.iterdir()) if p.is_file()})
    (output/'report_check.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True,help='Existing successful run containing network/ and mash/')
    parser.add_argument('--output',required=True,help='New report directory, separate from run and release')
    args = parser.parse_args(argv)
    try:
        record = check(args.input,args.output)
    except (OSError,ValueError,KeyError,TypeError) as error:
        parser.exit(2,str(error)+'\n')
    print(json.dumps(record,ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
