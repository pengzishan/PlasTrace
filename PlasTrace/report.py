"""Self-contained, offline result overview; never infers biological truth."""
from collections import defaultdict
import base64
import csv
from html import escape
import json

from . import __version__


def esc(value):
    return escape('未提供' if value is None else str(value), quote=True)


def report_data(payload, matrix, sample_ids, validation, summary, config, sources, hashes):
    valid = bool(validation['valid'])
    groups = defaultdict(list)
    bins = {row['bin_id']: row for row in payload.get('bins', [])}
    for row in payload.get('clusters', []):
        groups[row['cluster_id']].append(row['bin_id'])
    clusters = []
    for number, key in enumerate(sorted(groups), 1):
        members = sorted(groups[key])
        owners = sorted({bins[b]['sample_id'] for b in members})
        clusters.append(dict(cluster_label=f'PC{number:03d}', cluster_id=key,
            bins=members, samples=owners, bin_count=len(members), sample_count=len(owners)))
    labels = {row['cluster_id']: row['cluster_label'] for row in clusters}
    memberships = {b:row['cluster_label'] for row in clusters for b in row['bins']}
    selected_bins = [{**bins[b], 'cluster_label':memberships[b]}
                     for b in sorted(memberships)]
    cells = [{'cluster_label':labels[row[0]], 'cluster_id':row[0], 'values':row[1:]}
             for row in matrix] if valid and summary['matrix_written'] else None
    notes = {row['sample_id']: row.get('reason') for row in payload.get('samples', [])}
    sample_overview = [{**row, **({'analysis_note': notes[row['sample_id']]} if notes.get(row['sample_id']) else {})}
                       for row in payload['sample_selection']]
    return dict(format=1, status='success' if valid else 'failed', software_version=__version__,
        presentation_note=config.get('report_note'),
        scope='Network/matrix summary of supplied candidate bins; not a biological accuracy report.',
        counts=dict(samples_included=len(sample_ids), samples_excluded=len(validation['excluded_samples']),
                    bins=summary['bins'], clusters=summary['clusters'], edges=summary['edges'],
                    shared_clusters=sum(c['sample_count'] > 1 for c in clusters) if valid else None),
        samples=sample_overview, clusters=clusters, bins=selected_bins,
        unresolved_candidates=payload.get('unresolved_candidates', []),
        edges=payload.get('edges', []), matrix=dict(samples=sample_ids, rows=cells),
        issues=validation['issues'], distance_origin=config['distance_origin'],
        lineage_verified=validation['distance_to_sequence_correspondence_verified'],
        parameters={k:config.get(k) for k in ('threshold','boundary','target','mash_parameters')},
        model_or_species_declarations=sorted({str(s['species']) for s in payload.get('samples', []) if s.get('species')}),
        databases=sorted({str(b['database_id']) for b in selected_bins if b.get('database_id')}),
        tools=sorted({(b.get('classifier_backend'), b.get('classifier_version'),
                      b.get('binner_backend'), b.get('binner_version')) for b in selected_bins}, key=str),
        source_files=[dict(role=k, path=str(sources[k]), sha256=hashes[k]) for k in sorted(sources)],
        limitations=['候选分箱不是已确认的完整质粒；共享簇不能单独证明传播。',
            '同簇由连通分量定义，任意两成员不一定都满足距离阈值。',
            '矩阵 0 仅表示有效分析/完整导入结果中未检出；排除样本没有矩阵列。',
            'PC 编号只用于当前队列；样本或簇成员变化可能导致重新编号。'])


def table(headers, rows, *, limit=500, classes='', html_columns=(), row_ids=()):
    rows = list(rows)
    notice = f'<p class="muted">显示前 {limit} / {len(rows)} 行；完整数据见 report.json 或下载表格。</p>' if len(rows) > limit else ''
    head = ''.join(f'<th scope="col">{esc(h)}</th>' for h in headers)
    body = ''.join(('<tr id="'+esc(row_ids[i])+'">' if row_ids and row_ids[i] else '<tr>')
        +''.join(f'<td>{c if j in html_columns else esc(c)}</td>' for j,c in enumerate(row))+'</tr>'
        for i,row in enumerate(rows[:limit]))
    if not rows:
        body = f'<tr><td colspan="{len(headers)}" class="muted">没有可显示的记录。</td></tr>'
    return notice+f'<div class="scroll"><table class="{classes}"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def result_files(folder, data):
    """Embed exact published bytes for offline saving and a bounded table preview."""
    names = [('report.json','完整报告数据')]
    if data['status'] == 'success':
        names += [('cluster_labels.tsv','簇编号映射'), ('clusters.tsv','簇成员表'),
                  ('edges.tsv','原始网络边表')]
        if data['matrix']['rows'] is not None:
            names += [('cluster_isolate_readable.tsv','易读矩阵'),
                      ('cluster_isolate_bin_derived.tsv','原始矩阵')]
        if data.get('unresolved_candidates'):
            names.append(('unbinned_fragments.tsv', '未分箱片段明细'))
    files = []
    for name, label in names:
        path = folder/name
        if not path.is_file():
            continue
        raw = path.read_bytes()
        item = dict(name=name, label=label, content=base64.b64encode(raw).decode('ascii'),
                    media_type='application/json' if name.endswith('.json') else 'text/tab-separated-values')
        if name.endswith('.tsv'):
            with path.open(encoding='utf-8-sig', newline='') as handle:
                rows = csv.reader(handle, delimiter='\t')
                header = next(rows)
                preview, count = [], 0
                for row in rows:
                    count += 1
                    if count <= 100:
                        preview.append(row[:40])
            item.update(headers=header[:40], rows=preview, row_count=count, column_count=len(header))
        files.append(item)
    return files


STYLE = '''
:root{font-family:Segoe UI,Microsoft YaHei,Arial,sans-serif;color:#243a50;background:#edf2f7;line-height:1.65}
*{box-sizing:border-box}body{margin:0}main{max-width:1180px;margin:auto;padding:30px 24px 60px}
header{background:#123c50;color:white;padding:32px;border-radius:16px}h1{font-size:29px;line-height:1.3;margin:8px 0}
h2{font-size:21px;margin:0 0 16px}h3{font-size:16px}.eyebrow{letter-spacing:2px;font-size:12px;color:#99d9d2}
header p{margin:8px 0;color:#d3e4ec}.badge{display:inline-block;padding:3px 12px;background:#dff5ed;color:#17634d;border-radius:20px;font-size:13px}
.bad{background:#fde6e5;color:#9e302c}.cards{display:grid;grid-template-columns:repeat(6,minmax(0,1fr));gap:12px;margin:20px 0}
.card{background:white;border:1px solid #dce5ee;border-radius:12px;padding:16px}.card b{display:block;font-size:28px}.card span{font-size:13px;color:#536c80}
section{background:white;border:1px solid #dce5ee;border-radius:14px;padding:24px;margin:18px 0}
nav{display:flex;gap:16px;flex-wrap:wrap;margin-top:16px}a{color:#087d7b;text-underline-offset:3px}header a{color:#bdebe7}
.muted{color:#5b7082;font-size:13px}.notice{border-left:4px solid #dfae42;background:#fff9e9;padding:12px 16px}
.scroll{overflow:auto;max-height:560px}table{border-collapse:collapse;width:100%;font-size:13px;text-align:left}
td,th{padding:10px 12px;border-bottom:1px solid #e4ebf2;vertical-align:top;overflow-wrap:anywhere}
th{background:#f2f6fa;position:sticky;top:0;z-index:1;white-space:nowrap}tbody tr:hover{background:#f7fafc}
.matrix td{min-width:110px;text-align:center}.matrix td:first-child{text-align:left;font-weight:600}
.matrix td.present{background:#d8f0e9;color:#125d4a}
input{padding:9px 12px;border:1px solid #afc0d0;border-radius:6px;width:min(100%,380px);font:inherit;margin:5px 0 14px}
details{margin:12px 0}summary{cursor:pointer}code{font-size:12px;overflow-wrap:anywhere}
button{font:inherit;cursor:pointer;border:1px solid #b7cbd4;border-radius:6px;padding:6px 12px;background:white;color:#126c70}
button:hover{background:#e9f5f3}button:focus-visible{outline:3px solid #299792;outline-offset:2px}
.file-actions{display:flex;gap:8px;flex-wrap:wrap}.file-name{display:block;color:#5b7082;font-size:12px}
section[id],tr[id]{scroll-margin-top:18px}
tr:target{background:#e9f5f3}
dialog{width:min(1000px,94vw);max-height:88vh;overflow:auto;border:1px solid #b7cbd4;border-radius:14px;padding:24px;color:#243a50}
dialog::backdrop{background:#102c4088}.preview-heading{display:flex;align-items:center;justify-content:space-between;gap:16px}
dialog h2{margin:0;overflow-wrap:anywhere}dialog pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px}
@media(max-width:760px){main{padding:14px}header,section{padding:18px}.cards{grid-template-columns:repeat(3,1fr)}h1{font-size:24px}}
@media print{body{background:white}main{padding:0;max-width:none}section{break-inside:avoid}.scroll{max-height:none;overflow:visible}input,nav,button,dialog{display:none}}
'''

SCRIPT = '''
document.querySelectorAll('input[data-table]').forEach(input=>{
  input.addEventListener('input',()=>{
    const query=input.value.toLocaleLowerCase().trim();
    const section=document.getElementById(input.dataset.table);
    let count=0;
    section.querySelectorAll('tbody tr').forEach(row=>{
      row.hidden=!row.textContent.toLocaleLowerCase().includes(query);
      if(!row.hidden)count++;
    });
    section.querySelector('.search-count').textContent='当前显示 '+count+' 行';
  });
});
document.querySelectorAll('.matrix tbody td:not(:first-child)').forEach(cell=>{
  if(cell.textContent==='1')cell.classList.add('present');
});
const reportFiles=JSON.parse(document.getElementById('result-files').textContent);
const dialog=document.getElementById('file-preview');
const previewBody=document.getElementById('preview-body');
function fileBytes(file){return Uint8Array.from(atob(file.content),c=>c.charCodeAt(0));}
document.querySelectorAll('button[data-preview]').forEach(button=>{
  button.addEventListener('click',()=>{
    const file=reportFiles[Number(button.dataset.preview)];
    document.getElementById('preview-title').textContent=file.label;
    previewBody.replaceChildren();
    const note=document.createElement('p');
    note.className='muted';
    if(file.headers){
      note.textContent=file.name+' · '+file.row_count+' 行 / '+file.column_count+' 列。'
        +((file.row_count>100||file.column_count>40)?'预览最多显示前 100 行 / 40 列；保存文件包含完整内容。':'');
      previewBody.append(note);
      const wrapper=document.createElement('div');wrapper.className='scroll';
      const table=document.createElement('table');
      const head=table.createTHead().insertRow();
      file.headers.forEach(value=>{const cell=document.createElement('th');cell.scope='col';cell.textContent=value;head.append(cell);});
      const body=table.createTBody();
      file.rows.forEach(values=>{const row=body.insertRow();values.forEach(value=>{row.insertCell().textContent=value;});});
      wrapper.append(table);previewBody.append(wrapper);
    }else{
      const text=new TextDecoder().decode(fileBytes(file));
      note.textContent=file.name+(text.length>20000?' · 预览前 20,000 个字符；保存文件包含完整内容。':'');
      const pre=document.createElement('pre');pre.textContent=text.slice(0,20000);
      previewBody.append(note,pre);
    }
    document.getElementById('preview-save').dataset.save=button.dataset.preview;
    dialog.showModal();
  });
});
document.getElementById('preview-close').addEventListener('click',()=>dialog.close());
document.addEventListener('click',event=>{
  const button=event.target.closest('button[data-save]');
  if(!button)return;
  const file=reportFiles[Number(button.dataset.save)];
  const url=URL.createObjectURL(new Blob([fileBytes(file)],{type:file.media_type+';charset=utf-8'}));
  const link=document.createElement('a');link.href=url;link.download=file.name;
  document.body.append(link);link.click();link.remove();
  setTimeout(()=>URL.revokeObjectURL(url),1000);
  document.getElementById('file-save-status').textContent='已发起保存 '+file.name+'，请查看浏览器下载记录。';
});
'''


def sample_note(sample):
    note = sample.get('analysis_note') or sample.get('reason')
    if not note:
        return '—'
    labels = {
        'incomplete_import': '外部候选尚未提交齐全',
        'sample_failed': '样本分析失败，详见运行日志',
        'sample_not_analyzed': '样本尚未分析',
        'sample_excluded': '样本已排除',
        'upstream_failed': '上游阶段失败，详见运行日志',
        '本次分类未检出可供分箱的候选，已跳过分箱；不代表真实无质粒。':
            '本次分类未检出可供分箱的候选，已跳过分箱。',
    }
    note = labels.get(note, note).removesuffix('矩阵0仅表示未恢复出该簇候选，不代表真实无质粒。')
    # Older reports can retain the summary without claiming an on-page detail
    # table when their structured fragment records were not supplied.
    return note.replace('未重建的质粒相关候选；未分箱及原生结果未报告的片段已单独记录。',
                        '质粒相关片段未纳入候选分箱。')


def fragment_classification(value):
    return {'plasmid': '质粒相关', 'uncertain': '待定', 'unclassified': '未分类'}.get(value, value)


def fragment_disposition(value):
    return {'Unbinned': '未分箱（Unbinned）',
            'Repeat_like': '重复相关片段（Repeat_like）',
            'below_binner_threshold': '未达到分箱阈值',
            'native_chromosome_repeat': '原生工具归为染色体相关重复片段',
            'native_repeat_unassigned': '原生重复片段，未获最终分配',
            'not_reported_by_native_no_walk_output': '原生分箱结果表未列出'}.get(value, value)


def fragment_records(sample_audits, sample_ids):
    records = []
    fields = ('node_id', 'contig_name', 'length_bp', 'raw_classification', 'native_disposition')
    for sample in sorted(set(sample_ids)):
        for row in sample_audits.get(sample, {}).get('unresolved_candidates', []):
            records.append(dict(sample_id=sample, **{k: row[k] for k in fields}))
    return records


def write_fragment_table(folder, records):
    if not records:
        return
    with (folder/'unbinned_fragments.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['样本', '片段节点', '片段名称', '长度 / bp', '分类结果', '分箱结果'])
        for row in records:
            writer.writerow([row['sample_id'], row['node_id'], row['contig_name'], row['length_bp'],
                             fragment_classification(row['raw_classification']),
                             fragment_disposition(row['native_disposition'])])


def render_html(data, files=()):
    good = data['status'] == 'success'
    badge = '结果已生成' if good else '分析未通过'
    if good and data['counts']['samples_excluded']:
        badge = '部分样本结果 · 有排除样本'
    if good and data['matrix']['rows'] is None:
        badge = '聚类结果 · 未生成矩阵'
    origin = {'mash':'Mash 计算', 'synthetic':'人工模拟距离', 'external_unverified':'外部提供的距离'}.get(data['distance_origin'], data['distance_origin'])
    if good and data['distance_origin'] == 'mash' and data['counts']['bins'] == 0:
        origin = '空候选队列（未执行 Mash 比较）'
    cards = [('samples_included','纳入样本'),('samples_excluded','排除样本'),('bins','候选分箱'),
             ('clusters','候选簇'),('shared_clusters','跨样本共享簇'),('edges','网络连接边')]
    counters = ''.join(f'<div class="card"><b>{esc(data["counts"][key]) if data["counts"][key] is not None else "—"}</b><span>{label}</span></div>' for key,label in cards)
    intro = f'<header><div class="eyebrow">PlasTrace · RESULT OVERVIEW</div><h1>候选质粒分析报告</h1><span class="badge {"" if good else "bad"}">{badge}</span><p>汇总各样本的候选质粒分箱、相似性聚类及菌株分布。</p><nav><a href="#samples">样本</a><a href="#matrix">矩阵</a><a href="#clusters">簇与候选</a><a href="#provenance">分析信息与结果文件</a></nav></header>'
    fragments = data.get('unresolved_candidates', [])
    by_sample = defaultdict(list)
    for fragment in fragments:
        by_sample[fragment['sample_id']].append(fragment)
    targets = {sample: f'unbinned-sample-{i}' for i, sample in enumerate(sorted(by_sample), 1)}
    if data.get('presentation_note'):
        intro += '<p class="muted">'+esc(data['presentation_note'])+'</p>'
    notes = ('<section class="notice" id="reading-notes" aria-label="结果阅读说明">'
        '<div>矩阵中的 0 表示：本次有效分析或完整导入的结果中，该样本未检出属于该簇的候选；矩阵仅列出本次纳入的样本。</div>'
        '<div>PC 编号用于当前队列；样本或簇成员变化时可能重新编号。可在“<a href="#clusters">簇与样本归属</a>”中查看各簇的候选数、样本数及归属。</div></section>')
    if data['issues']:
        notes += '<section><h2>需要处理的问题</h2><ul>'+''.join(f'<li>{esc(i.get("message",i.get("code")))}</li>' for i in data['issues'])+'</ul></section>'
    rows = []
    status_labels = {'success':'分箱完成', 'success_zero_bins':'零可纳入分箱（见说明）',
                     'imported':'已导入', 'failed':'失败', 'not_analyzed':'未分析', 'excluded':'已排除'}
    for sample in data['samples']:
        unresolved = by_sample.get(sample['sample_id'], [])
        note = sample_note(sample)
        if unresolved and sample['included']:
            kind = '质粒相关片段' if all(r['raw_classification'] == 'plasmid' for r in unresolved) else '相关候选片段'
            note = (f'分类检出 {len(unresolved)} 个{kind}，本次未形成候选分箱。' if sample['bin_count'] == 0
                    else f'另有 {len(unresolved)} 个{kind}未纳入候选分箱。')
        note = esc(note)
        rows.append([sample['sample_id'],status_labels.get(sample['input_status'],sample['input_status']),
                     '纳入' if sample['included'] else '排除',sample['bin_count'],note])
    samples = '<section id="samples"><h2>样本状态</h2><p class="muted">查看每个样本的分箱状态、纳入情况和候选数量。</p>'+table(['样本','输入状态','本次范围','候选数','说明'],rows,html_columns={4})+'</section>'
    fragment_section = ''
    if fragments:
        fragment_rows, row_ids, seen = [], [], set()
        for row in fragments:
            sample = row['sample_id']
            row_ids.append(targets[sample] if sample not in seen else None)
            seen.add(sample)
            fragment_rows.append([sample, row['node_id'], row['length_bp'],
                                  fragment_classification(row['raw_classification']),
                                  fragment_disposition(row['native_disposition'])])
        fragment_section = ('<section id="unbinned"><h2>未分箱片段</h2>'
            '<p class="muted">以下片段在本次分类中被检出，未纳入候选分箱。片段数按组装片段计数。</p>'
            +table(['样本','片段节点','长度 / bp','分类结果','分箱结果'],fragment_rows,row_ids=row_ids)
            +'<p class="muted">可在下方“结果文件”中预览或保存“未分箱片段明细”，完整记录同时保存在 report.json 中。</p></section>')
    m = data['matrix']
    if m['rows'] is None:
        matrix = '<p class="muted">本次没有发布矩阵；请查看目标设置或错误信息。</p>'
    else:
        notice = '<p class="notice">仅展示前 40 个样本列；完整列见下载矩阵。</p>' if len(m['samples']) > 40 else ''
        matrix = notice+table(['候选簇',*m['samples'][:40]],
            [[r['cluster_label'],*r['values'][:40]] for r in m['rows']],limit=200,classes='matrix')
        if not m['rows']:
            matrix += '<p class="muted">有效队列中没有候选簇，矩阵仅有样本表头。</p>'
    matrix = '<section id="matrix"><h2>候选簇 × 样本</h2><p class="muted">1：该样本有候选属于此簇；0：有效结果中未检出。</p>'+matrix+'</section>'
    cluster_table = table(['显示编号','候选数','样本数','样本归属','原始簇 ID'],
        [[c['cluster_label'],c['bin_count'],c['sample_count'],', '.join(c['samples']),c['cluster_id']] for c in data['clusters']])
    clusters = '<section id="clusters"><h2>簇与样本归属</h2><p class="muted">按 Mash 距离阈值连边，以连通分量划分候选簇。</p><label>筛选簇或样本 <input data-table="clusters" placeholder="输入 PC 编号或样本名"></label><p class="muted search-count" aria-live="polite"></p>'+cluster_table+'</section>'
    bin_table = table(['显示编号','样本','候选 ID','长度 / bp','片段数'],
        [[b['cluster_label'],b['sample_id'],b['bin_id'],b['length_bp'],b['contig_count']] for b in data['bins']],limit=1000)
    bins = '<section id="bins"><h2>候选明细</h2><label>筛选候选 <input data-table="bins" placeholder="输入候选 ID 或样本名"></label><p class="muted search-count" aria-live="polite"></p>'+bin_table+'</section>'
    file_rows = ''.join('<tr><td>'+esc(file['label'])+'<span class="file-name">'+esc(file['name'])+'</span></td>'
        +f'<td><div class="file-actions"><button type="button" data-preview="{i}">预览</button>'
        +f'<button type="button" data-save="{i}">保存副本</button></div></td></tr>' for i,file in enumerate(files))
    file_panel = ('<div id="files"><h3>结果文件</h3>'
        '<p class="muted">查看完整报告数据、簇编号对照及结果表，支持预览和保存副本。</p>'
        '<div class="scroll"><table><thead><tr><th>文件</th><th>操作</th></tr></thead><tbody>'+file_rows+'</tbody></table></div>'
        '<p id="file-save-status" class="muted" aria-live="polite"></p></div>') if files else ''
    boundary = '≤' if data['parameters']['boundary'] == 'le' else '<'
    mash = data['parameters'].get('mash_parameters')
    mash_text = ('；'.join(f'{label}：{mash.get(key) if mash.get(key) is not None else "未提供"}'
                 for key,label in [('version','版本'),('k','k'),('sketch_size','Sketch 大小'),('threads','线程')])
                 if mash else '未提供')
    tool_text = '；'.join(f'分类：{c or "未提供"} {cv or ""} / 分箱：{b or "未提供"} {bv or ""}'
                         for c,cv,b,bv in data['tools']) or '未提供'
    parameter_rows = [['报告程序版本',data['software_version']],['距离来源',origin],
        ['距离与候选来源核验','通过' if data['lineage_verified'] else '未认证'],
        ['连接阈值',f"Mash {boundary} {data['parameters']['threshold']}"],
        ['模型/物种声明（输入表）',', '.join(data['model_or_species_declarations']) or '未提供'],
        ['Mash 参数',mash_text],
        ['分类/分箱工具（输入表）',tool_text],
        ['数据库标识',', '.join(data['databases']) or '未提供']]
    provenance = '<section id="provenance"><h2>分析信息与结果文件</h2>'+table(['项目','记录'],parameter_rows)+file_panel
    provenance += '<details><summary>输入文件与 SHA256</summary>'+table(['角色','路径','SHA256'],[[s['role'],s['path'],s['sha256']] for s in data['source_files']])+'</details><p class="muted">本报告支持离线查看。</p></section>'
    dialog = '<dialog id="file-preview" aria-labelledby="preview-title"><div class="preview-heading"><h2 id="preview-title">文件预览</h2><button type="button" id="preview-close">关闭</button></div><div id="preview-body"></div><button type="button" id="preview-save">保存完整文件</button></dialog>'
    embedded = json.dumps(files,ensure_ascii=False,separators=(',',':')).replace('<','\\u003c')
    return '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>PlasTrace · 候选质粒分析报告</title><style>'+STYLE+'</style></head><body><main>'+intro+'<div class="cards">'+counters+'</div>'+notes+samples+fragment_section+matrix+clusters+bins+provenance+'</main>'+dialog+'<script type="application/json" id="result-files">'+embedded+'</script><script>'+SCRIPT+'</script></body></html>'


def write_report(folder, payload, matrix, sample_ids, validation, summary, config, sources, hashes, *, sample_audits=None):
    data = report_data(payload, matrix, sample_ids, validation, summary, config, sources, hashes)
    if sample_audits is not None:
        data['unresolved_candidates'] = fragment_records(sample_audits, [r['sample_id'] for r in data['samples']])
    write_fragment_table(folder, data['unresolved_candidates'])
    (folder/'report.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    (folder/'report.html').write_text(render_html(data,result_files(folder,data)),encoding='utf-8')
