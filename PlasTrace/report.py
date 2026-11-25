"""Self-contained, offline result overview; never infers biological truth."""
from collections import defaultdict
import base64
import csv
from html import escape
from io import StringIO
import json
import re


def esc(value):
    return escape('Not provided' if value is None else str(value), quote=True)


def report_data(payload, matrix, sample_ids, validation, summary, config, sources, hashes):
    from . import __version__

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
        limitations=['Candidate bins are predictions. Shared clusters alone provide insufficient evidence of transmission.',
            'Clusters are connected components. The distance threshold applies to edges between members.',
            'A matrix value of 0 indicates that no cluster member was detected in the valid analysis or complete import. Columns cover included samples.',
            'PC labels are specific to the current cohort and may change with sample selection or cluster membership.'])


def table(headers, rows, *, limit=500, classes='', html_columns=(), row_ids=()):
    rows = list(rows)
    notice = f'<p class="muted">Showing {limit} of {len(rows)} rows. See report.json or download the full table.</p>' if len(rows) > limit else ''
    head = ''.join(f'<th scope="col">{esc(h)}</th>' for h in headers)
    body = ''.join(('<tr id="'+esc(row_ids[i])+'">' if row_ids and row_ids[i] else '<tr>')
        +''.join(f'<td>{c if j in html_columns else esc(c)}</td>' for j,c in enumerate(row))+'</tr>'
        for i,row in enumerate(rows[:limit]))
    if not rows:
        body = f'<tr><td colspan="{len(headers)}" class="muted">No records to display.</td></tr>'
    return notice+f'<div class="scroll"><table class="{classes}"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def result_files(folder, data):
    """Embed exact published bytes for offline saving and a bounded table preview."""
    names = [('report.json','Complete report data')]
    if data['status'] == 'success':
        names += [('cluster_labels.tsv','Cluster label mapping'), ('clusters.tsv','Cluster membership'),
                  ('edges.tsv','Network edges')]
        if data['matrix']['rows'] is not None:
            names += [('cluster_isolate_readable.tsv','Matrix using display labels'),
                      ('cluster_isolate_bin_derived.tsv','Matrix using original cluster IDs')]
        if data.get('unresolved_candidates'):
            names.append(('unbinned_fragments.tsv', 'Unbinned contig details'))
    files = []
    for name, label in names:
        path = folder/name
        if not path.is_file():
            continue
        raw = path.read_bytes()
        item = dict(name=name, label=label, content=base64.b64encode(raw).decode('ascii'),
                    media_type='application/json' if name.endswith('.json') else 'text/tab-separated-values')
        if name.endswith('.tsv'):
            with StringIO(raw.decode('utf-8-sig'), newline='') as handle:
                rows = csv.reader(handle, delimiter='\t')
                header = next(rows)
                preview, count = [], 0
                for row in rows:
                    count += 1
                    if count <= 100:
                        preview.append(row[:40])
            item.update(headers=header[:40], rows=preview, row_count=count, column_count=len(header))
            if name == 'unbinned_fragments.tsv':
                item['headers'] = [ENGLISH_FRAGMENTS.get(value, value) for value in item['headers']]
                item['rows'] = [row[:4] + [ENGLISH_FRAGMENTS.get(value, value) for value in row[4:]]
                                for row in preview]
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
    section.querySelector('.search-count').textContent='Rows shown: '+count;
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
      note.textContent=file.name+' · '+file.row_count+' rows / '+file.column_count+' columns.'
        +((file.row_count>100||file.column_count>40)?' The preview shows up to 100 rows and 40 columns. The saved file contains all data.':'');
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
      note.textContent=file.name+(text.length>20000?' · Showing the first 20,000 characters. The saved file contains all data.':'');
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
  document.getElementById('file-save-status').textContent='Saving '+file.name+'. Check your browser downloads.';
});
'''


def sample_note(sample):
    note = sample.get('analysis_note') or sample.get('reason')
    if not note:
        return '—'
    labels = {
        'incomplete_import': 'The candidate import is incomplete.',
        'sample_failed': 'Sample analysis failed. See the run log.',
        'sample_not_analyzed': 'Sample analysis is pending.',
        'sample_excluded': 'The sample was excluded.',
        'upstream_failed': 'An upstream stage failed. See the run log.',
        '本次分类未检出可供分箱的候选，已跳过分箱；不代表真实无质粒。':
            'Classification found no candidates for binning. The binning step was skipped.',
    }
    if note in labels:
        return labels[note]
    patterns = (
        (r'分类检出(\d+)个质粒相关片段，但无合格的随机游走初始节点.*',
         'Classification found {} plasmid-associated contigs. Binning found no eligible walk seed.'),
        (r'存在(\d+)个未重建的质粒相关候选.*',
         '{} plasmid-associated contigs were left outside the candidate bins.'),
        (r'存在(\d+)个未纳入候选分箱的分类候选.*',
         '{} contigs identified during classification were left outside the candidate bins.'),
    )
    for pattern, message in patterns:
        match = re.fullmatch(pattern, note)
        if match:
            return message.format(match[1])
    return note


def fragment_classification(value):
    return {'plasmid': 'Plasmid-associated', 'uncertain': 'Uncertain', 'unclassified': 'Unclassified'}.get(value, value)


def fragment_disposition(value):
    return {'Unbinned': 'Unbinned',
            'Repeat_like': 'Repeat-like contig',
            'below_binner_threshold': 'Below the binning threshold',
            'native_chromosome_repeat': 'Chromosome-associated repeat according to the binner',
            'native_repeat_unassigned': 'Repeat left unassigned by the binner',
            'not_reported_by_native_no_walk_output': 'Absent from the binner output table'}.get(value, value)


ENGLISH_FRAGMENTS = {
    '样本': 'Sample', '片段节点': 'Node ID', '片段名称': 'Contig name',
    '长度 / bp': 'Length (bp)', '分类结果': 'Classification', '分箱结果': 'Binning disposition',
    '质粒相关': 'Plasmid-associated', '待定': 'Uncertain', '未分类': 'Unclassified',
    '未分箱（Unbinned）': 'Unbinned', '重复相关片段（Repeat_like）': 'Repeat-like contig',
    '未达到分箱阈值': 'Below the binning threshold',
    '原生工具归为染色体相关重复片段': 'Chromosome-associated repeat according to the binner',
    '原生重复片段，未获最终分配': 'Repeat left unassigned by the binner',
    '原生分箱结果表未列出': 'Absent from the binner output table',
}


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
        writer.writerow(['Sample', 'Node ID', 'Contig name', 'Length (bp)', 'Classification', 'Binning disposition'])
        for row in records:
            writer.writerow([row['sample_id'], row['node_id'], row['contig_name'], row['length_bp'],
                             fragment_classification(row['raw_classification']),
                             fragment_disposition(row['native_disposition'])])


def render_html(data, files=()):
    good = data['status'] == 'success'
    badge = 'Results available' if good else 'Analysis failed'
    if good and data['counts']['samples_excluded']:
        badge = 'Partial results · Some samples excluded'
    if good and data['matrix']['rows'] is None:
        badge = 'Clustering results · Matrix unavailable'
    origin = {'mash':'Computed with Mash', 'synthetic':'Simulated distances', 'external_unverified':'Externally supplied distances'}.get(data['distance_origin'], data['distance_origin'])
    if good and data['distance_origin'] == 'mash' and data['counts']['bins'] == 0:
        origin = 'No candidate bins available for Mash comparison'
    cards = [('samples_included','Samples included'),('samples_excluded','Samples excluded'),('bins','Candidate bins'),
             ('clusters','Candidate clusters'),('shared_clusters','Clusters shared across samples'),('edges','Network edges')]
    counters = ''.join(f'<div class="card"><b>{esc(data["counts"][key]) if data["counts"][key] is not None else "—"}</b><span>{label}</span></div>' for key,label in cards)
    intro = f'<header><div class="eyebrow">PlasTrace · RESULT OVERVIEW</div><h1>Candidate plasmid analysis report</h1><span class="badge {"" if good else "bad"}">{badge}</span><p>Candidate plasmid bins, similarity clusters, and their distribution across samples.</p><nav><a href="#samples">Sample</a><a href="#matrix">Matrix</a><a href="#clusters">Clusters and bins</a><a href="#provenance">Analysis details and result files</a></nav></header>'
    fragments = data.get('unresolved_candidates', [])
    by_sample = defaultdict(list)
    for fragment in fragments:
        by_sample[fragment['sample_id']].append(fragment)
    targets = {sample: f'unbinned-sample-{i}' for i, sample in enumerate(sorted(by_sample), 1)}
    if data.get('presentation_note'):
        intro += '<p class="muted">'+esc(data['presentation_note'])+'</p>'
    notes = ('<section class="notice" id="reading-notes" aria-label="Reading the results">'
        '<div>A matrix value of 0 means the valid analysis or complete import yielded no candidate in that cluster for the sample. Columns cover included samples.</div>'
        '<div>PC labels are specific to this cohort and may change with sample selection or cluster membership. See <a href="#clusters">Clusters and sample membership</a> for the counts and membership of each cluster.</div></section>')
    if data['issues']:
        notes += '<section><h2>Issues to address</h2><ul>'+''.join(f'<li>{esc(i.get("message",i.get("code")))}</li>' for i in data['issues'])+'</ul></section>'
    rows = []
    status_labels = {'success':'Binning completed', 'success_zero_bins':'No eligible bins',
                     'imported':'Imported', 'failed':'Failed', 'not_analyzed':'Not analyzed', 'excluded':'Excluded'}
    for sample in data['samples']:
        unresolved = by_sample.get(sample['sample_id'], [])
        note = sample_note(sample)
        if unresolved and sample['included']:
            kind = 'plasmid-associated contigs' if all(r['raw_classification'] == 'plasmid' for r in unresolved) else 'candidate contigs'
            note = (f'Classification identified {len(unresolved)} {kind}. Binning produced no candidate bins.' if sample['bin_count'] == 0
                    else f'An additional {len(unresolved)} {kind} were left outside the candidate bins.')
        note = esc(note)
        rows.append([sample['sample_id'],status_labels.get(sample['input_status'],sample['input_status']),
                     'Included' if sample['included'] else 'Excluded',sample['bin_count'],note])
    samples = '<section id="samples"><h2>Sample status</h2><p class="muted">Binning status, inclusion, and candidate counts by sample.</p>'+table(['Sample','Input status','Inclusion','Candidate count','Notes'],rows,html_columns={4})+'</section>'
    fragment_section = ''
    if fragments:
        fragment_rows, row_ids, seen = [], [], set()
        for row in fragments:
            sample = row['sample_id']
            row_ids.append(targets[sample] if sample not in seen else None)
            seen.add(sample)
            classification = fragment_classification(row['raw_classification'])
            disposition = fragment_disposition(row['native_disposition'])
            fragment_rows.append([sample, row['node_id'], row['length_bp'],
                                  ENGLISH_FRAGMENTS.get(classification, classification),
                                  ENGLISH_FRAGMENTS.get(disposition, disposition)])
        fragment_section = ('<section id="unbinned"><h2>Unbinned contigs</h2>'
            '<p class="muted">These assembly contigs were identified during classification and left outside the candidate bins.</p>'
            +table(['Sample','Node ID','Length (bp)','Classification','Binning disposition'],fragment_rows,row_ids=row_ids)
            +'<p class="muted">Preview or save the unbinned contig table under Result files. The full records are also available in report.json.</p></section>')
    m = data['matrix']
    if m['rows'] is None:
        matrix = '<p class="muted">No matrix was published. Check the analysis target and any reported issues.</p>'
    else:
        notice = '<p class="notice">Showing the first 40 sample columns. Download the matrix for all columns.</p>' if len(m['samples']) > 40 else ''
        matrix = notice+table(['Candidate clusters',*m['samples'][:40]],
            [[r['cluster_label'],*r['values'][:40]] for r in m['rows']],limit=200,classes='matrix')
        if not m['rows']:
            matrix += '<p class="muted">The cohort has no candidate clusters. The matrix contains sample headers only.</p>'
    matrix = '<section id="matrix"><h2>Candidate clusters × Sample</h2><p class="muted">1 indicates at least one candidate in the cluster for the sample. 0 indicates none detected in the valid result.</p>'+matrix+'</section>'
    cluster_table = table(['Display label','Candidate count','Sample count','Sample membership','Original cluster ID'],
        [[c['cluster_label'],c['bin_count'],c['sample_count'],', '.join(c['samples']),c['cluster_id']] for c in data['clusters']])
    clusters = '<section id="clusters"><h2>Clusters and sample membership</h2><p class="muted">Clusters are connected components of the network defined by the distance threshold.</p><label>Filter by cluster or sample <input data-table="clusters" placeholder="Enter a PC label or sample ID"></label><p class="muted search-count" aria-live="polite"></p>'+cluster_table+'</section>'
    bin_table = table(['Display label','Sample','Candidate ID','Length (bp)','Contig count'],
        [[b['cluster_label'],b['sample_id'],b['bin_id'],b['length_bp'],b['contig_count']] for b in data['bins']],limit=1000)
    bins = '<section id="bins"><h2>Candidate bin details</h2><label>Filter candidate bins <input data-table="bins" placeholder="Enter a candidate ID or sample ID"></label><p class="muted search-count" aria-live="polite"></p>'+bin_table+'</section>'
    file_rows = ''.join('<tr><td>'+esc(file['label'])+'<span class="file-name">'+esc(file['name'])+'</span></td>'
        +f'<td><div class="file-actions"><button type="button" data-preview="{i}">Preview</button>'
        +f'<button type="button" data-save="{i}">Save a copy</button></div></td></tr>' for i,file in enumerate(files))
    file_panel = ('<div id="files"><h3>Result files</h3>'
        '<p class="muted">Preview or download the complete report data, cluster label mapping, and result tables.</p>'
        '<div class="scroll"><table><thead><tr><th>File</th><th>Actions</th></tr></thead><tbody>'+file_rows+'</tbody></table></div>'
        '<p id="file-save-status" class="muted" aria-live="polite"></p></div>') if files else ''
    boundary = '≤' if data['parameters']['boundary'] == 'le' else '<'
    mash = data['parameters'].get('mash_parameters')
    mash_text = (', '.join(f'{label}: {mash.get(key) if mash.get(key) is not None else "Not provided"}'
                 for key,label in [('version','Version'),('k','k'),('sketch_size','Sketch size'),('threads','Threads')])
                 if mash else 'Not provided')
    tool_text = ', '.join(f'Classifier: {c or "Not provided"} {cv or ""} / Binner: {b or "Not provided"} {bv or ""}'
                         for c,cv,b,bv in data['tools']) or 'Not provided'
    parameter_rows = [['Analysis software version',data['software_version']],['Distance source',origin],
        ['Distance-to-sequence verification','Verified' if data['lineage_verified'] else 'Unverified'],
        ['Edge threshold',f"Mash {boundary} {data['parameters']['threshold']}"],
        ['Declared model or species (input tables)',', '.join(data['model_or_species_declarations']) or 'Not provided'],
        ['Mash settings',mash_text],
        ['Classifier and binner (input tables)',tool_text],
        ['Database ID',', '.join(data['databases']) or 'Not provided']]
    provenance = '<section id="provenance"><h2>Analysis details and result files</h2>'+table(['Item','Value'],parameter_rows)+file_panel
    provenance += '<details><summary>Input files and SHA-256</summary>'+table(['Role','Path','SHA256'],[[s['role'],s['path'],s['sha256']] for s in data['source_files']])+'</details><p class="muted">This report can be viewed offline.</p></section>'
    dialog = '<dialog id="file-preview" aria-labelledby="preview-title"><div class="preview-heading"><h2 id="preview-title">File preview</h2><button type="button" id="preview-close">Close</button></div><div id="preview-body"></div><button type="button" id="preview-save">Save full file</button></dialog>'
    embedded = json.dumps(files,ensure_ascii=False,separators=(',',':')).replace('<','\\u003c')
    return '<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>PlasTrace · Candidate plasmid analysis report</title><style>'+STYLE+'</style></head><body><main>'+intro+'<div class="cards">'+counters+'</div>'+notes+samples+fragment_section+matrix+clusters+bins+provenance+'</main>'+dialog+'<script type="application/json" id="result-files">'+embedded+'</script><script>'+SCRIPT+'</script></body></html>'


def write_report(folder, payload, matrix, sample_ids, validation, summary, config, sources, hashes, *, sample_audits=None):
    data = report_data(payload, matrix, sample_ids, validation, summary, config, sources, hashes)
    if sample_audits is not None:
        data['unresolved_candidates'] = fragment_records(sample_audits, [r['sample_id'] for r in data['samples']])
    write_fragment_table(folder, data['unresolved_candidates'])
    (folder/'report.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    (folder/'report.html').write_text(render_html(data,result_files(folder,data)),encoding='utf-8')
