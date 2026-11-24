"""Validated later workflow inputs; imports never certify unknown upstream history."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
from urllib.parse import quote

from . import __version__
from .contracts import read_table, sha256, valid_id, write_table
from .formats import check_fasta
from .layout import sample_names
from .network import select_samples, verify_bins
from .reads import unchanged
from .run import require, graph_nodes, classification_contract, save_json
from .scan import bin_files, now
from .stages import classification_input


def classification_hashes(row, args):
    graph = Path(row['assembly_gfa'])
    native, files = classification_input(row['classification_dir'], sha256(graph))
    classification_contract(native, graph_nodes(graph), args, row['sample_id'], 'sha256:'+sha256(graph))
    receipt = native.parent/'stage.json'
    if receipt.is_file():
        record = json.loads(receipt.read_text(encoding='utf-8'))
        require(record.get('status')=='success' and record.get('exit_code')==0, 'Classification source did not succeed')
        require(record.get('sample_id',row['sample_id'])==row['sample_id'], 'Classification source belongs to another sample')
        files.append(receipt)
    return {str(p):sha256(p) for p in [graph,*files]}


def infer_entry(args):
    """Resolve clear input roles, requiring an explicit start for overlapping run roots."""
    if args.samplesheet:
        with Path(args.samplesheet).open(encoding='utf-8-sig',newline='') as handle:
            header=next(csv.reader(handle,delimiter='\t'), None)
        require(header, 'Input manifest is empty')
        if header==['sample_id','read1','read2']:return 'reads'
        if header==['sample_id','assembly_gfa']:return 'assembly'
        if header==['sample_id','assembly_gfa','classification_dir']:return 'classification'
        if header==['sample_id','bins_dir','bins_complete']:return 'bins'
        raise ValueError('Unknown input manifest header; specify --from and a supported input contract')
    require(args.input,'An input directory/file or samplesheet is required')
    source=Path(args.input).resolve()
    if source.is_file() and source.suffix.lower()=='.gfa':
        return 'classification' if args.classification_dir else 'assembly'
    require(source.is_dir(),'Input is missing or unsupported; ordinary assembly FASTA-only is not supported')
    controller=source/'stages.json'
    if controller.is_file():
        state=json.loads(controller.read_text(encoding='utf-8'))
        if state.get('status')=='success' and state.get('exit_code')==0 and state.get('stage') in {'classify','bin'}:
            return 'classification' if state['stage']=='classify' else 'bins'
    roles=[]
    if any(source.glob('*.fastq*')) or any(source.glob('*.fq*')) or any(source.glob('*/*.fastq*')) or any(source.glob('*/*.fq*')):
        roles.append('reads')
    if (source/'assembly').is_dir():roles.append('assembly')
    if (source/'classification').is_dir():roles.append('classification')
    if any((source/p/'bins.tsv').is_file() for p in ('results/standard','standard','.')):roles.append('bins')
    if args.bins_complete and not roles:roles.append('bins')
    if args.classification_dir and roles==['assembly']:return 'classification'
    require(len(roles)==1,'Input role is ambiguous; specify --from reads|assembly|classification|bins')
    return roles[0]


def selected(rows, names):
    ids=[r['sample_id'] for r in rows]
    sample_names(ids)
    require('cluster_id' not in ids and len(ids)==len(set(ids)), 'Invalid or duplicate sample IDs')
    if names:
        wanted=names.split(',')
        require(len(wanted)==len(set(wanted)) and set(wanted)<=set(ids),'Selected samples are missing or duplicated')
        rows=[r for r in rows if r['sample_id'] in wanted]
    require(rows,'No samples selected')
    return sorted(rows,key=lambda r:r['sample_id'])


def classified_run_inputs(args,root):
    """Our standalone classify outputs retain their own GFA even without assembly views."""
    if args.samplesheet or not args.input:return None
    source=Path(args.input).resolve()
    if not source.is_dir() or not (source/'classification').is_dir():return None
    require(not args.sample_id,'Use --select-samples for a classified run root')
    require(not root.is_relative_to(source) and not source.is_relative_to(root),'Keep classification source and output separate')
    classification=Path(args.classification_dir).resolve() if args.classification_dir else source/'classification'
    ids=set()
    for filename in ('stages.json','dag.json'):
        if (source/filename).is_file():
            controller=json.loads((source/filename).read_text(encoding='utf-8'))
            declared=controller.get('selected_samples',list(controller.get('samples',{})))
            require(isinstance(declared,list),'Invalid source sample universe')
            if declared:
                require(not ids or ids==set(declared),'Conflicting source sample universes')
                ids.update(declared)
    if not ids and (source/'assembly').is_dir():ids.update(p.name for p in (source/'assembly').iterdir() if p.is_dir())
    if not ids:ids={p.name for p in classification.iterdir() if p.is_dir()}
    candidates=selected([dict(sample_id=s) for s in sorted(ids)],args.select_samples)
    rows=[]
    for item in candidates:
        sample=item['sample_id'];folder=classification/sample
        graph=source/'assembly'/sample/'assembly/assembly.gfa'
        if not graph.is_file():graph=folder/'input.gfa'
        require(graph.is_file(),f'{sample}: missing assembly GFA and classification input.gfa')
        rows.append(dict(sample_id=sample,assembly_gfa=str(graph.resolve()),classification_dir=str(folder.resolve())))
    require(len({r['assembly_gfa'] for r in rows})==len(rows),'Same GFA assigned to multiple samples')
    return rows,source


def bins_inputs(args, root):
    require(bool(args.input)!=bool(args.samplesheet),'Specify exactly one bins input or samplesheet')
    require(not any((args.read1,args.read2,args.reuse_from,args.reuse_plan_only,args.classification_dir)), 'Bins entry cannot combine upstream inputs')
    source=Path(args.input or args.samplesheet).resolve()
    require(not root.is_relative_to(source) and not source.is_relative_to(root),'Keep bins source and output separate')
    rows=[]
    standard=next((source/p for p in ('results/standard','standard','.') if (source/p/'bins.tsv').is_file()),None) if source.is_dir() else None
    if standard:
        require(not args.sample_id,'Use --select-samples with a standard run root')
        controls={n:standard/(n+'.tsv') for n in ('samples','bins','stage_status')}
        before={str(p):sha256(p) for p in controls.values()}
        samples=read_table(controls['samples'],'samples')
        raw_bins=read_table(controls['bins'],'bins')
        known={r['sample_id'] for r in samples}
        require(all(r['sample_id'] in known for r in raw_bins),'Bin refers to unknown sample')
        samples=selected(samples,args.select_samples)
        ids={r['sample_id'] for r in samples}
        bins=verify_bins([r for r in raw_bins if r['sample_id'] in ids],standard)
        stages=[r for r in read_table(controls['stage_status'],'stage_status') if r['sample_id'] in ids]
        require(all(r['included'] for r in select_samples(samples,bins,stages,'matrix')), 'Incomplete/failed bin source cannot enter a complete matrix')
        for sample in samples:
            current=[r for r in bins if r['sample_id']==sample['sample_id']]
            rows.append(dict(sample_id=sample['sample_id'],species=sample['species'],bins=current,
                source_hashes={**before,**{r['fasta_path']:r['sha256'] for r in current}},source_kind='standard_tables'))
        unchanged(before)
    else:
        if args.samplesheet:
            require(not args.select_samples and not args.sample_id,'Sample-sheet input cannot combine sample selectors')
            before={str(source):sha256(source)}
            with source.open(encoding='utf-8-sig',newline='') as handle:
                reader=csv.DictReader(handle,delimiter='\t',strict=True)
                require(reader.fieldnames==['sample_id','bins_dir','bins_complete'],'Bins sheet requires sample_id,bins_dir,bins_complete')
                entries=list(reader)
            require(all(None not in r and all(r.values()) and r['bins_complete']=='true' for r in entries),'Each bins row needs bins_complete=true')
            entries=[(r['sample_id'],(source.parent/r['bins_dir']).resolve()) for r in entries]
        else:
            require(args.bins_complete,'External bins require --bins-complete to declare complete results')
            require(source.is_dir(),'Bins input must be a directory')
            before={}
            entries=[(args.sample_id,source)] if args.sample_id else [(p.name,p.resolve()) for p in source.iterdir() if p.is_dir()]
        used=set()
        chosen=selected([dict(sample_id=s,folder=str(p)) for s,p in entries],args.select_samples)
        for choice in chosen:
            sample,folder=choice['sample_id'],Path(choice['folder'])
            require(valid_id(sample),'Invalid bins sample ID')
            require(not root.is_relative_to(folder) and not folder.is_relative_to(root),'Bins directory overlaps output')
            files,unbinned=bin_files(folder);bins=[];local=set()
            for path in files:
                require(path.stem not in local and str(path) not in used,'Duplicate bin name/file assignment')
                local.add(path.stem);used.add(str(path));facts=check_fasta(path)
                row={k:None for k in ('source_run_id','pair_id','classifier_backend','binner_backend','classifier_version','binner_version','model_id','database_id','database_version')}
                row.update(bin_id=quote(sample,safe='')+'::'+quote(path.stem,safe=''),sample_id=sample,
                    fasta_path=str(path),sha256=sha256(path),length_bp=facts['length_bp'],contig_count=facts['record_count'],origin='external_unverified')
                bins.append(row)
            rows.append(dict(sample_id=sample,species=args.species,bins=bins,source_kind='external_directory',
                source_hashes={**before,**{r['fasta_path']:r['sha256'] for r in bins}},
                bins_directory=str(folder),excluded_unbinned=[str(p) for p in unbinned]))
        rows=selected(rows,args.select_samples)
        unchanged(before)
    # Fixed cohort mapping is separate from content hashes: legitimate sequence changes can invalidate reuse.
    mapping=[dict(sample_id=r['sample_id'],source_kind=r['source_kind'],
                  files=[(b['bin_id'],b['fasta_path']) for b in r['bins']],bins_directory=r.get('bins_directory')) for r in rows]
    payload=(json.dumps(mapping,sort_keys=True,ensure_ascii=False)+'\n').encode('utf-8')
    require(all(not Path(p).is_relative_to(root) for r in rows for p in r['source_hashes']), 'Output cannot contain bin source inputs')
    return rows,hashlib.sha256(payload).hexdigest(),source,payload


def import_bins(args, row, signature):
    """Snapshot selected candidates and source facts, without running a native tool."""
    out=Path(args.output);out.mkdir(parents=True,exist_ok=False)
    (out/'standard').mkdir();(out/'results').mkdir()
    start=now()
    record=dict(stage='import_bins',sample_id=row['sample_id'],software_version=__version__,status='running',exit_code=None,
        started_at=start,finished_at=None,issues=[],commands=[],invocation_owner='split_dag',input_sha256=row['source_hashes'],
        signature=dict(stage='import_bins',sample_id=row['sample_id'],software={n:h for n,h in signature['code'].items() if Path(n).suffix in {'.py','.json'}}),
        source_kind=row['source_kind'],upstream_history='external_unverified',products={})
    try:
        unchanged(row['source_hashes']);bins=[]
        for number,source in enumerate(row['bins']):
            target=out/'results'/f'imported_bin_{number:06d}.fasta'
            shutil.copyfile(source['fasta_path'],target)
            require(sha256(target)==source['sha256'],'Candidate changed while importing')
            bins.append({**source,'fasta_path':str(target),'origin':'external_unverified'})
        samples=[dict(sample_id=row['sample_id'],species=row['species'],entry_stage='bins',selected_source='bins',
            status='imported',reason='upstream_history_unverified',target='matrix',planning_status='ready',
            capabilities=['cluster','matrix'],import_complete=True,bin_count=len(bins))]
        status=[dict(sample_id=row['sample_id'],stage='bin',status='imported',reason='complete_external_bins',started_at=None,finished_at=None,exit_code=None)]
        tables=dict(samples=samples,bins=bins,stage_status=status,bin_nodes=[],nodes=[],predictions=[],inputs=[],assemblies=[])
        for name,values in tables.items():write_table(out/'standard'/f'{name}.tsv',name,values)
        write_table(out/'stage_status.tsv','stage_status',status)
        unchanged(row['source_hashes'])
        record.update(status='success',exit_code=0,products=dict(binning_dir=str(out),bins=str(out/'standard/bins.tsv')))
    except (ValueError,OSError,KeyError,TypeError) as error:
        record.update(status='failed',exit_code=2)
        record['issues'].append(dict(severity='error',code='bins_import_failed',message=str(error)))
    record['finished_at']=now()
    record['outputs_sha256']={p.relative_to(out).as_posix():sha256(p) for p in out.rglob('*') if p.is_file() and p.name!='stage.json'}
    save_json(out/'stage.json',record)
    return record['status']=='success',record
