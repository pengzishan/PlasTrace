"""Select verified finished samples without treating partial cohorts as final."""
import copy
import json
import hashlib
import os
import shutil
from pathlib import Path

from .contracts import sha256
from .run import require


def runtime_without_host(runtime):
    """Hostnames are provenance, not a reason to reassemble on another node."""
    value = copy.deepcopy(runtime)
    platform = value.get('platform')
    if isinstance(platform, (list, tuple)) and len(platform) == 3:
        uname = platform[2]
        if isinstance(uname, (list, tuple)) and len(uname) >= 5:
            value['platform'] = [platform[0], platform[1], dict(system=uname[0],release=uname[2],
                version=uname[3],machine=uname[4],processor=uname[5] if len(uname)>5 else '')]
    return value


def completed_samples(args, rows, root, cache, raw, code, executables, environment):
    from . import split_dag as split
    from .dag import task_key
    complete = {}
    for row in rows:
        sample = row['sample_id']
        records, items = {}, {}
        item = None
        missing_adopted_parent=False
        try:
            stages=split.sample_steps(args.entry_stage)
            for index,stage in enumerate(stages):
                item = cache.get(task_key(stage, sample))
                if not item or item.get('status')!='success':
                    missing_adopted_parent=any(cache.get(task_key(later,sample),{}).get('adopted') for later in stages[index+1:])
                    require(not missing_adopted_parent,
                            'Adopted stages have a missing successful upstream prefix')
                require(item and item.get('status') == 'success', 'Sample is not complete')
                if stage == 'qc':
                    inputs = {k: raw[sample][row[k]] for k in ('read1', 'read2')}
                elif stage == 'assemble':
                    inputs = {k: sha256(records['qc']['products'][k]) for k in ('read1','read2')}
                elif stage == 'classify':
                    graph = records['assemble']['products']['gfa'] if args.entry_stage == 'reads' else row['assembly_gfa']
                    inputs = {'gfa':sha256(graph)}
                elif stage == 'bin':
                    inputs = (raw[sample] if args.entry_stage == 'classification' else
                              dict(gfa=sha256(Path(records['classify']['products']['classification_dir'])/'input.gfa'),
                                   classification_receipt=items['classify']['receipt_sha256']))
                else:
                    inputs = row
                tools = {k:executables[k] for k in split.tools_for(args, stage)}
                identity = {**environment, 'tools':{k:environment['tools'][k] for k in tools}}
                expected = split.signature(args,stage,sample,inputs,tools,identity,code)
                record, reason = split.inspect(root,item,expected)
                require(record is not None,reason)
                records[stage], items[stage] = record, item
            complete[sample] = items
        except (OSError,ValueError,KeyError,TypeError) as error:
            if missing_adopted_parent or item and item.get('adopted'):
                raise ValueError('Adopted upstream stage is incompatible or changed: '+sample+'; '+str(error)) from error
            continue
    return complete


def seed(invocation, sample, items):
    """Materialize verified reuse receipts for the final aggregation dependency."""
    from .dag import task_path
    from .run import save_json
    from .scan import now
    for stage, item in items.items():
        destination = task_path(invocation,stage,sample)
        destination.parent.mkdir(parents=True,exist_ok=True)
        task = dict(stage=stage,sample_id=sample,status='success',started_at=now(),finished_at=now(),
                    action='reuse',reason='Completed sample verified before this batch',item=item)
        save_json(destination,task)
        marker = invocation/'markers'/stage/(sample+'.done')
        marker.parent.mkdir(parents=True,exist_ok=True)
        marker.write_text(sha256(destination)+'\n',encoding='ascii')


def cohort_identity(args, rows, code):
    """Freeze meaning-changing options; batch size and invocation timeouts may vary."""
    from .stages import PARAMETERS
    keys = {'species','database_prefix','quality','read_min_length','assembly_memory_gb','assembly_mode','threads',
            'k','sketch_size','threshold','boundary','trim_galore','unicycler','classifier','binner','mash_executable'}
    for values in PARAMETERS.values():
        keys.update(values)
    return dict(entry_stage=args.entry_stage,rows=rows,code=code,
                parameters={k:getattr(args,k) for k in sorted(keys)})


def compatible_signature(old, expected, current):
    """Adopt exact registered baselines under a pinned scientific compatibility contract."""
    accepted06=json.loads(Path(__file__).with_name('compatible_check06.json').read_text(encoding='utf-8'))['code']
    contract=json.loads(Path(__file__).with_name('compatible_check10.json').read_text(encoding='utf-8'))
    accepted=contract['code']
    if old['code'] != current:
        require(old['code'] in (accepted06,accepted,contract['accepted_check11']),
                'Source release is not an accepted compatibility baseline')
        controllers={'cli.py','split_dag.py','SplitDag.smk','batching.py'}
        approved=contract['rebrand_scientific_modules']
        require(set(current)==set(contract['accepted_check11']) and
                all(current.get(name)==digest for name,digest in approved.items() if name not in controllers),
                'Scientific adapters differ from the registered compatibility contract; cannot adopt results')
    left=copy.deepcopy(old);right=copy.deepcopy(expected)
    left['code']=right['code']=current
    left['runtime']=runtime_without_host(left['runtime']);right['runtime']=runtime_without_host(right['runtime'])
    require(left==right,'Source sample inputs, parameters, dependencies or database differ')


def inspect_adopted(root,item,expected):
    from . import split_dag as split
    from .dag import code_identity
    from .reuse import checked_path,verify_outputs
    try:
        adoption=item['adopted'];manifest=checked_path(root,adoption['manifest'])
        require(sha256(manifest)==adoption['manifest_sha256'],'Adoption record changed')
        document=json.loads(manifest.read_text(encoding='utf-8'))
        current=code_identity();require(document['accepted_code']==current,'Adoption release changed')
        source=document['items'][adoption['key']]
        require(source['directory']==item['directory'],'Adoption directory differs')
        original=source['original'];require('adopted' not in original,'Chained adoption is not supported')
        require(item['signature']==original['signature'] and item['receipt_sha256']==original['receipt_sha256'],'Adopted receipt identity differs')
        compatible_signature(original['signature'],expected,current)
        record,reason=split.inspect(Path(document['source_root']),original,original['signature'])
        require(record is not None,reason)
        folder=checked_path(root,item['directory'])
        require(sha256(folder/item['receipt'])==item['receipt_sha256'],'Copied receipt changed')
        verify_outputs(folder,record['outputs_sha256'],list(record['outputs_sha256']))
        actual={p.relative_to(folder).as_posix() for p in folder.rglob('*') if p.is_file()}
        require(not any(p.is_symlink() for p in folder.rglob('*')),'Adopted output contains a symlink')
        require(actual==set(record['outputs_sha256'])|{item['receipt']},'Unrecorded adopted outputs')
        return record,'Accepted source receipt and all linked outputs verified'
    except (OSError,ValueError,KeyError,TypeError) as error:
        return None,str(error)


def adopt_runs(args,root,rows,cache):
    """Link immutable stage products, preserving original source receipts/paths."""
    from . import split_dag as split
    from .dag import code_identity,task_key
    from .reuse import checked_path
    from .run import save_json
    for name in getattr(args,'adopt_run',None) or []:
        source=Path(name).resolve()
        require(not source.is_relative_to(root) and not root.is_relative_to(source),'Adoption source/output must be separate')
        token=hashlib.sha256(str(source).encode()).hexdigest()[:20]
        relative='manifests/adoptions/'+token+'.json';manifest=root/relative
        if manifest.is_file():
            document=json.loads(manifest.read_text(encoding='utf-8'))
            require(document['source_root']==str(source) and document['accepted_code']==code_identity(),'Adoption registration differs')
        else:
            dag_file=source/'dag.json';digest=sha256(dag_file)
            state=json.loads(dag_file.read_text(encoding='utf-8'))
            require(state.get('kind')=='split-dag' and
                    ((state.get('status')=='success' and state.get('exit_code')==0) or
                     (state.get('status')=='failed' and state.get('exit_code') in (1,2) and state.get('finished_at'))),
                    'Adoption requires a finished successful/failed split DAG')
            require(not (source/'.dag.lock').exists(),'Adoption source is locked; verify source workers stopped')
            require(state['entry_stage']==args.entry_stage and state['software_version']=='0.1.0','Adoption input mode/version differs')
            require(set(state['selected_samples'])<= {r['sample_id'] for r in rows},'Adoption source contains samples outside this cohort')
            items={}
            for sample in state['selected_samples']:
                for stage in split.sample_steps(args.entry_stage):
                    key=task_key(stage,sample);item=state['cache'].get(key)
                    if not item or item.get('status')!='success':
                        require(state['status']=='failed','Successful source has an incomplete sample stage')
                        break
                    require('adopted' not in item,'Chained adoption is not supported')
                    compatible_signature(item['signature'],item['signature'],code_identity())
                    record=split.validated(source,item)
                    folder=checked_path(source,item['directory'])
                    target_relative='provenance/adopted/'+token+'/'+item['directory']
                    target=root/target_relative;target.mkdir(parents=True,exist_ok=True)
                    for filename in [*record['outputs_sha256'],item['receipt']]:
                        original=checked_path(folder,filename);destination=target/filename
                        destination.parent.mkdir(parents=True,exist_ok=True)
                        expected=item['receipt_sha256'] if filename==item['receipt'] else record['outputs_sha256'][filename]
                        require(sha256(original)==expected,'Source output changed while adopting')
                        if destination.exists():require(sha256(destination)==expected,'Conflicting adoption output')
                        else:
                            try:os.link(original,destination)
                            except OSError:shutil.copyfile(original,destination)
                        require(sha256(destination)==expected,'Adopted output hash differs')
                    items[key]=dict(directory=target_relative,original=item)
            require(items,'Adoption source has no successful upstream stages')
            require(sha256(dag_file)==digest,'Source DAG changed during adoption')
            document=dict(format=1,source_root=str(source),source_dag_sha256=digest,
                          source_status=state['status'],accepted_code=code_identity(),items=items)
            manifest.parent.mkdir(parents=True,exist_ok=True);save_json(manifest,document)
        for key,entry in document['items'].items():
            item={**entry['original'],'directory':entry['directory'],
                  'adopted':dict(manifest=relative,manifest_sha256=sha256(manifest),key=key)}
            if key not in cache:
                cache[key]=item
            else:
                require(cache[key]==item,'A sample stage already belongs to another result source; overlapping adoptions are not merged')
