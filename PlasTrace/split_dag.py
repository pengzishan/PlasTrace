"""Opt-in per-sample classify/bin DAG using existing native-stage contracts."""
import copy
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

from . import __version__
from . import dag as legacy
from .cohort import shared_analysis
from .contracts import configuration_record,sha256
from .layout import (initialize,attempt_directory,next_directory,invalidate_results,retire_view,
                     public_directory,preparation_view,publish_results)
from .reads import qc,assemble,tool_path
from .reuse import checked_path,verify_outputs,environment_identity
from .run import graph_nodes,require,save_json
from .scan import now
from .stage_outputs import plan_source_context,link_source_context,stage_view
from .stages import _prepare_sample,_sample_stage,stage_inputs,PARAMETERS
from .timeouts import validate_timeouts
from .workflow import batch_input,materialize_batch_input,verify_batch_input,inspect_attempt
from .entries import bins_inputs,classification_hashes,classified_run_inputs,infer_entry,import_bins


STAGE_TOOLS = {
    'qc': ('trim_galore',), 'assemble': ('unicycler',),
    'classify': ('classifier', 'binner'), 'bin': ('binner',),
    'import_bins': (), 'analysis': ('mash_executable',),
}


def sample_steps(entry):
    return {'reads':('qc','assemble','classify','bin'),'assembly':('classify','bin'),
            'classification':('bin',),'bins':('import_bins',)}[entry]


def input_hashes(args,row):
    if args.entry_stage=='classification':return classification_hashes(row,args)
    if args.entry_stage=='bins':return row['source_hashes']
    return {row[k]:sha256(row[k]) for k in (('read1','read2') if args.entry_stage=='reads' else ('assembly_gfa',))}


def tools_for(args,stage):
    keys=STAGE_TOOLS[stage]
    result={k:tool_path(getattr(args,k)) for k in keys}
    if stage=='classify':
        search=str(Path(result['classifier']).parent)+os.pathsep+os.environ.get('PATH','')
        found=shutil.which('centrifuge',path=search)
        require(found,'Centrifuge missing from classifier environment')
        result['centrifuge']=str(Path(found).resolve())
    return result


def signature(args,stage,sample,inputs,tools,environment,code):
    if stage in {'qc','assemble'}:
        result=legacy.signature(args,stage,sample,inputs,tools,environment,code)
        from .batching import runtime_without_host
        result['runtime']=runtime_without_host(result['runtime'])
        return result
    parameters=PARAMETERS[stage] if stage in PARAMETERS else (() if stage=='import_bins' else ('species','k','sketch_size','threads','threshold','boundary'))
    result=dict(kind=stage,sample=sample,inputs=inputs,code=code,parameters={k:getattr(args,k) for k in parameters},
        tools={k:dict(path=p,sha256=sha256(p),environment=environment['tools'][k]) for k,p in tools.items()},
        runtime={k:environment[k] for k in ('platform','environment')},
        dependencies_available=all(v is not None for v in environment['tools'].values()))
    if stage=='classify':result['database']=[sha256(args.database_prefix+f'.{n}.cf') for n in (1,2,3)]
    from .batching import runtime_without_host
    result['runtime']=runtime_without_host(result['runtime'])
    return result


def inspect(root,item,sig):
    if item and item.get('adopted'):
        from .batching import inspect_adopted
        return inspect_adopted(root,item,sig)
    if sig['kind'] not in {'classify','bin','import_bins'}:return inspect_attempt(root,item,sig)
    try:
        require(item and item.get('status')=='success','No successful previous attempt')
        require(item['signature']==sig,'Inputs, parameters, code or dependencies changed')
        require(sig['dependencies_available'],'Dependency identity unavailable')
        folder=checked_path(root,item['directory']);receipt=folder/'stage.json'
        require(item['receipt']=='stage.json' and sha256(receipt)==item['receipt_sha256'],'Changed stage receipt')
        record=json.loads(receipt.read_text(encoding='utf-8'))
        require(record['status']=='success' and record['exit_code']==0 and record['stage']==sig['kind'],'Stage did not succeed')
        require(record['sample_id']==sig['sample'] and record['signature']['sample_id']==sig['sample'],
                'Stage belongs to a different sample')
        require(record['signature']['software']=={k:v for k,v in sig['code'].items() if Path(k).suffix in {'.py','.json'}},
                'Native stage software differs from the planned release')
        outputs=record['outputs_sha256'];require(outputs,'Empty output manifest')
        verify_outputs(folder,outputs,list(outputs))
        directory_key,file_key=(('classification_dir','predictions') if sig['kind']=='classify' else ('binning_dir','bins'))
        require(set(record['products'])=={directory_key,file_key},'Incomplete stage products')
        require(Path(record['products'][directory_key]).resolve()==folder,'Invalid native stage directory')
        product=Path(record['products'][file_key]).resolve()
        require(product.is_relative_to(folder) and product.relative_to(folder).as_posix() in outputs,'Unverified stage product')
        for p in folder.rglob('*'):
            require(not p.is_symlink(),'Stage contains a symlink')
            if p.is_file() and p!=receipt:require(p.relative_to(folder).as_posix() in outputs,'Unrecorded stage output')
        return record,'Identity and all recorded output hashes match'
    except (OSError,ValueError,TypeError,KeyError) as error:return None,str(error)


def validated(root,item):
    sig={**item['signature'],'dependencies_available':True}
    record,reason=inspect(root,{**item,'signature':sig},sig)
    require(record is not None,reason)
    return record


def worker(plan_path,plan_sha,stage,sample):
    plan_path=Path(plan_path).resolve()
    require(sha256(plan_path)==plan_sha,'DAG plan changed')
    plan=json.loads(plan_path.read_text(encoding='utf-8'))
    require(legacy.code_identity()==plan['code'],'Release code changed after planning')
    require(sha256(plan['launcher'])==plan['launcher_sha256'],'Launcher changed after planning')
    require(sha256(plan_path.parent/'Snakefile')==plan['code']['SplitDag.smk'],'Rules changed after planning')
    require(stage in {*sample_steps(plan['entry_stage']),'analysis'},'Unknown split DAG stage')
    require(sample=='cohort' if stage=='analysis' else sample in plan['rows'],'Unknown sample')
    require(plan['entry_stage']=='reads' or stage not in {'qc','assemble'},'GFA entry cannot run QC/assembly')
    root,invocation=Path(plan['root']),plan_path.parent
    destination=legacy.task_path(invocation,stage,sample);destination.parent.mkdir(parents=True,exist_ok=True)
    require(not destination.exists(),'Worker already attempted; use dag --resume')
    args=SimpleNamespace(**plan['args']);args.configuration=None
    args.input=args.samplesheet=args.reuse_from=None;args.reuse_plan_only=False
    args.sample_id=sample if stage!='analysis' else None
    dependencies=[];sources={};parents={};entries={}
    result=dict(stage=stage,sample_id=sample,status='running',started_at=now(),action='execute')
    save_json(destination,result)
    try:
        previous=plan['previous'].get(legacy.task_key(stage,sample))
        def parent(kind,selected):
            path=legacy.task_path(invocation,kind,selected)
            digest=sha256(path);value=json.loads(path.read_text(encoding='utf-8'))
            require(value['status']=='success','Upstream stage failed')
            record=validated(root,value['item'])
            dependencies.append((path,digest,value['item']))
            parents[(kind,selected)]=value
            return record,value['item']
        if stage=='qc':
            row=plan['rows'][sample];args.read1,args.read2=row['read1'],row['read2']
            sources={row[k]:sha256(row[k]) for k in ('read1','read2')}
            require(sources==plan['raw_hashes'][sample],'Raw reads changed after planning')
            inputs={k:sources[row[k]] for k in ('read1','read2')}
        elif stage=='assemble':
            record,_=parent('qc',sample)
            args.read1,args.read2=record['products']['read1'],record['products']['read2']
            inputs={k:sha256(getattr(args,k)) for k in ('read1','read2')}
        elif stage=='classify':
            if plan['entry_stage']=='reads':
                record,_=parent('assemble',sample);args.input=record['products']['gfa']
            else:
                args.input=plan['rows'][sample]['assembly_gfa']
                require({args.input:sha256(args.input)}==plan['raw_hashes'][sample],'GFA changed after planning')
            sources={args.input:sha256(args.input)};inputs={'gfa':sha256(args.input)}
        elif stage=='bin':
            if plan['entry_stage']=='classification':
                row=plan['rows'][sample];args.input=row['assembly_gfa'];args.classification_dir=row['classification_dir']
                sources=input_hashes(args,row);require(sources==plan['raw_hashes'][sample],'Classification inputs changed after planning')
                inputs=sources
            else:
                record,item=parent('classify',sample)
                args.classification_dir=record['products']['classification_dir']
                args.input=str(Path(args.classification_dir)/'input.gfa')
                args._split_dag_root=str(root);args._classification_receipt_sha256=item['receipt_sha256']
                if item.get('adopted'):args._split_dag_adopted_classification=item
                inputs=dict(gfa=sha256(args.input),classification_receipt=item['receipt_sha256'])
        elif stage=='import_bins':
            row=plan['rows'][sample];sources=input_hashes(args,row)
            require(sources==plan['raw_hashes'][sample],'Bin inputs changed after planning')
            require(all(sha256(p)==h for p,h in sources.items()),'Bin source changed')
            inputs=row
        else:
            inputs=[]
            for selected in plan['rows']:
                _,bin_item=parent('import_bins' if plan['entry_stage']=='bins' else 'bin',selected)
                entries[selected]={'bin':bin_item}
                dependency=dict(sample_id=selected,bin=bin_item['receipt_sha256'])
                if plan['entry_stage'] in {'reads','assembly'}:
                    _,class_item=parent('classify',selected)
                    require(bin_item['signature']['inputs']['classification_receipt']==class_item['receipt_sha256'],
                            'Binning/classification provenance does not match')
                    entries[selected]['classify']=class_item;dependency['classify']=class_item['receipt_sha256']
                inputs.append(dependency)
        if any(v['action']!='reuse' for v in parents.values()):
            previous_for_cache=None
        else:previous_for_cache=previous
        tools=tools_for(args,stage);environment=environment_identity(tools)
        require(tools=={k:plan['executables'][k] for k in tools},'Tool paths changed after planning')
        require(all(sha256(p)==plan['tool_hashes'][p] for p in tools.values()),'Tool content changed')
        require(environment=={**plan['environment'],'tools':{k:plan['environment']['tools'][k] for k in tools}},'Dependency identity changed')
        if stage=='classify':require(all(sha256(p)==h for p,h in plan['database_hashes'].items()),'Database changed')
        sig=signature(args,stage,sample,inputs,tools,environment,plan['code'])
        record,reason=inspect(root,previous_for_cache,sig);result['reason']=reason
        if record is not None:
            item=previous_for_cache;result['action']='reuse'
        else:
            kind={'classify':'classification','bin':'binning','import_bins':'binning'}.get(stage,stage)
            directory=attempt_directory(root,kind,sample)
            args.output=str(root/directory)
            if stage!='analysis':retire_view(root,public_directory(kind,sample))
            item=dict(directory=directory,signature=sig,status='running',receipt='run.json' if stage=='analysis' else 'stage.json')
            result['item']=item;save_json(destination,result)
            if stage in {'classify','bin'}:
                args._split_dag_owner=True
                if stage=='classify' or plan['entry_stage']!='classification':args._split_dag_root=str(root)
                context=_prepare_sample(args,stage)
                require(context['tools']==tools and context['identity']==environment,'Native stage identity differs from plan')
                ok,record=_sample_stage(args,stage,context)
            elif stage=='import_bins':ok,record=import_bins(args,plan['rows'][sample],sig)
            elif stage=='analysis':
                args.mash_executable=tools['mash_executable']
                ok,record=shared_analysis(args,root,entries,previous_for_cache)
            else:ok,record={'qc':qc,'assemble':assemble}[stage](args)
            item['status']='success' if ok else 'failed'
            item['receipt_sha256']=sha256(root/directory/item['receipt'])
            if not ok and stage!='analysis':
                if stage in {'classify','bin','import_bins'}:stage_view(root,'bin' if stage=='import_bins' else stage,sample,directory,record)
                else:preparation_view(root,stage,sample,root/directory,record)
            require(ok,str(record['issues']))
        result['item']=item;validated(root,item)
        for path,digest,upstream in dependencies:
            require(sha256(path)==digest,'Upstream task changed');validated(root,upstream)
        require(all(sha256(p)==h for p,h in sources.items()),'Source input changed during stage')
        require(environment_identity(tools)==environment,'Dependencies changed during stage')
        require(signature(args,stage,sample,inputs,tools,environment,legacy.code_identity())==sig,'Code/tool/database changed')
        require(sha256(plan_path)==plan_sha,'DAG plan changed')
        if stage in {'classify','bin','import_bins'}:stage_view(root,'bin' if stage=='import_bins' else stage,sample,item['directory'],record)
        elif stage!='analysis':preparation_view(root,stage,sample,root/item['directory'],record)
        result.update(status='success',finished_at=now());save_json(destination,result)
        marker=invocation/'markers'/stage/(sample+'.done');marker.parent.mkdir(parents=True,exist_ok=True)
        marker.write_text(sha256(destination)+'\n',encoding='ascii')
        return 0
    except (OSError,ValueError,KeyError,TypeError,EOFError,csv.Error) as error:
        result.update(status='failed',error=str(error),finished_at=now())
        if result.get('item'):result['item']['status']='failed'
        save_json(destination,result);print(f'{stage}/{sample}: {error}',file=sys.stderr)
        return 2


def input_rows(args,root):
    if args.entry_stage=='reads':return batch_input(args,root)
    if args.entry_stage=='bins':return bins_inputs(args,root)
    require(not any((args.read1,args.read2,args.reuse_from,args.reuse_plan_only)),'GFA entry cannot combine reads or reuse-from')
    resolved=classified_run_inputs(args,root) if args.entry_stage=='classification' else None
    rows,source=resolved or stage_inputs(args,'bin' if args.entry_stage=='classification' else 'classify',root)
    for row in rows:graph_nodes(Path(row['assembly_gfa']))
    if args.entry_stage=='classification':
        for row in rows:classification_hashes(row,args)
    if args.samplesheet:return rows,sha256(source),source,None
    output=io.StringIO(newline='');writer=csv.DictWriter(output,fieldnames=['sample_id','assembly_gfa']+(['classification_dir'] if args.entry_stage=='classification' else []),delimiter='\t',lineterminator='\n')
    writer.writeheader();writer.writerows(rows);payload=output.getvalue().encode('utf-8')
    return rows,hashlib.sha256(payload).hexdigest(),source,payload


def dag(args):
    if args.entry_stage=='auto':args.entry_stage=infer_entry(args)
    require(args.workflow_target=='matrix','Split stages currently target matrix; use the original DAG for assemble-only')
    if 'classify' in sample_steps(args.entry_stage):require(args.species and args.database_prefix,'Classification requires species/database')
    require(not args.classification_dir or args.entry_stage=='classification','--classification-dir requires classification entry')
    require(not args.bins_complete or args.entry_stage=='bins','--bins-complete requires bins entry')
    validate_timeouts(args)
    require(type(args.batch_size) is int and args.batch_size>0,'--batch-size must be positive')
    for key in ('cores','threads','memory_mb','analysis_memory_mb'):
        require(type(getattr(args,key)) is int and getattr(args,key)>0,key+' must be positive')
    require(args.threads<=args.cores,'threads exceeds allocated DAG cores')
    if os.environ.get('JOB_ID'):require(args.cores<=int(os.environ.get('NSLOTS','1')),'DAG cores exceeds SGE NSLOTS')
    memory=dict(qc=args.qc_memory_mb,assemble=args.assembly_memory_mb,analysis=args.analysis_memory_mb)
    if args.entry_stage=='reads':
        require(args.assembly_memory_mb>=args.assembly_memory_gb*1024+512,'Assembly reservation needs SPAdes overhead')
        require(all(type(v) is int and v>0 for v in memory.values()),'Invalid memory reservation')
        require(max(memory.values())<=args.memory_mb,'Stage exceeds DAG memory budget')
    else:require(memory['analysis']<=args.memory_mb,'Analysis exceeds DAG memory budget')
    root=Path(args.output).resolve();original=copy.copy(args)
    rows,digest,source,payload=input_rows(original,root)
    executable=legacy.snakemake_info(args.snakemake);configuration_record(args)
    if root.exists():
        if args.batch and (root/'dag.json').is_file():args.resume=True
        require(args.resume and (root/'dag.json').is_file(),'Existing output requires --resume and dag.json')
        state=json.loads((root/'dag.json').read_text(encoding='utf-8'))
        require(state.get('kind')=='split-dag' and state.get('entry_stage')==args.entry_stage,
                'Keep the old DAG under its original mode/release; start a separate split DAG')
    else:
        require(not args.resume,'Cannot resume a missing output')
        root.mkdir(parents=True)
    initialize(root,args.resume)
    lock=root/'.dag.lock'
    try:descriptor=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY)
    except FileExistsError as error:raise ValueError('DAG locked; confirm all workers stopped before recovery') from error
    os.close(descriptor)
    try:
        if args.entry_stage=='reads':materialize_batch_input(args,root,source,payload)
        else:
            selected=root/'manifests'/('bins_sources.json' if args.entry_stage=='bins' else 'assembly_samples.tsv');selected.parent.mkdir(exist_ok=True)
            content=payload if payload is not None else source.read_bytes()
            if selected.exists():require(args.resume and selected.read_bytes()==content,'GFA sample list changed')
            else:
                require(not args.resume,'Missing original GFA manifest');selected.write_bytes(content)
        return run_batches(args,original,rows,root,digest,source,payload,executable,memory)
    finally:
        if not getattr(args,'_keep_dag_lock',False):lock.unlink(missing_ok=True)


def run_batches(args,original,rows,root,digest,source,payload,executable,memory):
    """Keep one project lock/allocation while advancing through every batch."""
    previous_completed = 0
    batch_number = 0
    started = now()
    while True:
        success,state = drive(args,original,rows,root,digest,source,payload,executable,memory)
        if not args.batch:
            return success,state
        batch_number += 1
        progress = state.get('batch_progress', {})
        state['batch_execution'] = dict(mode='automatic',batches_this_run=batch_number,
            process_id=os.getpid(),sge_job_id=os.environ.get('JOB_ID'),started_at=started,
            finished_at=now() if not success or state['status']=='success' else None)
        if success and state['status']=='batch_complete':
            completed = progress.get('completed',0)
            if completed <= previous_completed:
                success = False
                state.update(status='failed',exit_code=2,finished_at=now())
                state['batch_execution']['finished_at'] = state['finished_at']
                state['issues'].append(dict(severity='error',code='batch_no_progress',
                    message='Automatic batching stopped because the completed sample count did not increase'))
                state['history'][-1]['status'] = 'failed'
            else:
                previous_completed = completed
        save_json(root/state['invocation']/'result.json',state)
        if not success or state['status']!='batch_complete':
            save_json(root/'dag.json',state)
            return success,state
        print(f"Batch {batch_number} completed: {progress['completed']}/{progress['total']} samples; continuing automatically.",flush=True)
        state.update(status='running',exit_code=None,finished_at=None)
        save_json(root/'dag.json',state)
        args.resume = True


def drive(args,original,rows,root,digest,source,payload,executable,memory):
    state_path=root/'dag.json'
    state=json.loads(state_path.read_text(encoding='utf-8')) if state_path.exists() else dict(format=1,kind='split-dag',cache={},history=[],entry_stage=args.entry_stage)
    if state.get('invocation'):
        for path in (checked_path(root,state['invocation'])/'tasks').glob('*/*.json'):
            task=json.loads(path.read_text(encoding='utf-8'))
            if task.get('item'):
                item=copy.deepcopy(task['item'])
                if task['status']!='success':item['status']='failed'
                state['cache'][legacy.task_key(task['stage'],task['sample_id'])]=item
    invocation=root/next_directory(root,'logs','invocation',create=True)
    state.update(status='running',exit_code=None,matrix=None,issues=[],decisions=[],software_version=__version__,
        output_layout=2,started_at=now(),finished_at=None,invocation=invocation.relative_to(root).as_posix(),
        selected_samples=[r['sample_id'] for r in rows],configuration=configuration_record(args),
        limitations=['Local Snakemake inside one SGE allocation; no cross-node executor','Predicted bins; no biological truth evaluation'])
    save_json(state_path,state)
    per_sample=sample_steps(args.entry_stage)
    expected=[];finalize=True;complete={};active_rows=rows
    context_plan=[]
    try:
        invalidate_results(root,invocation)
        for kind in ('qc','assembly','classification','binning','manifests','logs','provenance'):(root/kind).mkdir(exist_ok=True)
        if args.entry_stage in {'assembly','classification'}:
            context_plan=plan_source_context(source if args.input and source.is_dir() else None,rows,'bin' if args.entry_stage=='classification' else 'classify')
            state['source_context']=link_source_context(root,context_plan)
        raw={r['sample_id']:input_hashes(args,r) for r in rows}
        executables={}
        for stage in (*per_sample,'analysis'):executables.update(tools_for(args,stage))
        environment=environment_identity(executables);tool_hashes={p:sha256(p) for p in executables.values()}
        database_hashes={args.database_prefix+f'.{n}.cf':sha256(args.database_prefix+f'.{n}.cf') for n in (1,2,3)} if 'classify' in per_sample else {}
        if args.batch or state.get('batch_mode') or args.adopt_run:
            from .batching import cohort_identity,completed_samples,seed,runtime_without_host
            identity=cohort_identity(args,rows,legacy.code_identity())
            require(all(v is not None for v in environment['tools'].values()),'Batch continuation requires managed dependency identities')
            identity.update(database=database_hashes,tools=tool_hashes,environment=runtime_without_host(environment))
            require(state.get('cohort_identity',identity)==identity,'Cohort input, scientific parameters or release changed; start a new output')
            state['cohort_identity']=identity;state['batch_mode']=True
            from .batching import adopt_runs
            adopt_runs(args,root,rows,state['cache'])
            complete=completed_samples(args,rows,root,state['cache'],raw,legacy.code_identity(),executables,environment)
            # Finished failed sources can supply a verified successful prefix.
            # completed_samples fails closed for any incompatible adopted stage.
            pending=[r for r in rows if r['sample_id'] not in complete]
            active_rows=pending[:args.batch_size] if args.batch else pending
            finalize=len(active_rows)==len(pending)
            plan_rows=rows if finalize else active_rows
            if finalize:
                for sample,items in complete.items():seed(invocation,sample,items)
            state['batch_progress']=dict(total=len(rows),completed=len(complete),
                scheduled=[r['sample_id'] for r in active_rows],remaining=len(pending),finalizing=finalize)
            save_json(root/'progress.json',state['batch_progress'])
        else:plan_rows=rows
        expected=[(stage,r['sample_id']) for r in plan_rows for stage in per_sample]+([('analysis','cohort')] if finalize else [])
        for kind in ('classification','binning'):
            for row in active_rows:retire_view(root,public_directory(kind,row['sample_id']))
        for kind in ('mash','network'):retire_view(root,kind)
        launcher=legacy.launcher_path().resolve()
        plan=dict(format=1,pipeline='split-classify-bin',entry_stage=args.entry_stage,root=str(root),args=vars(args),
            rows={r['sample_id']:r for r in plan_rows},finalize=finalize,raw_hashes=raw,previous=state['cache'],code=legacy.code_identity(),
            python=sys.executable,launcher=str(launcher),launcher_sha256=sha256(launcher),memory=memory,
            executables=executables,environment=environment,tool_hashes=tool_hashes,database_hashes=database_hashes)
        plan_path=invocation/'plan.json';save_json(plan_path,plan);plan_sha=sha256(plan_path)
        snakefile=invocation/'Snakefile';shutil.copyfile(Path(__file__).with_name('SplitDag.smk'),snakefile)
        command=[executable,'--snakefile',str(snakefile),'--directory',str(invocation),'--executor','local','--cores',str(args.cores),
            '--resources',f'mem_mb={args.memory_mb}','--set-resource-scopes','mem_mb=global','--scheduler','greedy','--keep-going',
            '--config',f'plan={plan_path}',f'plan_sha256={plan_sha}']
        state['scheduler_command']=command;save_json(state_path,state)
        rc=legacy.execute_scheduler(command,invocation)
        require(rc==0,f'Snakemake exited {rc}; see {invocation/"snakemake.stderr"}')
        require(legacy.code_identity()==plan['code'] and sha256(launcher)==plan['launcher_sha256'],'Release changed')
        require(sha256(snakefile)==plan['code']['SplitDag.smk'] and sha256(plan_path)==plan_sha,'Plan/rules changed')
        if args.entry_stage=='reads':verify_batch_input(args,root,source,digest,payload is not None)
        else:
            current,current_digest,_,_=input_rows(original,root)
            require(current==rows and current_digest==digest,'GFA cohort changed')
            selected=root/'manifests'/('bins_sources.json' if args.entry_stage=='bins' else 'assembly_samples.tsv')
            require(sha256(selected)==digest,'Input manifest changed')
            if args.entry_stage in {'assembly','classification'}:
                require(plan_source_context(source if args.input and source.is_dir() else None,rows,'bin' if args.entry_stage=='classification' else 'classify')==context_plan,'Source context changed')
        require(all(sha256(p)==h for values in raw.values() for p,h in values.items()),'Source inputs changed')
        require(environment_identity(executables)==environment,'Dependency environment changed during DAG')
        require(all(sha256(p)==h for p,h in {**tool_hashes,**database_hashes}.items()),'Tools/database changed')
        configuration_record(args)
    except (OSError,ValueError,TypeError,KeyError,EOFError,csv.Error,subprocess.SubprocessError,KeyboardInterrupt) as error:
        if isinstance(error,(legacy.SchedulerInterrupted,KeyboardInterrupt)):args._keep_dag_lock=True
        state['issues'].append(dict(severity='error',code='split_dag_failed',message=str(error)))
    for stage,sample in expected:
        try:
            path=legacy.task_path(invocation,stage,sample)
            require(path.is_file(),'Not executed because an upstream task failed')
            task=json.loads(path.read_text(encoding='utf-8'));state['decisions'].append(task)
            if task.get('item'):state['cache'][legacy.task_key(stage,sample)]=task['item']
            require(task['status']=='success',task.get('error','Worker incomplete'))
            require((invocation/'markers'/stage/(sample+'.done')).read_text(encoding='ascii').strip()==sha256(path),'Changed completion marker')
            validated(root,task['item'])
        except (OSError,ValueError,TypeError,KeyError) as error:
            state['issues'].append(dict(severity='error',code=stage+'_incomplete',sample_id=sample,message=str(error)))
    if not state['issues'] and finalize:
        try:
            item=state['cache']['analysis/cohort'];analysis=validated(root,item)
            preparation=[(s,k,state['cache'][legacy.task_key(k,s)]['directory'],validated(root,state['cache'][legacy.task_key(k,s)]))
                         for k,s in expected if k in {'qc','assemble'}]
            preparation.extend((p['sample_id'],p['stage'],c['directory'],{'outputs_sha256':p['outputs']})
                               for p,c in zip(context_plan,state.get('source_context',[])))
            publish_results(root,root/item['directory'],analysis,preparation)
            state['matrix']='results/cluster_isolate_bin_derived.tsv'
        except (OSError,ValueError,TypeError,KeyError) as error:
            state['issues'].append(dict(severity='error',code='publication_failed',message=str(error)))
    success=not state['issues']
    if state.get('batch_mode') and state.get('batch_progress'):
        done=set(complete)
        for row in active_rows:
            sample=row['sample_id']
            if all(any(t.get('stage')==stage and t.get('sample_id')==sample and t.get('status')=='success' for t in state['decisions']) for stage in per_sample):done.add(sample)
        state['batch_progress'].update(completed=len(done),remaining=len(rows)-len(done))
        save_json(root/'progress.json',state['batch_progress'])
    state.update(status=('success' if finalize else 'batch_complete') if success else 'failed',exit_code=0 if success else 2,finished_at=now())
    state['history'].append(dict(invocation=state['invocation'],status=state['status'],finished_at=state['finished_at']))
    save_json(invocation/'result.json',state);save_json(state_path,state)
    return success,state
