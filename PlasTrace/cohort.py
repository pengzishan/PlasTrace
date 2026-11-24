"""Shared Mash/network from verified standalone stage receipts; no reclassification."""
import json
import os
from pathlib import Path
from types import SimpleNamespace

from . import __version__
from .contracts import read_table,sha256,write_table
from .environment import changes
from .layout import paths,analysis_files
from .network import mash,network
from .reuse import checked_path,environment_identity,verify_outputs
from .run import require,save_json
from .scan import now
from .timeouts import stage_timeout


def shared_analysis(args,root,entries,previous=None):
    """Keep sample stages immutable; the cohort receipt owns only shared computation."""
    root=Path(root);out=Path(args.output)
    out.mkdir(parents=True,exist_ok=False)
    (out/'standard').mkdir();(out/'logs').mkdir()
    locations=paths(root,list(entries),out.name)
    locations['classification']={sample:stages['classify']['directory'] for sample,stages in entries.items() if 'classify' in stages}
    locations['binning']={sample:stages['bin']['directory'] for sample,stages in entries.items()}
    tables={n:[] for n in ('samples','bins','bin_nodes','predictions','nodes','stage_status','inputs','assemblies')}
    record=dict(status='running',exit_code=None,software_version=__version__,started_at=now(),finished_at=None,
        output_layout=2,artifact_root=str(root),stage_paths=locations,issues=[],commands=[],matrix=None,
        classification_binning_executed=False,sample_audits={},upstream_receipts={},argv=args.argv)
    save_json(out/'run.json',record)
    try:
        for sample,stages in entries.items():
            bfolder=checked_path(root,stages['bin']['directory'])
            br=json.loads((bfolder/'stage.json').read_text(encoding='utf-8'))
            cfolder=checked_path(root,stages['classify']['directory']) if 'classify' in stages else None
            cr=json.loads((cfolder/'stage.json').read_text(encoding='utf-8')) if cfolder else None
            if cr:
                require(br['classification_provenance']=='verified_dag_stage' and br['database_id']==cr['database_id'],
                        'Binning lacks the verified classification dependency')
            elif args.entry_stage=='classification':
                require(br['classification_provenance']=='external_history_unverified','External classification history was incorrectly certified')
            else:require(args.entry_stage=='bins' and br['stage']=='import_bins','Invalid imported candidate stage')
            record['upstream_receipts'][sample]={k:v['receipt_sha256'] for k,v in stages.items()}
            for name in tables:
                if name in {'inputs','assemblies'}:continue
                if name=='stage_status':
                    if cfolder:tables[name].extend(read_table(cfolder/'stage_status.tsv',name))
                    elif args.entry_stage=='classification':
                        tables[name].append(dict(sample_id=sample,stage='classify',status='imported',reason='external_history_unverified',
                            started_at=None,finished_at=None,exit_code=None))
                    tables[name].extend(read_table(bfolder/'stage_status.tsv',name))
                else:
                    rows=read_table(bfolder/'standard'/f'{name}.tsv',name)
                    if name=='samples' and cr:
                        require(all(r['species']==args.species for r in rows),'Mixed declared species')
                    if name=='bins' and cr:
                        require(all(r['classifier_version']=='1.0.1' and r['database_id']==cr['database_id'] for r in rows),
                                'Candidate classification provenance differs')
                    tables[name].extend(rows)
            if args.entry_stage!='bins':
                source=Path((cr or br)['input_gfa']);graph=(cfolder or bfolder)/'input.gfa';digest=sha256(graph)
                require((cr or br)['input_sha256'][str(source)]==digest and sha256(source)==digest,'Classified source graph changed')
                tables['inputs'].append(dict(sample_id=sample,role='gfa',absolute_path=str(source),size_bytes=source.stat().st_size,
                    sha256=digest,source_stage='assembly',source_run_id=None,selected=True))
                from_reads=args.entry_stage=='reads'
                tables['assemblies'].append(dict(sample_id=sample,fasta_path=None,gfa_path=str(graph),
                    assembler='Unicycler' if from_reads else None,assembler_version='0.5.1' if from_reads else None,
                    assembly_id='sha256:'+digest,validation_status='DAG_assembly_verified' if from_reads else 'Unicycler_format_checked_origin_not_verified'))
            record['sample_audits'][sample]={**br.get('output_facts',{}),**(cr or {}).get('output_facts',{})}
        for name,rows in tables.items():write_table(out/'standard'/f'{name}.tsv',name,rows)
        shared=dict(samples=str(out/'standard/samples.tsv'),bins=str(out/'standard/bins.tsv'),
                    stage_status=str(out/'standard/stage_status.tsv'),target='matrix',allow_partial=False,argv=args.argv)
        environment_before={}
        environment=environment_identity({'mash_executable':args.mash_executable},snapshot=environment_before)
        environment_before['identity']=environment
        save_json(out/'environment_before.json',environment_before)
        mash_identity=dict(inputs={k:sha256(v) for k,v in shared.items() if k in {'samples','bins','stage_status'}},
            k=args.k,sketch_size=args.sketch_size,threads=args.threads,executable=args.mash_executable,
            executable_sha256=sha256(args.mash_executable),environment=environment)
        record['mash_identity']=mash_identity
        reuse=None;reused_outputs=None;reused_receipt=None
        if previous and previous.get('status')=='success':
            try:
                folder=checked_path(root,previous['directory'])
                require(sha256(folder/'run.json')==previous['receipt_sha256'],'Changed old cohort receipt')
                old=json.loads((folder/'run.json').read_text(encoding='utf-8'))
                require(old.get('status')=='success' and old.get('mash_identity')==mash_identity,'Mash identity changed')
                require(all(v is not None for v in environment['tools'].values()),'Unmanaged Mash environment')
                reused_outputs={k:v for k,v in old['outputs_sha256'].items() if k.startswith(old['stage_paths']['mash']+'/')}
                require(reused_outputs,'Missing old native Mash outputs')
                verify_outputs(root,reused_outputs,list(reused_outputs))
                files=list(checked_path(root,old['stage_paths']['mash']).rglob('*'))
                require(not any(p.is_symlink() for p in files) and
                        {p.relative_to(root).as_posix() for p in files if p.is_file()}==set(reused_outputs),
                        'Unrecorded native Mash outputs')
                reused_receipt=(folder/'run.json',previous['receipt_sha256'])
                reuse=old['stage_paths']['mash']
            except (OSError,ValueError,KeyError,TypeError):
                reuse=None
        if reuse:
            locations['mash']=reuse
            record['mash_action']='reuse'
        else:
            env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
            ok,validation=mash(SimpleNamespace(**shared,output=str(root/locations['mash']),executable=args.mash_executable,
                k=args.k,sketch_size=args.sketch_size,threads=args.threads,timeout=stage_timeout(args,'mash'),process_env=env))
            require(ok,'Mash failed: '+str(validation['issues']))
            record['commands']=json.loads((root/locations['mash']/'stage.json').read_text(encoding='utf-8'))['commands']
            record['mash_action']='execute'
        mash_folder=root/locations['mash'];network_folder=root/locations['network']
        ok,validation=network(SimpleNamespace(**shared,output=str(network_folder),distances=str(mash_folder/'distances.tsv'),
            threshold=args.threshold,boundary=args.boundary,distance_origin='mash',mash_run=str(mash_folder),
            sample_audits=record['sample_audits']))
        require(ok,'Network failed: '+str(validation['issues']))
        environment_after={}
        actual=environment_identity({'mash_executable':args.mash_executable},snapshot=environment_after)
        environment_after['identity']=actual
        save_json(out/'environment_after.json',environment_after)
        save_json(out/'environment_diff.json',changes(environment_before,environment_after))
        require(actual==environment,'Mash dependency identity changed')
        if reuse:
            verify_outputs(root,reused_outputs,list(reused_outputs))
            require({p.relative_to(root).as_posix() for p in mash_folder.rglob('*') if p.is_file()}==set(reused_outputs),
                    'Reused Mash inventory changed during network computation')
            require(sha256(reused_receipt[0])==reused_receipt[1],'Reused cohort receipt changed during network computation')
        summary=['Separate classify/bin DAG -> shared Mash/network: PASS',
                 f'Samples: {len(entries)}; accepted bins: {len(tables["bins"])}',
                 'Mash action: '+record['mash_action'],'Predicted bins; no biological truth evaluation.']
        (out/'summary.txt').write_text('\n'.join(summary)+'\n',encoding='utf-8')
        record.update(status='success',exit_code=0,matrix=locations['network']+'/cluster_isolate_bin_derived.tsv',
                      distance_lineage='verified_native_mash' if tables['bins'] else 'verified_empty_cohort')
    except (OSError,ValueError,KeyError,TypeError) as error:
        record.update(status='failed',exit_code=2,matrix=None)
        record['issues'].append(dict(severity='error',code='shared_analysis_failed',message=str(error)))
    record['finished_at']=now()
    record['outputs_sha256']={p.relative_to(root).as_posix():sha256(p) for p in analysis_files(root,out,locations)}
    save_json(out/'run.json',record)
    return record['status']=='success',record
