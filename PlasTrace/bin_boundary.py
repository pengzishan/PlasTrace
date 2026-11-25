"""Audited handling of empty classifications and gplasCC 1.0.1 no-walk output.

Native assignments and files are immutable. Missing scores may only be recovered
from a verified classification/GFA in the known all-Unbinned no-walk branch.
Unreported candidates remain explicitly unresolved; no new bins are inferred.
"""
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path
import shutil
import statistics

from .run import binning_contract, native_table, require, fasta_records

NO_WALKS = (
    "gplas couldn't find any walks connecting plasmid-predicted nodes",
    "gplas bold mode couldn't find any walks connecting plasmid-predicted nodes",
)
NO_INITIAL_SEEDS = "There are no suitable plasmids to initiate a random walk. gplas can't do anything"


def no_initial_seed_products(native, nodes, raw, args, native_exit, *, confirmed=False):
    """Certify only gplas1.0.1's observed pre-walk exit, retaining all candidates.

    Recompute its graph repeat partition and eligible seeds from immutable GFA
    and classifications. An arbitrary nonzero exit can never become success.
    No native assignment table or candidate FASTA is fabricated.
    """
    native = Path(native)
    if native_exit != 255:return None
    if not confirmed:
        stdout, stderr = native/'logs/bin.stdout', native/'logs/bin.stderr'
        if not stdout.is_file() or NO_INITIAL_SEEDS not in stdout.read_text(encoding='utf-8',errors='replace').splitlines():
            return None
        text = stdout.read_text(encoding='utf-8',errors='replace')
        require('Checking prediction file.............................. completed!' in text and
                'Processing input data................................. completed!' in text,
                'No-seed exit lacks completed native input checks')
        require(stderr.is_file() and not stderr.read_text(encoding='utf-8',errors='replace').strip(),
                'No-seed exit has additional native stderr; cannot certify')
    require(not (native/'results').exists() and not (native/'walks').exists(),
            'No-seed exit contains unexpected walk/final assignment outputs')
    coverage = native/'coverage'
    initialize = coverage/'sample_initialize_nodes.tab'
    require(initialize.is_file() and initialize.stat().st_size == 0,
            'No-seed exit requires an empty native initialization-node file')
    require(fasta_records(native/'gplas_input/sample_raw_nodes.fasta') ==
            {name:seq for name,(_,seq) in nodes.items()}, 'No-seed extracted sequences differ from GFA')
    by_number = {number:name for name,(number,_) in nodes.items()}
    outgoing, incoming, expected_links = defaultdict(set), defaultdict(set), []
    for line in (native/'input.gfa').read_text(encoding='utf-8').splitlines():
        if not line.startswith('L\t'):continue
        fields = line.split('\t');require(len(fields)>=6,'Malformed no-seed GFA link')
        a, sa, b, sb = fields[1:5]
        require(a in by_number and b in by_number and sa in '+-' and sb in '+-', 'Unknown no-seed graph link')
        for left,right in ((a+sa,b+sb),(b+('+' if sb=='-' else '-'),a+('+' if sa=='-' else '-'))):
            expected_links.append((left,'to',right));outgoing[left].add(right);incoming[right].add(left)
    actual_links = [tuple(line.split('\t')) for line in (coverage/'sample_clean_links.tab').read_text().splitlines()]
    require(Counter(actual_links)==Counter(expected_links),'No-seed cleaned graph links differ from GFA')
    graph_repeats = {node[:-1] for node in outgoing if len(outgoing[node])>1 or len(incoming[node])>1}
    expected_repeat_rows = {node:(len(outgoing[node]),len(incoming[node])) for node in outgoing
                            if len(outgoing[node])>1 or len(incoming[node])>1}
    repeat_rows = native_table(coverage/'sample_repeats_graph.tab',['number','outdegree','indegree'],['number'])
    require({r['number']:(int(r['outdegree']),int(r['indegree'])) for r in repeat_rows}==expected_repeat_rows,
            'No-seed graph repeat degrees differ from GFA')
    columns = ['number','Contig_name','length','Contig_length','coverage',
               'Prob_Chromosome','Prob_Plasmid','Prediction']
    clean = native_table(coverage/'sample_clean_prediction.tab',columns,['number'])
    repeats = native_table(coverage/'sample_clean_repeats.tab',columns,['number'])
    for row in clean+repeats:
        name=row['Contig_name'];require(name in raw and name in nodes,'Unknown no-seed prediction node')
        number,seq=nodes[name]
        require(row['number']==number and int(row['length'])==int(row['Contig_length'])==len(seq),
                'No-seed prediction identity/length differs')
        require(float(row['Prob_Chromosome'])==float(raw[name]['chromosome_fraction']) and
                float(row['Prob_Plasmid'])==float(raw[name]['plasmid_fraction']) and
                row['Prediction']==('Chromosome' if raw[name]['final_classification']=='chromosome' else 'Plasmid'),
                'No-seed native classification differs')
        require(math.isclose(float(row['coverage']),float(name.rsplit('_dp:f:',1)[1]),rel_tol=1e-12),
                'No-seed coverage differs from GFA')
    clean_names={r['Contig_name'] for r in clean};repeat_names={r['Contig_name'] for r in repeats}
    require(not clean_names & repeat_names and clean_names | repeat_names == set(raw),
            'No-seed prediction partition is incomplete')
    expected_repeat_ids={number for name,(number,_) in nodes.items() if name in raw and number in graph_repeats}
    require({r['number'] for r in repeats}==expected_repeat_ids,'No-seed repeat partition differs from graph')
    repeat_ids=(coverage/'sample_repeat_nodes.tab').read_text().splitlines()
    require(len(repeat_ids)==len(set(repeat_ids)) and set(repeat_ids)==expected_repeat_ids,
            'No-seed native repeat list differs')
    require(not [r for r in clean if float(r['Prob_Plasmid'])>=args.bin_threshold and int(r['Contig_length'])>500],
            'No-seed exit contradicts eligible random-walk seeds')
    isolated = native_table(coverage/'sample_isolated_nodes.tab',columns,['number'])
    isolated_ids={nodes[name][0] for name in raw if nodes[name][0] not in {n[:-1] for n in outgoing}
                  and float(raw[name]['plasmid_fraction'])>=args.bin_threshold}
    require({r['number'] for r in isolated}==isolated_ids and not isolated_ids,
            'No-seed exit cannot certify unprocessed isolated candidates')
    deviations=[float(r['coverage']) for r in clean if float(r['Prob_Chromosome'])>0.7 and int(r['Contig_length'])>1000]
    require(len(deviations)>=2 and math.isclose(float((coverage/'sample_estimation.txt').read_text()),
            statistics.stdev(deviations),rel_tol=1e-10,abs_tol=1e-12),'No-seed coverage estimate differs')
    dispositions=repeat_dispositions(native,nodes,raw)
    candidates={n for n,r in raw.items() if r['final_classification']!='chromosome'}
    require(candidates,'No-seed exit cannot stand in for absent classifications')
    unresolved=[]
    for name in sorted(candidates):
        require(name in dispositions or float(raw[name]['plasmid_fraction'])<args.bin_threshold,
                'No-seed candidate lacks a verified exclusion')
        unresolved.append(dict(node_id=nodes[name][0],contig_name=name,length_bp=len(nodes[name][1]),
            raw_classification=raw[name]['final_classification'],
            native_disposition=dispositions.get(name,'below_binner_threshold')))
    return [],[],dict(groups=[],raw_label_counts=dict(Counter(r['final_classification'] for r in raw.values())),
        extra_fasta_ignored=[],outcome='completed_with_unresolved_candidates',native_bin_executed=True,
        native_exit_code=255,native_termination_reason='no_suitable_random_walk_initial_nodes',
        classification_candidate_count=len(candidates),unresolved_candidates=unresolved,recovered_fields=[],
        no_initial_seed_compatibility_applied=True,
        completion_reason=f'Classification found {len(candidates)} plasmid-associated contigs, but no eligible walk seed. No candidate bins were reconstructed. Contig dispositions were recorded. This result does not establish the absence of plasmids.')


def no_candidates(raw):
    # Raw uncertainty is exported as Plasmid for gplas: it must not be skipped.
    return bool(raw) and all(r['final_classification'] == 'chromosome' for r in raw.values())


def repeat_dispositions(native, nodes, raw):
    """Account for gplas repeats outside its final plasmid assignment table.

    Evidence must agree with the original graph and classification. A repeat
    without a final assignment remains unresolved; no bin is inferred for it.
    """
    native = Path(native)
    clean_path = native/'coverage/sample_clean_repeats.tab'
    chromosome_path = native/'results/sample_chromosome_repeats.tab'
    chromosomes = (native_table(chromosome_path, ['number', 'Bin'], ['number'])
                   if chromosome_path.is_file() else [])
    if not clean_path.is_file():
        require(not chromosomes, 'Chromosome repeats lack native repeat evidence')
        return {}
    clean = native_table(clean_path,
        ['number', 'Contig_name', 'length', 'Contig_length', 'Prob_Chromosome', 'Prob_Plasmid'], ['number'])
    if not clean:
        require(not chromosomes, 'Chromosome repeats lack native repeat evidence')
        return {}
    repeat_file = native/'coverage/sample_repeat_nodes.tab'
    require(repeat_file.is_file(), 'Missing native repeat-node list')
    repeat_ids = repeat_file.read_text(encoding='utf-8').splitlines()
    require(all(n and n.isdigit() for n in repeat_ids) and len(repeat_ids) == len(set(repeat_ids)),
            'Malformed native repeat-node list')
    by_number = {number: name for name, (number, _) in nodes.items()}
    evidence = {}
    for row in clean:
        number = row['number']
        require(number in by_number and number in repeat_ids, 'Repeat lacks graph/repeat-node evidence')
        name = by_number[number]
        require(name in raw and row['Contig_name'] == name, 'Repeat identity mismatch')
        require(int(row['length']) == int(row['Contig_length']) == len(nodes[name][1]), 'Repeat length mismatch')
        require(float(row['Prob_Chromosome']) == float(raw[name]['chromosome_fraction'])
                and float(row['Prob_Plasmid']) == float(raw[name]['plasmid_fraction']),
                'Repeat classification scores changed')
        evidence[number] = name
    assigned = set()
    for row in chromosomes:
        require(row['Bin'] == 'Chromosome' and row['number'] in evidence,
                'Invalid native chromosome-repeat assignment')
        assigned.add(evidence[row['number']])
    return {name: ('native_chromosome_repeat' if name in assigned else 'native_repeat_unassigned')
            for name in evidence.values()}


def products(native, nodes, raw, args, sample, assembly, run_id, database_id,
             *, classifier_version='1.0.1', confirmed_no_walks=False,
             no_initial_seed_exit=None, confirmed_no_initial_seeds=False):
    native = Path(native)
    empty = no_initial_seed_products(native,nodes,raw,args,no_initial_seed_exit,confirmed=confirmed_no_initial_seeds)
    if empty is not None:return empty
    candidates = {n for n, r in raw.items() if r['final_classification'] != 'chromosome'}
    if no_candidates(raw):
        require(not (native/'results').exists(), 'Unexpected native results for a skipped zero-candidate bin stage')
        return [], [], dict(groups=[], raw_label_counts={'chromosome': len(raw)},
            extra_fasta_ignored=[], outcome='no_plasmid_candidates', native_bin_executed=False,
            classification_candidate_count=0, unresolved_candidates=[], recovered_fields=[],
            completion_reason='Classification found no candidates for binning. The binning step was skipped. This result does not establish the absence of plasmids.')

    folder = native/'results'
    detail = native_table(folder/'sample_results.tab',
        ['Contig_name', 'number', 'length', 'Bin', 'Prediction', 'Prob_Chromosome', 'Prob_Plasmid'],
        ['Contig_name', 'Bin'])
    log = native/'logs/bin.stdout'
    text = log.read_text(encoding='utf-8', errors='replace') if log.is_file() else ''
    known = bool(detail) and all(r['Bin'] == 'Unbinned' for r in detail) and (confirmed_no_walks or all(s in text for s in NO_WALKS))
    recovered = []
    if known:
        # A separate normalized view keeps the author's original bytes intact.
        target = native/'normalized_no_walks'
        target.mkdir(exist_ok=True)
        for row in detail:
            name = row['Contig_name']
            require(name in candidates and name in nodes and row['Prediction'] == 'Plasmid',
                    'Unknown/non-plasmid node in native no-walk output')
            number, seq = nodes[name]
            require(row['number'] == number and int(row['length']) == len(seq),
                    'No-walk node ID/length changed')
            for key, source in [('Prob_Chromosome', 'chromosome_fraction'), ('Prob_Plasmid', 'plasmid_fraction')]:
                value = raw[name][source]
                if row[key] == '':
                    row[key] = value
                    recovered.append(dict(node_id=number, field=key, value=value,
                                          source='verified_classification_input'))
            if 'coverage' in row:
                value = float(name.rsplit('_dp:f:', 1)[1])
                require(math.isfinite(value) and value > 0, 'Invalid original GFA coverage')
                if row['coverage'] == '':
                    row['coverage'] = str(value)
                    recovered.append(dict(node_id=number, field='coverage', value=value, source='verified_input_gfa'))
                else:
                    require(abs(float(row['coverage'])-value) <= .0051, 'No-walk coverage changed')
            shutil.copyfile(folder/f"sample_bin_{row['Bin']}.fasta", target/f"sample_bin_{row['Bin']}.fasta")
        with (target/'sample_results.tab').open('w', encoding='utf-8', newline='') as h:
            w = csv.DictWriter(h, fieldnames=list(detail[0]), delimiter='\t', lineterminator='\n')
            w.writeheader(); w.writerows(detail)
        shutil.copyfile(folder/'sample_bins.tab', target/'sample_bins.tab')
        contract_folder = target
    else:
        contract_folder = folder

    bins, links, audit = binning_contract(contract_folder, nodes, raw, args, sample,
        assembly, run_id, database_id, classifier_version=classifier_version, allow_empty=known)
    # Candidate accounting distinguishes unresolved material from no predictions.
    by_name = {r['Contig_name']: r for r in detail}
    repeats = repeat_dispositions(native, nodes, raw)
    unresolved = []
    for name in sorted(candidates):
        row = by_name.get(name)
        if row is None:
            below_threshold = float(raw[name]['plasmid_fraction']) < args.bin_threshold
            require(name in repeats or known or below_threshold, 'Plasmid candidate missing from final native assignment: '+name)
            disposition = (repeats[name] if name in repeats else
                           'below_binner_threshold' if below_threshold else 'not_reported_by_native_no_walk_output')
        elif row['Bin'] in {'Unbinned', 'Repeat_like'}:
            disposition = row['Bin']
        else:
            continue
        unresolved.append(dict(node_id=nodes[name][0], contig_name=name, length_bp=len(nodes[name][1]),
            raw_classification=raw[name]['final_classification'], native_disposition=disposition))
    # Return native paths, even if a normalized view was used for validation.
    for row in bins:
        row['fasta_path'] = str(folder/Path(row['fasta_path']).name)
    note = None
    if unresolved:
        note = (f'{len(unresolved)} plasmid-associated contigs were left outside the candidate bins. Unbinned contigs and contigs absent from the binner output were recorded separately. '
                'A matrix value of 0 indicates that no candidate in that cluster was recovered. It does not establish the absence of plasmids.')
    chromosome_count = sum(r['native_disposition'] == 'native_chromosome_repeat' for r in unresolved)
    repeat_count = sum(r['native_disposition'] == 'native_repeat_unassigned' for r in unresolved)
    if chromosome_count or repeat_count:
        note = (f'{len(unresolved)} contigs identified during classification were left outside the candidate bins. The binner classified {chromosome_count} as chromosome-associated repeats, and '
                f'left {repeat_count} repeats unassigned. Dispositions were recorded separately with the original classification labels. A matrix value of 0 does not establish the absence of plasmids.')
    audit.update(outcome='completed_with_unresolved_candidates' if unresolved else 'recovered_bins',
        native_bin_executed=True, classification_candidate_count=len(candidates),
        unresolved_candidates=unresolved, recovered_fields=recovered, completion_reason=note,
        no_walk_compatibility_applied=known)
    return bins, links, audit
