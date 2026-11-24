"""First installation for PlasTrace; no biological analysis is performed."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
import urllib.parse
from uuid import uuid4

SOURCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE))
from PlasTrace import __version__
from PlasTrace.reads import TRIM_GALORE_VERSION
from PlasTrace.release import stage, verify

INSTALL_THREAD_ENV = {key:'1' for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS',
                                        'MKL_NUM_THREADS','NUMEXPR_NUM_THREADS')}
NETWORK_KEYS = {'CONDA_REMOTE_CONNECT_TIMEOUT_SECS','CONDA_REMOTE_READ_TIMEOUT_SECS',
                'CONDA_REMOTE_MAX_RETRIES','PIP_DEFAULT_TIMEOUT','PIP_RETRIES',
                'PlasTrace_INSTALL_NETWORK_ATTEMPTS','PlasTrace_INSTALL_NETWORK_RETRY_DELAY'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path, algorithm='sha256'):
    result = hashlib.new(algorithm)
    with Path(path).open('rb') as stream:
        while chunk := stream.read(1024*1024):
            result.update(chunk)
    return result.hexdigest()


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name+'.'+uuid4().hex+'.tmp')
    temp.write_text(json.dumps(value,ensure_ascii=False,indent=2)+'\n',encoding='utf-8',newline='\n')
    temp.replace(path)


def package_source(value):
    parsed = urllib.parse.urlsplit(value)
    require(parsed.scheme == 'https' and parsed.hostname and not parsed.username and not parsed.password and
            not parsed.query and not parsed.fragment and not any(c.isspace() for c in value),
            'Package source URLs must use HTTPS and contain no credentials, query or fragment')
    return value.rstrip('/')


def network_policy(source=SOURCE, environment=None):
    """Shared with install.sh; no changes to user-wide Conda or pip settings."""
    environment = os.environ if environment is None else environment
    result = {}
    for line in (Path(source)/'resources/install-network.env').read_text(encoding='utf-8').splitlines():
        if not line or line.startswith('#'):
            continue
        key, separator, default = line.partition('=')
        require(separator and key in NETWORK_KEYS and key not in result and re.fullmatch('[0-9]+',default),
                'Invalid installation network setting: '+key)
        value = environment.get(key) or default
        positive = key in {'CONDA_REMOTE_CONNECT_TIMEOUT_SECS','CONDA_REMOTE_READ_TIMEOUT_SECS',
                           'PIP_DEFAULT_TIMEOUT','PlasTrace_INSTALL_NETWORK_ATTEMPTS'}
        require(re.fullmatch('[0-9]+',value) is not None and int(value) >= (1 if positive else 0),
                'Invalid installation network value: '+key)
        result[key] = str(int(value))
    require(set(result) == NETWORK_KEYS,'Incomplete installation network settings')
    return result


def transient_network_failure(output, source=SOURCE):
    permanent = (Path(source)/'resources/install-permanent-errors.txt').read_text(encoding='utf-8').splitlines()
    if any(re.search(pattern,output,re.IGNORECASE) for pattern in permanent if pattern):return False
    patterns = (Path(source)/'resources/install-network-errors.txt').read_text(encoding='utf-8').splitlines()
    return any(re.search(pattern,output,re.IGNORECASE) for pattern in patterns if pattern)


def bundled_requirements(source, requested):
    """Resolve pinned requirements to checked, bundled wheels; never build them."""
    folder = Path(source)/'resources/wheelhouse'
    document = json.loads((folder/'manifest.json').read_text(encoding='utf-8'))
    require(document.get('format') == 1, 'Unsupported bundled wheel manifest')
    rows = document.get('wheels', [])
    require(isinstance(rows, list), 'Invalid bundled wheel manifest')
    indexed = {}
    for row in rows:
        key = row['requirement'].casefold()
        require(key not in indexed, 'Duplicate bundled wheel requirement')
        indexed[key] = row
    result = []
    for requirement in requested:
        row = indexed.get(requirement.casefold())
        require(row is not None, 'Missing bundled wheel for '+requirement)
        name = row['filename']
        require(isinstance(name,str) and Path(name).name == name and '/' not in name and '\\' not in name
                and name.endswith('-py3-none-any.whl'), 'Invalid bundled wheel filename')
        path = (folder/name).resolve()
        require(path.is_relative_to(folder.resolve()) and path.is_file(), 'Bundled wheel not found: '+name)
        require(path.stat().st_size == row['bytes'] and digest(path) == row['sha256'],
                'Bundled wheel integrity check failed: '+name)
        result.append(dict(requirement=requirement,path=str(path),sha256=row['sha256']))
    return result


def validate_prefix(prefix):
    prefix = Path(prefix).expanduser().resolve()
    require(all(Path(str(prefix)+f'.{n}.cf').is_file() and Path(str(prefix)+f'.{n}.cf').stat().st_size > 0
                for n in (1,2,3)), 'Database prefix requires nonempty .1.cf, .2.cf and .3.cf files: '+str(prefix))
    return prefix


def provider_metadata(database, opener=urllib.request.urlopen):
    url = 'https://zenodo.org/api/records/'+database['record']
    request = urllib.request.Request(url,headers={'User-Agent':'PlasTrace/'+__version__})
    with opener(request, timeout=60) as response:
        document = json.load(response)
    matches = [f for f in document['files'] if f['key'] == database['archive']]
    require(len(matches) == 1, 'Official record does not contain the expected database archive')
    item = matches[0]
    algorithm, _, checksum = item['checksum'].partition(':')
    require(algorithm in {'md5','sha256'} and re.fullmatch('[0-9a-f]+',checksum) is not None,
            'Official database checksum is missing or invalid')
    require(len(checksum) == {'md5':32,'sha256':64}[algorithm] and int(item['size']) > 0,
            'Official database checksum or size is invalid')
    return dict(record_url='https://zenodo.org/records/'+database['record'],
                url='https://zenodo.org/records/'+database['record']+'/files/'+database['archive']+'?download=1',
                bytes=int(item['size']),algorithm=algorithm,checksum=checksum,checksum_source='official_record')


def download(url, destination, expected, opener=urllib.request.urlopen):
    """Resume interrupted downloads, then verify provider size and checksum."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True,exist_ok=True)
    if destination.is_file():
        require(destination.stat().st_size == expected['bytes'] and digest(destination,expected['algorithm']) == expected['checksum'],
                'Existing database archive differs from the official record: '+str(destination))
        return destination
    partial = destination.with_name(destination.name+'.part')
    offset = partial.stat().st_size if partial.exists() else 0
    require(offset <= expected['bytes'], 'Partial database download exceeds the official size')
    if offset != expected['bytes']:
        headers = {'User-Agent':'PlasTrace/'+__version__}
        if offset:
            headers['Range'] = 'bytes='+str(offset)+'-'
        with opener(urllib.request.Request(url,headers=headers),timeout=120) as response:
            resumed = offset and getattr(response,'status',None) == 206
            if resumed:
                require(response.headers.get('Content-Range','').startswith('bytes '+str(offset)+'-'),
                        'Unexpected database download range')
            with partial.open('ab' if resumed else 'wb') as output:
                shutil.copyfileobj(response,output,length=1024*1024)
    require(partial.stat().st_size == expected['bytes'], 'Database download incomplete; rerun installation to resume')
    if digest(partial,expected['algorithm']) != expected['checksum']:
        bad = partial.with_name(partial.name+'.invalid-'+uuid4().hex)
        partial.rename(bad)
        raise ValueError('Database checksum mismatch; invalid download retained as '+str(bad))
    partial.rename(destination)
    return destination


def extract_indexes(archive, destination, basename):
    """Write only the three known index files; never extract links or paths."""
    destination = Path(destination)
    require(not destination.exists(), 'Database destination already exists: '+str(destination))
    destination.parent.mkdir(parents=True,exist_ok=True)
    pending = Path(tempfile.mkdtemp(prefix='.indexes-',dir=destination.parent))
    wanted = {basename+f'.{n}.cf' for n in (1,2,3)}
    found, hashes = set(), {}
    try:
        with tarfile.open(archive,'r:gz') as source:
            for member in source:
                path = PurePosixPath(member.name)
                require(not path.is_absolute() and '..' not in path.parts and '\\' not in member.name,
                        'Unsafe database archive member')
                require(member.isfile() or member.isdir(), 'Unsupported database archive member type')
                if not member.isfile() or path.name not in wanted:
                    continue
                require(path.name not in found and member.size > 0, 'Duplicate or empty database index')
                found.add(path.name)
                h = hashlib.sha256(); written = 0
                with source.extractfile(member) as input_file, (pending/path.name).open('xb') as output:
                    while chunk := input_file.read(1024*1024):
                        output.write(chunk);h.update(chunk);written += len(chunk)
                require(written == member.size, 'Truncated database index')
                hashes[path.name] = dict(bytes=written,sha256=h.hexdigest())
        require(found == wanted, 'Database archive omits required index files')
        save(pending/'database_files.json',hashes)
        pending.rename(destination)
    except BaseException:
        # An incomplete owned staging directory is retained for diagnosis.
        raise
    return validate_prefix(destination/basename), hashes


def plan(args, source=SOURCE):
    source, prefix = Path(source).resolve(), Path(args.prefix).expanduser().resolve()
    require(prefix != prefix.parent and prefix != Path.home().resolve(), 'Choose a dedicated installation directory')
    require(not prefix.is_relative_to(source) and not source.is_relative_to(prefix),
            'Keep installation separate from the downloaded source directory')
    require(not Path(args.bin_dir).expanduser().resolve().is_relative_to(source),
            'Keep the command directory outside the downloaded source directory')
    specs = json.loads((source/'resources/environments.json').read_text(encoding='utf-8'))
    channel_base = package_source(args.channel_base) if args.channel_base else None
    pip_index = package_source(args.pip_index_url) if args.pip_index_url else None
    if channel_base:
        specs['channels'] = [channel_base+'/'+channel for channel in specs['channels']]
    registry = json.loads((source/'resources/databases.json').read_text(encoding='utf-8'))['databases']
    require(not args.archive_md5 or args.database_archive, '--archive-md5 requires --database-archive')
    if args.reuse_config:
        require(not (args.database or args.database_prefix or args.database_archive or args.archive_md5 or channel_base or pip_index),
                '--reuse-config already selects tools and database; omit new-database and environment-preparation options')
        require(Path(args.reuse_config).expanduser().is_file(), 'Existing configuration not found')
        database = None
    else:
        database = args.database or 'General'
        require(database in registry, 'Unknown database; choose one of: '+', '.join(registry))
    pip_inputs = {} if args.reuse_config else {
        name:bundled_requirements(source,spec['pip'])
        for name,spec in specs['environments'].items() if spec.get('pip')}
    return dict(application='PlasTrace',version=__version__,platform='Linux x86_64',prefix=str(prefix),
        mode='reuse' if args.reuse_config else 'fresh',
        reuse_config=str(Path(args.reuse_config).expanduser().resolve()) if args.reuse_config else None,
        manager=args.manager,environment_specs=specs if not args.reuse_config else None,
        channel_base=channel_base,pip_index_url=pip_index,
        installation_network=network_policy(source) if not args.reuse_config else None,
        dependency_installation=dict(strategy='bundled_wheels',only_binary=True,inputs=pip_inputs)
                                if not args.reuse_config else None,
        database=database,database_prefix=str(validate_prefix(args.database_prefix)) if args.database_prefix else None,
        database_metadata=registry[database] if database else None,
        bin_directory=str(Path(args.bin_dir).expanduser().resolve()),
        stages=['prepare environments','prepare database','install application','configure default entry','check entry']
               if not args.reuse_config else ['verify existing configuration','install application','configure default entry','check entry'],
        analysis_executed=False)


def run_command(argv, log, env=None, *, network=False):
    command = list(map(str,argv))
    attempts = int(env['PlasTrace_INSTALL_NETWORK_ATTEMPTS']) if network else 1
    delay = int(env['PlasTrace_INSTALL_NETWORK_RETRY_DELAY']) if network else 0
    folder = Path(log).parent/'commands';folder.mkdir(exist_ok=True)
    for attempt in range(1,attempts+1):
        # Reuse only the environment this same managed installation just created.
        if network and len(command)>1 and command[1]=='create' and '--prefix' in command:
            prefix = Path(command[command.index('--prefix')+1])
            if (prefix/'conda-meta').is_dir():command[1]='install'
        detail = folder/(uuid4().hex+'-attempt-'+str(attempt)+'.log')
        started = time.monotonic()
        timestamp = datetime.now(timezone.utc).isoformat(timespec='seconds')
        with Path(log).open('ab') as stream, detail.open('xb') as output:
            stream.write(('\n['+timestamp+'] attempt='+str(attempt)+'/'+str(attempts)+' $ '+
                          shlex.join(command)+'\n').encode('utf-8'));stream.flush()
            result = subprocess.run(command,stdout=output,stderr=output,env=env)
            output.flush()
            stream.write(detail.read_bytes())
            stream.write(('\n[command finished] exit='+str(result.returncode)+' elapsed_seconds='+
                          str(round(time.monotonic()-started,2))+' output='+str(detail)+'\n').encode('utf-8'))
        if result.returncode == 0:return
        text = detail.read_text(encoding='utf-8',errors='replace')
        if attempt < attempts and transient_network_failure(text):
            message = 'Temporary network error; retrying installation download ('+str(attempt+1)+'/'+str(attempts)+').'
            print(message+' Log: '+str(log),file=sys.stderr,flush=True)
            with Path(log).open('a',encoding='utf-8') as stream:
                stream.write('[network retry] next_attempt='+str(attempt+1)+' delay_seconds='+str(delay)+'\n')
            time.sleep(delay)
        else:
            print(text,file=sys.stderr,end='' if text.endswith('\n') else '\n',flush=True)
            raise ValueError('Installation command failed (exit '+str(result.returncode)+', attempt '+str(attempt)+
                             '/'+str(attempts)+'); see '+str(detail)+' and '+str(log))


def owned_entry(path, text):
    path = Path(path)
    if path.exists() or path.is_symlink():
        require(path.is_file() and 'PlasTrace managed entry' in path.read_text(encoding='utf-8'),
                'Existing command preserved; choose another --bin-dir: '+str(path))
    path.parent.mkdir(parents=True,exist_ok=True)
    temp = path.with_name(path.name+'.'+uuid4().hex+'.tmp')
    temp.write_text(text,encoding='utf-8',newline='\n');temp.chmod(0o755);temp.replace(path)


def check_tool_version(key, executable, expected, env, log):
    """Keep the native failure evidence before accepting or rejecting a tool."""
    argv = [str(executable),'--version']
    started = time.monotonic()
    evidence = dict(tool=key,argv=argv,expected=expected,
                    started_at=datetime.now(timezone.utc).isoformat(timespec='seconds'),
                    hostname=socket.gethostname(),
                    environment={key:env.get(key) for key in (*INSTALL_THREAD_ENV,'PYTHONNOUSERSITE')})
    detail = Path(log).parent/'tool-checks'/(key+'.json')
    evidence['status'] = 'running'
    save(detail,evidence)
    with Path(log).open('ab') as stream:
        stream.write(('\n[tool version check started] '+json.dumps(evidence,ensure_ascii=False)+'\n').encode('utf-8'))
    def output_text(value):
        return value.decode('utf-8',errors='replace') if isinstance(value,bytes) else (value or '')
    try:
        result = subprocess.run(argv,capture_output=True,env=env,timeout=60,check=False)
        evidence.update(exit_code=result.returncode,stdout=output_text(result.stdout),stderr=output_text(result.stderr))
    except subprocess.TimeoutExpired as error:
        evidence.update(exit_code=None,timed_out=True,stdout=output_text(error.stdout),
                        stderr=output_text(error.stderr)+'\nVersion probe timed out after 60 seconds.')
    except OSError as error:
        evidence.update(exit_code=None,stdout='',stderr=str(error))
    evidence['elapsed_seconds'] = round(time.monotonic()-started,2)
    combined = evidence['stdout']+evidence['stderr']
    passed = evidence['exit_code'] == 0 and re.search(r'(?<![\d.])'+re.escape(expected)+r'(?![\d.])',combined)
    evidence['status'] = 'passed' if passed else 'failed'
    save(detail,evidence)
    with Path(log).open('ab') as stream:
        stream.write(('\n[tool version check] '+json.dumps(evidence,ensure_ascii=False,indent=2)+'\n').encode('utf-8'))
    require(passed,'Installed tool version check failed: '+key+' (exit '+str(evidence['exit_code'])+
            '); see '+str(detail)+' and '+str(log)+'\n'+combined[-2000:])
    return dict(expected=expected,exit_code=0,output=combined[:2000],evidence_file=str(detail))


def install(args, source=SOURCE, system=None):
    result = plan(args,source)
    if args.plan:
        return result
    require((system or platform.system()) == 'Linux', 'The installer targets Linux x86_64')
    source, prefix = Path(source).resolve(), Path(result['prefix'])
    require(platform.machine() in {'x86_64','AMD64'}, 'The installer targets x86_64')
    manifest = verify(source)
    require(manifest['version'] == __version__ and 'revision' not in manifest, 'Source is not the named release')
    result['installation_build'] = manifest.get('installation_build')
    marker = prefix/'installation-plan.json'
    if prefix.exists() and any(prefix.iterdir()) and not marker.exists():
        bootstrap_marker = prefix/'.PlasTrace-installer'
        require(bootstrap_marker.is_file() and bootstrap_marker.read_text().strip() == 'PlasTrace '+__version__ and
                set(p.name for p in prefix.iterdir()) <= {'bootstrap','package-cache','environments','logs','.PlasTrace-installer'},
                'Installation prefix contains unmanaged files; choose a separate directory')
    if marker.exists():
        previous = json.loads(marker.read_text(encoding='utf-8'))
        require(previous['application'] == 'PlasTrace' and previous['version'] == __version__ and
                previous['mode'] == result['mode'], 'Existing installation belongs to a different setup')
    prefix.mkdir(parents=True,exist_ok=True)
    save(marker,result)
    (prefix/'logs').mkdir(exist_ok=True)
    log = prefix/'logs/install.log'
    environment_records = {}
    if args.reuse_config:
        config_path = Path(result['reuse_config'])
        python = str(Path(sys.executable).resolve())
    else:
        manager = args.manager or next((shutil.which(n) for n in ('micromamba','mamba','conda') if shutil.which(n)),None)
        require(manager is not None, 'Use install.sh or provide --manager')
        env = os.environ.copy();env['MAMBA_ROOT_PREFIX'] = str(prefix/'package-cache')
        env.update(PYTHONNOUSERSITE='1',PYTHONDONTWRITEBYTECODE='1',
                   PIP_NO_INPUT='1',PIP_DISABLE_PIP_VERSION_CHECK='1')
        env.update(INSTALL_THREAD_ENV)
        env.update(result['installation_network'])
        specs = result['environment_specs']
        for name, spec in specs['environments'].items():
            print('Preparing '+name+' environment...',file=sys.stderr if args.json else sys.stdout,flush=True)
            target = prefix/'environments'/name
            action = 'install' if (target/'conda-meta').is_dir() else 'create'
            argv = [manager,action,'-y','--prefix',str(target),'--override-channels']
            for channel in specs['channels']:argv.extend(['-c',channel])
            argv.extend(spec['packages'])
            if not (name == 'runtime' and args.runtime_prepared):
                run_command(argv,log,env,network=True)
            if spec.get('pip'):
                inputs = result['dependency_installation']['inputs'][name]
                print('Installing bundled dependency wheels: '+', '.join(i['requirement'] for i in inputs),
                      file=sys.stderr if args.json else sys.stdout,flush=True)
                pip_command = [str(target/'bin/python'),'-I','-B','-u','-m','pip','install',
                               '--only-binary=:all:','--progress-bar','off']
                if result['pip_index_url']:
                    pip_command.extend(['--index-url',result['pip_index_url']])
                run_command([*pip_command,*(i['path'] for i in inputs)],log,env,network=True)
            environment_records[name] = dict(prefix=str(target),requested=spec)
            explicit = subprocess.run([str(manager),'list','--explicit','--prefix',str(target)],
                                      capture_output=True,env=env,check=False)
            require(explicit.returncode == 0,'Unable to record installed environment: '+name)
            (prefix/'logs'/(name+'.explicit.txt')).write_bytes(explicit.stdout)
        python = str(prefix/'environments/runtime/bin/python')
        species = result['database']
        database = result['database_metadata']
        db_prefix = result['database_prefix']
        if not db_prefix:
            print('Preparing '+species+' database...',file=sys.stderr,flush=True)
            destination = prefix/'databases'/species/'indexes'
            if destination.is_dir():
                db_prefix = str(validate_prefix(destination/database['index']))
                require((destination/'database_files.json').is_file(),'Unmanaged database destination')
            else:
                if args.database_archive and args.archive_md5:
                    require(re.fullmatch('[0-9a-fA-F]{32}',args.archive_md5) is not None,'Invalid --archive-md5')
                    archive = Path(args.database_archive).expanduser().resolve()
                    metadata = dict(algorithm='md5',checksum=args.archive_md5.lower(),bytes=archive.stat().st_size,
                                    record_url='https://zenodo.org/records/'+database['record'],checksum_source='user_supplied')
                else:
                    metadata = provider_metadata(database)
                    archive = Path(args.database_archive).expanduser().resolve() if args.database_archive else \
                        download(metadata['url'],prefix/'downloads'/database['archive'],metadata)
                require(archive.is_file() and archive.stat().st_size == metadata['bytes'] and
                        digest(archive,metadata['algorithm']) == metadata['checksum'],'Database archive checksum mismatch')
                db_prefix, hashes = extract_indexes(archive,destination,database['index'])
                save(destination/'database_origin.json',dict(species=species,provider=metadata,archive_sha256=digest(archive),index_files=hashes))
                db_prefix = str(db_prefix)
        tools = dict(trim_galore=str(prefix/'environments/qc/bin/trim_galore'),
            unicycler=str(prefix/'environments/assembly/bin/unicycler'),
            classifier=str(prefix/'environments/classification/bin/plasmidCC'),
            binner=str(prefix/'environments/classification/bin/gplas'),
            mash_executable=str(prefix/'environments/mash/bin/mash'),snakemake=str(prefix/'environments/runtime/bin/snakemake'))
        settings = dict(species=species,database_prefix=db_prefix,cores=8,threads=8,memory_mb=65536,
                        qc_memory_mb=2048,assembly_memory_mb=20480,analysis_memory_mb=61440,assembly_memory_gb=16,**tools)
        config_path = prefix/'settings.json';save(config_path,{'dag':settings})
    release = stage(source,prefix/'application')
    profile = prefix/'profiles/default'
    if profile.exists():
        state = json.loads((profile/'profile.json').read_text(encoding='utf-8'))
        require(state.get('status') == 'ready' and Path(state['release']) == release and
                digest(profile/'config.json') == state['config_sha256'] and
                state['source_config']['sha256'] == digest(config_path),
                'Existing profile differs; choose a new installation prefix')
    else:
        run_command([python,'-I','-B',str(release/'scripts/PlasTrace.py'),'configure',
                     '--from-config',str(config_path),'--profile',str(profile)],log)
    text = '#!/bin/sh\n# PlasTrace managed entry\nunset PYTHONPATH PYTHONHOME LD_LIBRARY_PATH LD_PRELOAD\nexec '+\
           shlex.quote(python)+' -I -B -u '+shlex.quote(str(profile/'bin/_launch.py'))+' "$@"\n'
    entry = prefix/'bin/PlasTrace';owned_entry(entry,text)
    if args.bin_dir and Path(result['bin_directory']) != entry.parent:
        owned_entry(Path(result['bin_directory'])/'PlasTrace',text)
    # The Python profile entry is portable enough for isolated installation QA;
    # the installed public command remains a standard POSIX shell entry.
    run_command([python,'-I','-B',str(profile/'bin/_launch.py'),'--version'],log)
    run_command([python,'-I','-B',str(profile/'bin/_launch.py'),'show-config','--command','dag','--split-stages','--from','reads','--check-paths'],log)
    tool_checks = {}
    if not args.reuse_config:
        checks = {**tools, 'centrifuge':str(prefix/'environments/classification/bin/centrifuge'),
                  'spades':str(prefix/'environments/assembly/bin/spades.py')}
        expected = dict(trim_galore=TRIM_GALORE_VERSION,unicycler='0.5.1',classifier='1.0.1',binner='1.0.1',
                        mash_executable='2.3',snakemake='9.27.0',centrifuge='1.0.4',spades='4.3.0')
        for key,executable in checks.items():
            print('Checking installed tool: '+key,file=sys.stderr if args.json else sys.stdout,flush=True)
            tool_env = os.environ.copy()
            for variable in ('PYTHONPATH','PYTHONHOME','LD_PRELOAD','LD_LIBRARY_PATH'):
                tool_env.pop(variable,None)
            tool_env.update(INSTALL_THREAD_ENV,PYTHONNOUSERSITE='1',PYTHONDONTWRITEBYTECODE='1')
            tool_env['PATH'] = str(Path(executable).parent)+os.pathsep+tool_env.get('PATH','')
            tool_checks[key] = check_tool_version(key,executable,expected[key],tool_env,log)
    state = json.loads((profile/'profile.json').read_text(encoding='utf-8'))
    result.update(status='ready',release=str(release),profile=str(profile),entry=str(entry),
        external_entry=str(Path(result['bin_directory'])/'PlasTrace'),config=str(profile/'config.json'),
        config_sha256=state['config_sha256'],installed_environments=environment_records,
        tool_version_checks=tool_checks,
        source_manifest_sha256=digest(source/'bundle_manifest.json'),log=str(log),analysis_executed=False)
    current_command = shutil.which('PlasTrace')
    result['command_on_path'] = current_command
    result['path_activation_needed'] = (not current_command or
        Path(current_command).resolve() != Path(result['external_entry']).resolve())
    save(prefix/'installation.json',result)
    return result


def parser():
    p = argparse.ArgumentParser(description='Install PlasTrace, prepare tools/database once, and create its daily command.')
    p.add_argument('--prefix',default=str(Path.home()/'.local/share/PlasTrace'))
    p.add_argument('--bin-dir',default=str(Path.home()/'.local/bin'),help='Command directory (default: ~/.local/bin); existing unrelated commands are preserved')
    p.add_argument('--manager',help='Conda/Mamba executable; install.sh can bootstrap Micromamba')
    p.add_argument('--channel-base',help='HTTPS mirror base containing conda-forge and bioconda; does not modify user Conda settings')
    p.add_argument('--pip-index-url',help='HTTPS Python package index for fresh environment preparation')
    p.add_argument('--reuse-config',help='Reuse an existing PlasTrace configuration and its tools/database')
    p.add_argument('--database',help='Official database name; fresh installation defaults to General')
    database_input = p.add_mutually_exclusive_group()
    database_input.add_argument('--database-prefix',help='Reuse three existing Centrifuge index files')
    database_input.add_argument('--database-archive',help='Use an already downloaded official database archive')
    p.add_argument('--archive-md5',help='Verified archive MD5 for offline metadata preparation')
    p.add_argument('--plan',action='store_true',help='Print setup plan without downloads, installation or writes')
    p.add_argument('--runtime-prepared',action='store_true',help=argparse.SUPPRESS)
    p.add_argument('--json',action='store_true',help='Return the complete installation record as JSON')
    return p


def main():
    args = parser().parse_args()
    try:
        result = install(args)
    except (ValueError,OSError,KeyError,tarfile.TarError) as error:
        raise SystemExit(str(error))
    if args.json or args.plan:
        print(json.dumps(result,ensure_ascii=False,indent=2))
    else:
        print('PlasTrace '+__version__+' is ready.')
        print('Command: '+result['external_entry'])
        print('Log: '+result['log'])
        directory = result['bin_directory']
        if result['path_activation_needed']:
            print('For this terminal: export PATH='+shlex.quote(directory)+':"$PATH"')


if __name__ == '__main__':
    main()
