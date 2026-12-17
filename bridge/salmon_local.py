"""One local, explicitly configured SALMON executable. Never launch raw decks."""
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile


def trusted(path, directory=False):
    if not isinstance(path, str) or not Path(path).is_absolute():
        raise ValueError('SALMON profile requires absolute local paths')
    p = Path(path).resolve(strict=True)
    if not (p.is_dir() if directory else p.is_file()):
        raise ValueError('Invalid SALMON profile path')
    return p


def execute(request, limits):
    if (request.get('kind') != 'salmon' or 'input' in request or 'outputs' in request):
        raise ValueError('Only generated SALMON jobs can run from Desktop')
    profile = os.environ.get('AETHER_SALMON_PROFILE')
    if not profile:
        raise ValueError('Set AETHER_SALMON_PROFILE on the local worker before starting Desktop. See docs/salmon.md.')
    config = json.loads(trusted(profile).read_text(encoding='utf-8-sig'))
    executable = trusted(config['executable'])
    root = trusted(config['workRoot'], True)
    source = Path(__file__).with_name('salmon.py')
    plan = runpy.run_path(str(source))['calculate'](request)
    ranks = plan.get('dc', {}).get('ranks', 1)
    if limits['cores'] < ranks or limits['cores'] % ranks:
        raise ValueError(f'Provide a CPU budget divisible by {ranks} MPI ranks')
    args = [sys.executable, '-I', '-B', '-X', 'utf8', str(source), '--run', str(executable),
            '--threads', str(limits['cores'] // ranks), '--timeout', str(limits['maxSeconds'])]
    if ranks > 1:
        if not config.get('mpiexec'):
            raise ValueError('DC-DFT requires an mpiexec path in AETHER_SALMON_PROFILE')
        # Open MPI examines argv[0]. Do not replace its launcher symlink with prterun.
        launcher = trusted(config['mpiexec'])
        args.extend(('--mpiexec', config['mpiexec']))
    for name in plan['requiredFiles']:
        record = config['pseudos'].get(name)
        if not record:
            raise ValueError('No approved SALMON pseudopotential for '+name)
        p = trusted(record['path'])
        if p.name != name or hashlib.sha256(p.read_bytes()).hexdigest() != record['sha256']:
            raise ValueError('Pseudopotential identity changed for '+name)
        args.extend(('--pseudo', str(p)))
    folder = Path(tempfile.mkdtemp(prefix='aether-salmon-', dir=root))
    spec = json.dumps(request, ensure_ascii=False).encode()
    (folder/'input.json').write_bytes(spec)
    args.extend(('--write', str(folder/'run')))
    with (folder/'result.json').open('xb') as out, (folder/'errors.log').open('xb') as err:
        code = subprocess.run(args, input=spec, stdout=out, stderr=err, cwd=folder, shell=False).returncode
    if code:
        raise ValueError('SALMON did not complete. Inspect '+folder.name+'/errors.log under workRoot')
    path = folder/'result.json'
    if path.stat().st_size > min(60*1024**2, limits['memoryMB']*1024**2//18):
        raise ValueError('Large result saved under workRoot in '+folder.name+'/result.json')
    result = json.loads(path.read_bytes())
    if result.get('status') != 'parsed':
        raise ValueError('SALMON did not return verifiable output')
    result['runId'] = folder.name
    result['executableSHA256'] = hashlib.sha256(executable.read_bytes()).hexdigest()
    result['inputSHA256'] = hashlib.sha256(spec).hexdigest()
    if ranks > 1:
        result['mpiLauncherSHA256'] = hashlib.sha256(launcher.read_bytes()).hexdigest()
        result['threadsPerRank'] = limits['cores'] // ranks
    return result

