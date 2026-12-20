"""Aether offline handoff. Run inside an allocated Linux job. No login or submit."""
from pathlib import Path
import argparse
import collections
import hashlib
import importlib.util
import json
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
import zipfile

FILES = ('dispatch.py', 'job.json', 'job.nw', 'submit.sh', 'README.txt')
ENGINES = ('nwchem', 'pyscf', 'gpu4pyscf')
ELEMENTS = ' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ')
SCHEDULERS = {'slurm': 'squeue', 'pbs': 'qstat', 'lsf': 'bjobs'}
GI = 1024 ** 3


def need(ok, why):
    if not ok:
        raise ValueError(why)


def integer(n, maximum, minimum=1):
    return type(n) is int and minimum <= n <= maximum


def real(v):
    return type(v) in (float, int) and math.isfinite(v)


def emit(obj):
    print(json.dumps(obj, ensure_ascii=True, allow_nan=False, indent=2))


def record(name, obj):
    with Path(name).open('x', encoding='utf8') as f:
        json.dump(obj, f, allow_nan=False)


def read(path, limit=1048576):
    f = Path(path)
    need(f.is_file() and not f.is_symlink() and 0 < f.stat().st_size <= limit, 'Missing or invalid '+f.name)
    return json.loads(f.read_bytes())


def validate():
    p = read('job.json')
    need(p['format']=='aether.dispatch.v1' and p['accepted'] is True, 'Unsupported plan')
    engine, method, basis = p['engine'], p['method'], p['basis']
    need(engine in ENGINES and method in ('rhf','pbe0','b3lyp') and
         basis in ('sto-3g','6-31g','cc-pvdz'), 'Invalid engine, method or basis')
    atoms = p['atoms']
    need(type(atoms) is list and 1 <= len(atoms) <= 256 and integer(p['charge'],256,-256), 'Invalid molecule')
    electrons = -p['charge']
    coords = []
    ao = 0
    for a in atoms:
        need(a['el'] in ELEMENTS[1:], 'Unsupported element')
        z = ELEMENTS.index(a['el'])
        electrons += z
        ao += {'sto-3g':(1,5,9),'6-31g':(2,9,13),'cc-pvdz':(5,14,18)}[basis][0 if z<=2 else 1 if z<=10 else 2]
        xyz = [a[k] for k in 'xyz']
        need(all(real(x) and abs(x)<=10000 for x in xyz) and all(math.dist(xyz,x)>=.1 for x in coords), 'Geometry')
        coords.append(xyz)
    need(electrons == p['electrons'] and 0 < electrons <= 2*ao and electrons%2==0 and ao==p['ao'], 'Electron count')
    s, limits = p['selected'], p['limits']
    site = s['site']
    need(site['scheduler'] in SCHEDULERS and s['accepted'] is True, 'Scheduler')
    for key in ('cores','nodes','memoryGiB','diskGiB','minutes','gpus'):
        need(integer(limits[key],1048576,0) and integer(s[key],limits[key],0 if key=='gpus' else 1), 'Budget '+key)
    need(real(limits['cost']) and 0 <= limits['cost'] <= 1e8 and
         0 < s['minutes'] <= 1440 and real(site['waitMinutes']) and
         0 <= site['waitMinutes'] <= limits['minutes']-s['minutes'], 'Cost or queue time')
    need(s['nodes']==p['nodes'] and s['nodes']<=512 and integer(s['perNode'],128) and
         s['cores']==s['nodes']*s['perNode'] and s['ranks']==(s['cores'] if engine=='nwchem' else 1)
         and (s['nodes']==1 or engine=='nwchem') and s['gpus']==int(engine=='gpu4pyscf'), 'Resources')
    need(integer(s['rankMemoryGiB'],1048576) and s['rankMemoryGiB']*s['ranks']==s['memoryGiB']
         and s['memoryPerNode']*s['nodes']==s['memoryGiB'], 'Memory geometry')
    need(integer(site['billingMinutes'],1440) and all(real(x) and x >= 0 for x in
         [site['cpuPrice'],site['fixedCost'],site['gpuPrice'] if s['gpus'] else 0]), 'Unknown rates')
    billed = math.ceil(s['minutes']/site['billingMinutes'])*site['billingMinutes']
    cost = site['fixedCost'] + (site['cpuPrice']*s['cores']+(site['gpuPrice'] or 0)*s['gpus'])*billed/60
    need(0 <= cost <= limits['cost'] and abs(cost-s['reservedCost'])<1e-8 and billed==s['chargedMinutes'], 'Price mismatch')
    return p


def nwchem_input(p):
    # Generate narrowly constrained input from verified numbers, never copy raw job.nw text.
    parts = ['start aether','echo','memory total %d mb' % (640*p['selected']['rankMemoryGiB']),
             'charge '+str(p['charge']),'geometry units angstrom noautoz noautosym nocenter']
    for a in p['atoms']:
        parts.append('  '+a['el']+' '+' '.join(format(a[k],'.17g') for k in 'xyz'))
    parts.extend(['end','basis spherical','  * library '+p['basis'],'end'])
    if p['method']=='rhf':
        parts.extend(['scf','  rhf','  singlet','  thresh 1e-8','  maxiter 100','end','task scf energy'])
    else:
        parts.extend(['dft','  xc '+p['method'],'  iterations 100','  convergence energy 1e-8','end','task dft energy'])
    return '\n'.join(parts)+'\n'


def gpu_report():
    if not shutil.which('nvidia-smi'):
        return []
    try:
        rows = subprocess.check_output(['nvidia-smi','--query-gpu=utilization.gpu,memory.free',
            '--format=csv,noheader,nounits'], timeout=7, text=True, stderr=subprocess.DEVNULL)
        return [tuple(map(int,line.split(','))) for line in rows.splitlines()]
    except (ValueError, OSError, subprocess.SubprocessError):
        return []


def cpu_sample():
    try:
        allowed = os.sched_getaffinity(0)
        def snapshot():
            busy, total = 0, 0
            for line in Path('/proc/stat').read_text().splitlines():
                row=line.split()
                if row[0].startswith('cpu') and row[0][3:].isdigit() and int(row[0][3:]) in allowed:
                    values=list(map(int,row[1:9]))
                    total+=sum(values)
                    busy+=sum(values)-values[3]-values[4]
            return busy,total
        b,t=snapshot()
        time.sleep(.25)
        c,u=snapshot()
        return max(0,min(100,round(100*(c-b)/max(1,u-t),1)))
    except (OSError,ValueError,AttributeError):
        return 0


def probe(args):
    need(re.fullmatch('[A-Za-z0-9][A-Za-z0-9_.-]{0,47}',args.name),'Site name')
    mem = Path('/proc/meminfo')
    need(mem.exists() and hasattr(os,'sched_getaffinity'),'Probe runs under Linux')
    available = int(re.search(r'MemAvailable:\s+(\d+)',mem.read_text())[1])*1024
    # Respect a v2 cgroup limit when readable.
    try:
        limit=int(Path('/sys/fs/cgroup/memory.max').read_text())
        available=min(available, limit-int(Path('/sys/fs/cgroup/memory.current').read_text()))
    except (OSError,ValueError):
        pass
    usage=cpu_sample()
    cores=len(os.sched_getaffinity(0))
    devices=gpu_report()
    tools=dict(python=True,nwchem=bool(shutil.which('nwchem')),mpirun=bool(shutil.which('mpirun')),
               scheduler=bool(shutil.which(SCHEDULERS[args.scheduler])),rsync=bool(shutil.which('rsync')))
    for key in ('pyscf','gpu4pyscf','cupy'):
        tools[key]=importlib.util.find_spec(key) is not None
    return dict(name=args.name,scheduler=args.scheduler,nodes=1,coresPerNode=cores,freeCores=cores,
                memoryGiB=max(0,math.floor(available/GI*10)/10),diskGiB=math.floor(shutil.disk_usage('.').free/GI*10)/10,
                gpusPerNode=len(devices),freeGPUs=sum(u<95 for u,_ in devices),
                gpuMemoryGiB=min((v//1024 for _,v in devices),default=0),gpuUsage=max((u for u,_ in devices),default=0),
                cpuUsage=usage,waitMinutes=args.wait,cpuPrice=args.cpu_price,gpuPrice=args.gpu_price,
                observedAt=int(time.time()),tools=tools)


def allocation(p):
    s = p['selected']
    scheduler = s['site']['scheduler']
    env = os.environ
    if scheduler=='slurm':
        need(env.get('SLURM_JOB_ID') and int(env.get('SLURM_JOB_NUM_NODES',0))==s['nodes']
             and int(env.get('SLURM_NTASKS',0))==s['ranks']
             and int(env.get('SLURM_CPUS_PER_TASK',0))*s['ranks']==s['cores'], 'Slurm allocation mismatch')
        if env.get('SLURM_MEM_PER_NODE'):
            need(int(env['SLURM_MEM_PER_NODE'])>=1024*s['memoryPerNode'],'Slurm RAM mismatch')
    elif scheduler=='pbs':
        need(env.get('PBS_JOBID') and env.get('PBS_NODEFILE'), 'Missing PBS allocation')
        hosts=collections.Counter(Path(env['PBS_NODEFILE']).read_text().split())
        need(len(hosts)==s['nodes'] and set(hosts.values())=={s['ranks']//s['nodes']},'PBS placement mismatch')
        if 'NCPUS' in env:
            need(int(env['NCPUS'])==s['cores'],'PBS CPUs mismatch')
    else:
        slots=env.get('LSB_MCPU_HOSTS','').split()
        need(env.get('LSB_JOBID') and len(slots)==2*s['nodes'] and len(set(slots[::2]))==s['nodes'] and
             all(int(x)==s['perNode'] for x in slots[1::2]), 'LSF allocation mismatch')


def scf(p):
    for key in ('PYSCF_CONFIG_FILE','PYSCF_EXT_PATH','PYSCF_TMPDIR'):
        os.environ.pop(key,None)
    need(not Path('.pyscf_conf.py').exists() and not (Path.home()/'.pyscf_conf.py').exists(),'Use a clean environment')
    os.environ.update(PYSCF_DISABLE_EVAL='1',PYSCF_TMPDIR=str(Path.cwd()))
    from pyscf import scf as hf, gto, dft, lib
    s=p['selected']
    lib.num_threads(s['cores'])
    mol=gto.M(atom=[(a['el'],[a[k] for k in 'xyz']) for a in p['atoms']],basis=p['basis'],unit='Angstrom',
              charge=p['charge'],spin=0,max_memory=s['memoryGiB']*640,verbose=3)
    need(mol.nao_nr()==p['ao'],'Basis dimension mismatch')
    if p['method']=='rhf':
        mf=hf.RHF(mol)
    else:
        mf=dft.RKS(mol)
        mf.xc=p['method']
        mf.grids.level=3
    mf=mf.density_fit()
    if p['engine']=='gpu4pyscf':
        import cupy, gpu4pyscf
        need(cupy.cuda.runtime.getDeviceCount()==1,'Expect one CUDA GPU per task')
        need(cupy.cuda.runtime.memGetInfo()[0] >= s['deviceGiB']*GI,'Low device memory')
        mf=mf.to_gpu()
        need(type(mf).__module__.startswith('gpu4pyscf.'),'Conversion to GPU failed')
    mf.max_cycle=100
    mf.conv_tol=1e-9
    mf.chkfile=None
    energy=float(mf.kernel())
    need(mf.converged and math.isfinite(energy),'SCF did not converge')
    print('AETHER_ENERGY_HA %.16g' % energy,flush=True)


def disk_used():
    total=0
    for root,_,files in os.walk('.'):
        for name in files:
            try:
                total+=os.stat(os.path.join(root,name),follow_symlinks=False).st_size
            except FileNotFoundError:
                pass
    return total


def monitor(cmd,p,rank):
    s=p['selected']
    begin=time.monotonic()
    file=Path('resource-%05d.json'%rank)
    need(not file.exists(),'Resource report already exists')
    child=subprocess.Popen(cmd,stdin=subprocess.DEVNULL,start_new_session=True,close_fds=False)
    peak=usage=0
    try:
        while True:
            elapsed=time.monotonic()-begin
            try:
                text=Path('/proc/%d/status'%child.pid).read_text()
                usage=max([0]+[int(v)*1024 for v in re.findall(r'Vm(?:RSS|HWM):\s+(\d+)',text)])
            except (FileNotFoundError, ProcessLookupError):
                usage=0
            peak=max(peak,usage)
            disk=disk_used() if rank==0 else None
            data=dict(rank=rank,pid=child.pid,peakBytes=peak,diskBytes=disk,seconds=round(elapsed,3),exit=child.poll())
            temp=file.with_suffix('.partial')
            temp.write_text(json.dumps(data),encoding='ascii')
            temp.replace(file)
            need(elapsed<=s['minutes']*60,'Time limit')
            need(peak<=s['rankMemoryGiB']*GI,'Rank RAM limit')
            if disk is not None:
                need(disk<=s['diskGiB']*GI,'Scratch limit')
            if data['exit'] is not None:
                need(child.returncode==0,'Calculation failed')
                return
            time.sleep(.5)
    finally:
        if child.poll() is None:
            try:
                os.killpg(child.pid,signal.SIGTERM)
                child.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(child.pid,signal.SIGKILL)
                child.wait()


def rank_main(p):
    s=p['selected']
    env=os.environ
    if s['site']['scheduler']=='slurm':
        size,rank=int(env['SLURM_NTASKS']),int(env['SLURM_PROCID'])
    else:
        size,rank=int(env['OMPI_COMM_WORLD_SIZE']),int(env['OMPI_COMM_WORLD_RANK'])
    need(size==s['ranks'] and 0<=rank<size and p['engine']=='nwchem','Invalid MPI rank')
    need(Path('aether.nw').read_text()==nwchem_input(p),'NWChem file mismatch')
    monitor(['nwchem','aether.nw'],p,rank)


def run(p):
    need(sys.platform.startswith('linux') and hasattr(os,'sched_getaffinity'),'Run on allocated Linux nodes')
    s=p['selected']
    allocation(p)
    need(shutil.disk_usage('.').free>=s['diskGiB']*GI,'Low scratch space')
    need(not set(f.name for f in Path('.').iterdir()).difference((*FILES,'dispatch-staging.log')),
         'Use a new private directory with only the reviewed bundle')
    mpi=p['engine']=='nwchem'
    env=os.environ
    env.update(OMP_NUM_THREADS=str(1 if mpi else s['cores']),MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    command=['python3','-I','-B','dispatch.py']
    scheduler=s['site']['scheduler']
    with open('calculation.log','xb') as log:
        if mpi:
            with open('aether.nw','x',encoding='ascii') as f:
                f.write(nwchem_input(p))
            launcher=['srun','--kill-on-bad-exit=1'] if scheduler=='slurm' else ['mpirun','-np',str(s['ranks'])]
            subprocess.run(launcher+command+['_rank'],stdout=log,stderr=subprocess.STDOUT,
                           timeout=s['minutes']*60,check=True)
        else:
            # Use srun for Slurm to attach the GPU and CPU allocation to this step.
            if scheduler=='slurm':
                command=['srun','--kill-on-bad-exit=1']+command
            subprocess.run(command+['_worker'],stdout=log,stderr=subprocess.STDOUT,
                           timeout=s['minutes']*60,check=True)
    energy=None
    pattern=r'^\s*Total\s+(?:SCF|DFT)\s+energy\s*=\s*(\S+)' if mpi else r'^AETHER_ENERGY_HA\s+(\S+)'
    with open('calculation.log',errors='replace') as f:
        for line in f:
            found=re.search(pattern,line,re.I)
            if found:
                energy=float(found[1].replace('D','E'))
    need(real(energy),'No final energy in the log')
    reports=progress()
    need(len(reports)==s['ranks'] and [x['rank'] for x in reports]==list(range(s['ranks'])) and
         all(x['exit']==0 for x in reports),'Missing rank reports')
    record('dispatch-result.json',dict(format='aether.dispatch-result.v1',energy=energy,energyUnit='Ha',
           method=p['method'],basis=p['basis'],engine=p['engine'],resources=reports,site=s['site']['name']))


def progress():
    return [read(f) for f in sorted(Path('.').glob('resource-?????.json'))]


def manifest():
    files={}
    for key in FILES:
        f=Path(key)
        if f.exists():
            need(f.is_file() and not f.is_symlink() and f.stat().st_size<=1048576,'Unexpected package member')
            files[key]=hashlib.sha256(f.read_bytes()).hexdigest()
    return files


def delta(base):
    before=read(base)
    need(set(before)<=set(FILES) and all(re.fullmatch('[0-9a-f]{64}',v) for v in before.values()), 'Invalid prior manifest')
    now=manifest()
    changed=[k for k in now if now[k]!=before.get(k)]
    with zipfile.ZipFile('aether-delta.zip','x',compression=zipfile.ZIP_DEFLATED) as z:
        for key in changed:
            z.write(key,key)
        z.writestr('manifest.json',json.dumps(now))
    return dict(changed=changed,omitInNewDirectory=sorted(set(before)-set(now)),destination='aether-delta.zip')


def transfer_command(host, folder):
    """Emit commands only. Never open a transfer connection here."""
    need(host and re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,62}',host),'Specify a trusted SSH config alias')
    need(folder and len(folder)<180 and all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*',part)
        for part in folder.split('/')),'Specify a relative, private destination folder')
    files=manifest()
    need(all(k in files for k in ('dispatch.py','job.json','submit.sh')),'Missing job bundle')
    validate()
    cmd=['rsync','--checksum','--no-whole-file','--itemize-changes','--protect-args',
         '--',*sorted(files),host+':'+folder+'/']
    return dict(preview=shlex.join([cmd[0],'--dry-run',*cmd[1:]]), transfer=shlex.join(cmd))


def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['probe','check','progress','manifest','delta','transfer-command','status','run','_rank','_worker','_scf'])
    parser.add_argument('--name',default='site')
    parser.add_argument('--scheduler',choices=SCHEDULERS,default='slurm')
    parser.add_argument('--wait',type=float,default=0)
    parser.add_argument('--cpu-price',type=float)
    parser.add_argument('--gpu-price',type=float)
    parser.add_argument('--previous',type=Path)
    parser.add_argument('--id')
    parser.add_argument('--host')
    parser.add_argument('--folder')
    parser.add_argument('--confirm',action='store_true')
    args=parser.parse_args()
    if args.action=='probe':
        emit(probe(args))
    elif args.action=='status':
        need(args.id and re.fullmatch(r'[1-9][0-9]{0,15}',args.id),'Supply a numeric job id')
        command={'slurm':['squeue','-j',args.id], 'pbs':['qstat',args.id], 'lsf':['bjobs',args.id]}[args.scheduler]
        subprocess.run(command,check=True,timeout=30)
    elif args.action=='progress':
        emit(progress())
    elif args.action=='manifest':
        emit(manifest())
    elif args.action=='delta':
        emit(delta(args.previous))
    elif args.action=='transfer-command':
        emit(transfer_command(args.host,args.folder))
    else:
        p=validate()
        if args.action=='check':
            emit(p['selected'])
        elif args.action=='run':
            need(args.confirm,'Review the job and pass --confirm only inside your approved allocation')
            run(p)
        else:
            allocation(p)
            need(Path('calculation.log').is_file(),'No active calculation')
            if args.action=='_rank':
                rank_main(p)
            elif args.action=='_worker':
                need(p['engine']!='nwchem' and len(os.sched_getaffinity(0))>=p['selected']['cores'],'Worker CPU mask too small')
                monitor([sys.executable,'-I','-B','dispatch.py','_scf'],p,0)
            else:
                need(p['engine']!='nwchem','Unsupported SCF worker')
                scf(p)


if __name__=='__main__':
    cli()
