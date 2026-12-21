"""Restartable, local Aether studies. No credentials or remote submission."""
import contextlib
from collections import deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import hashlib
import importlib.metadata
import itertools
import json
import math
import os
import platform
import re
import runpy
import sqlite3
import statistics
import subprocess
import sys
import time
import uuid
import zlib
from datetime import datetime, timezone
from pathlib import Path

HERE=Path(__file__).resolve().parent
if __package__:
    # Importing a wheel directly also works when its files have no filesystem path.
    from importlib.resources import files as _resources
    _version_file = _resources(__package__).joinpath("VERSION")
else:
    _version_file = HERE / "VERSION"
AETHER_VERSION = _version_file.read_text(encoding="ascii").strip()
if not re.fullmatch(r"(?:0|[1-9]\d*)\.(?:0|[1-9]\d*)\.(?:0|[1-9]\d*)(?:rc[1-9]\d*)?", AETHER_VERSION):
    raise ValueError("Invalid Aether VERSION")

_BUSY=object()
_CPU_JOBS=('PCET','instanton','pyscf','orca','psi4','isolatedSkill','bands','periodicNEO','localNEO','activeSpace','selectedCI','gfn2Xtb',
           'IR','NMR','TDA','DeltaSCF','NEO-HF','NEO-DFT','NEO-TDDFT','NEO-FCI',
           'NEO-CASCI','NEO-CASSCF','NEO-MP2','NEO-CCSD','NEO-CCSD(T)')


def _positive(value,name):
    if type(value)!=int or value<1:raise ValueError(f'{name} must be a positive integer')
    return value


def _host_limits():
    """CPU allocation and 75% of physical or cgroup memory, in MiB."""
    cores=getattr(os,'process_cpu_count',os.cpu_count)() or 1
    if hasattr(os,'sched_getaffinity'):cores=min(cores,len(os.sched_getaffinity(0)))
    if os.name=='nt':
        import ctypes
        # MEMORYSTATUSEX starts with DWORD length, load and DWORDLONG totalPhys.
        info=(ctypes.c_uint64*8)(64)
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(info)):
            raise RuntimeError('Cannot read physical memory for the local worker budget')
        ram=info[1]
    elif sys.platform=='darwin':
        import ctypes
        size=ctypes.c_uint64()
        length=ctypes.c_size_t(ctypes.sizeof(size))
        if ctypes.CDLL(None).sysctlbyname(b'hw.memsize',ctypes.byref(size),ctypes.byref(length),None,0):
            raise RuntimeError('Cannot read physical memory for the local worker budget')
        ram=size.value
    else:
        ram=os.sysconf('SC_PAGE_SIZE')*os.sysconf('SC_PHYS_PAGES')
        if sys.platform.startswith('linux'):
            root=Path('/sys/fs/cgroup')
            for f in (root/'memory.max',root/'memory/memory.limit_in_bytes'):
                if f.is_file() and (n:=f.read_text().strip()).isdigit():ram=min(ram,int(n))
            if (root/'cpu.max').is_file():
                quota,period=(root/'cpu.max').read_text().split()
                if quota.isdigit():cores=min(cores,max(1,int(quota)//int(period)))
    if cores<=0 or ram<=0:raise ValueError('Local worker capacity unavailable')
    return cores,ram*3//(4*2**20)


def _operator(max_workers,max_cores,max_memory_mb):
    limits=[]
    for value,name in zip((max_workers,max_cores,max_memory_mb),
                          ('AETHER_MAX_CONCURRENT','AETHER_MAX_CORES','AETHER_MAX_MEMORY_MB')):
        raw=os.environ.get(name)
        if raw is not None and not raw.isdigit():raise ValueError('Invalid '+name)
        vals=[_positive(x,name) for x in (value,int(raw) if raw is not None else None) if x is not None]
        limits.append(min(vals) if vals else None)
    return tuple(limits)


def _capacity(operator):
    cores,memory=_host_limits()
    w,c,m=operator
    return dict(maxWorkers=min(w or cores,cores),maxCores=min(c or cores,cores),maxMemoryMB=min(m or memory,memory),
                kinds=list(_CPU_JOBS),defaultWorkers=1)


def _reservation(q):
    """Mirror CPU solver defaults without mutating the input or its hash."""
    k=q['kind']
    observation=k=='quantumObservation' and q.get('engine') in ('esipt','isotope-pulse','open')
    if k not in _CPU_JOBS and not observation:raise ValueError(f'{k} has no CPU reservation model. Use sequential mode.')
    opts=q.get('pyscf',{}) if k=='pyscf' else {}
    if not isinstance(opts,dict) or q.get('device','cpu')!='cpu' or opts.get('device','cpu')!='cpu':
        raise ValueError('Budgeted Study scheduling is local CPU only. Use sequential mode for GPU.')
    if any(q.get(key,1)!=1 for key in ('ranks','workers','processes')) or q.get('mpi') or q.get('gpu'):
        raise ValueError('Nested schedulers require a separate resource plan')
    cores=_positive(q.get('cores',2 if k in ('periodicNEO','bands') else 1),'cores')
    ram=_positive(q.get('memoryMB',512 if k.startswith('NEO-') or k in ('IR','NMR','TDA','DeltaSCF') else 1024),'memoryMB')
    if observation and (cores!=1 or ram<1024):
        raise ValueError('Use one CPU and reserve at least 1024 MB for this observation')
    if cores>1 and opts.get('aetherSCF')=='search':
        raise ValueError('Use one core per point for a parallel sweep with nested SCF search')
    return cores,ram


def _fits(q,limits):
    c,m=_reservation(q)
    if c>limits['maxCores'] or m>limits['maxMemoryMB']:
        raise ValueError(f"Point needs {c} cores and {m} MB, exceeding the local Study budget")
    return c,m


def module(name):
    return runpy.run_path(str(HERE/(name+'.py')))


def encode(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,ensure_ascii=False,separators=(',',':'))


def digest(x):
    return hashlib.sha256(encode(x).encode()).hexdigest()


# Only the SQLite payload uses this envelope. Hashes, MCP responses and
# publication files continue to use ordinary canonical JSON.
_JOB_ZLIB=b'AetherStudyZ\x01'
_PACK_MIN=16*1024


def _pack_job(text):
    if len(text)<_PACK_MIN:return text
    raw=text.encode('utf8')
    packed=zlib.compress(raw,level=6)
    if len(packed)+len(_JOB_ZLIB)+4+4096>len(raw):return text
    return _JOB_ZLIB+len(raw).to_bytes(4,'big')+packed


def _unpack_job(raw):
    if not isinstance(raw,bytes) or not raw.startswith(_JOB_ZLIB):
        return json.loads(raw)
    off=len(_JOB_ZLIB)
    size=int.from_bytes(raw[off:off+4],'big')
    decoder=zlib.decompressobj()
    try:
        # Never expand beyond the advertised length, or accept a prefix
        # of a truncated, concatenated or otherwise corrupted stream.
        plain=decoder.decompress(memoryview(raw)[off+4:],size+1)
    except zlib.error as exc:
        raise ValueError('Damaged compressed Study record') from exc
    if len(plain)!=size or not decoder.eof or decoder.unused_data:
        raise ValueError('Damaged compressed Study record')
    return json.loads(plain)


def stamp():
    return datetime.now(timezone.utc).isoformat()


def versions():
    out={'python':platform.python_version(),'aether':AETHER_VERSION}
    for lib in ('numpy','scipy','pyscf','qiskit-aer'):
        try:out[lib]=importlib.metadata.version(lib)
        except importlib.metadata.PackageNotFoundError:out[lib]=None
    # Invalidate reuse when any shipped calculation source changes.
    out['code']=digest({p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in sorted(HERE.glob('*.py')) if p.name!='__init__.py'})
    out['quantum']=module('study_quantum')['capabilities']()
    for engine,key in (('orca','AETHER_ORCA_BIN'),('psi4','AETHER_PSI4')):
        if os.environ.get(key) or engine=='orca' and os.name=='nt' and os.environ.get('AETHER_ORCA_WSL'):
            try:out[engine]=module('local_engines')['identity'](engine)
            except (ValueError,OSError,subprocess.TimeoutExpired):out[engine]='unavailable'
    if os.environ.get('AETHER_XTB_LIBRARY') or (HERE/'gfn2_xtb.py').is_file():
        try:
            native=module('gfn2_xtb')['identity']()
            if native:out['libxtb']=native
        except (ValueError,OSError):
            out['libxtb']='unavailable'
    return out


def studies(root=None):
    """Discover titles without creating missing projects or accepting path arguments from a client."""
    root=Path(root or '.aether-studies')
    rows=[]
    for path in root.glob('*/study.sqlite'):
        if not re.fullmatch('[a-f0-9]{24}',path.parent.name) or path.parent.is_symlink() or path.is_symlink():continue
        with contextlib.closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro',uri=True)) as c:
            first=c.execute('SELECT body FROM events ORDER BY seq LIMIT 1').fetchone()
            if first is None:continue
            name=json.loads(first[0])['text']
            if digest(name)[:24]!=path.parent.name:raise ValueError('Study title mismatch')
            rows.append(dict(study=name,jobs=dict(c.execute("SELECT status,count(*) FROM jobs GROUP BY status")),
                             lastEvent=c.execute('SELECT max(created) FROM events').fetchone()[0]))
    return sorted(rows,key=lambda r:r['lastEvent'],reverse=True)


def crystal(name,repeat=(1,1,1),**kw):
    phase=re.sub(r'^ice\s*','',name,flags=re.I)
    q=module('ice_rules')['calculate'](dict(kind='iceRules',phase=phase,**kw))
    if len(repeat)!=3 or any(type(i)!=int or i<1 for i in repeat):raise ValueError('Three positive repeats required')
    return dict(cell=q['cell'],atoms=q['atoms'],repeat=list(repeat))


def _expand(b,limit):
    rep=b.pop('repeat',[1,1,1])
    if len(rep)!=3 or any(type(i)!=int or i<=0 for i in rep):raise ValueError('Invalid repeat')
    if rep==[1,1,1]:return
    if len(b['atoms'])*math.prod(rep)*1024>limit*2**20:raise ValueError('Cell expansion exceeds memory budget')
    import numpy as np
    cell=np.asarray(b['cell'])
    out=[]
    for ijk in itertools.product(*(range(v) for v in rep)):
        shift=ijk@cell
        for atom in b['atoms']:
            out.append({**atom,**{k:float(atom[k]+v) for k,v in zip('xyz',shift)}})
    b.update(atoms=out,cell=(np.diag(rep)@cell).tolist())


# Immutable route names only. Never cache user data, workers or mutable solver state.
from functools import lru_cache as _lru_cache

@_lru_cache(maxsize=1)
def _route_names():
    return tuple(module('materials_study')['ROUTES'])

def _request(spec=None,*,method=None,structure=None,isotopes=None,**settings):
    q=json.loads(encode(spec or {}))
    if settings.keys()&q.keys():raise ValueError('Duplicate setting')
    q.update(settings)
    label=method or q.pop('kind',None)
    if not isinstance(label,str):raise ValueError('Specify a method or kind')
    key=re.sub('[-_ ]','',label.lower())
    aliases={k.lower():k for k in _route_names()}
    aliases.update(bands='bands',pyscf='pyscf',isotopepcet='isotopePCET',predictivescf='predictiveSCF',
                   activespace='activeSpace',selectedci='selectedCI')
    if key in ('casci','casscf','rhf','uhf','mp2','ccsd','ccsd(t)','nevpt2'):
        if 'method' in q and q['method']!=key:raise ValueError('Conflicting molecular method')
        q['method']=key
        key='pyscf'
    aliases.update(pcet='PCET',isotope='ISOTOPE',vqe='vqe',sqd='sqd')
    kind=aliases.get(key,label)
    if 'kind' in q and q['kind']!=kind:raise ValueError('Conflicting calculation kinds')
    q['kind']=kind
    if structure is not None:
        k='bands' if kind in ('periodicNEO','localNEO') else 'atoms'
        if k in q:raise ValueError('Specify the structure once')
        if kind=='quantumObservation':
            engine=q.get('engine','reduced')
            if engine not in ('reduced','pes'):raise ValueError('This observation engine uses model inputs')
            dst=q.setdefault('sample' if engine=='reduced' else 'request',{})
            if 'atoms' in dst:raise ValueError('Specify the structure once')
            dst['atoms']=json.loads(encode(structure))
        elif kind=='bands':
            cell=json.loads(encode(structure))
            _expand(cell,q.get('memoryMB',1024))
            if q.keys()&cell.keys():raise ValueError('Duplicate crystal setting')
            q.update(cell)
        else:q[k]=json.loads(encode(structure))
    if isotopes is not None and (kind not in ('localNEO','periodicNEO') or list(isotopes)!=['H','D']):
        raise ValueError('The paired calculation uses isotopes=["H","D"]')
    if kind=='periodicNEO':
        b=q['bands']
        # Keep the originating unit cell and repeats in the permanent input.
        if 'repeat' in b and 'sites' in q and not q['sites']:
            raise ValueError('Check explicit sites in expanded order')
        for k in ('basis','precision'):
            if k in q:b[k]=q.pop(k)
        if 'kmesh' in q:
            mesh=q.pop('kmesh')
            b['mesh']=[mesh]*3 if type(mesh)==int else mesh
        b.setdefault('mesh',[1]*3)
        b.setdefault('basis','gth-szv')
        b['basis']=b['basis'].lower()
        if 'sites' not in q and 'repeat' not in b:q['sites']=[i+1 for i,a in enumerate(b['atoms']) if a['el']=='H']
        if 'convergence' in q:
            if 'toleranceHa' in q:raise ValueError('Specify tolerance once')
            q['toleranceHa']=q.pop('convergence')
    if kind=='isolatedSkill':module('isolated_skills')['validate'](q)
    if kind in ('orca','psi4'):module('local_engines')['coordinates'](q)
    return q


def prepared(spec):
    q=json.loads(encode(spec))
    if q['kind']=='periodicNEO':
        b=q['bands']
        _expand(b,q.get('memoryMB',1024))
        if 'sites' not in q:q['sites']=[i+1 for i,a in enumerate(b['atoms']) if a['el']=='H']
    return q


def execute(spec):
    q=prepared(spec)
    k=q['kind']
    if k=='isolatedSkill':return module('isolated_skills')['calculate'](q)
    if k in ('orca','psi4'):return module('local_engines')['calculate'](q)
    if k in ('vqe','sqd'):return module('study_quantum')['calculate'](q)
    if k in ('ISOTOPE','PCET'):return module('isotope_pcet')['calculate'](q)
    if k=='isotopePCET':
        q['kind']='ISOTOPE' if 'atoms' in q else 'PCET'
        return module('isotope_pcet')['calculate'](q)
    if k=='pyscf':
        q.pop('kind')
        q.pop('maxSeconds',None)
        defaults=dict(format='aether.pyscf.v1',engine='pyscf',name='Study',task='sp',method='rhf',
                      basis='sto-3g',cores=1,memoryMB=1024,charge=0,multiplicity=1,pyscf={})
        if set(q)-set(defaults)-{'atoms'} or q.get('engine','pyscf')!='pyscf':
            raise ValueError('Unsupported PySCF field or engine')
        q={**defaults,**q}
        api=module('jobs')
        q['pyscf']=api['validate'](q)
        from pyscf import lib
        with lib.with_omp_threads(q['cores']):return api['run'](q,verbose=0)
    if k in ('IR','NMR','TDA','DeltaSCF') or k.startswith('NEO-'):
        return module('theory')['calculate'](q,advanced=k not in ('IR','NMR'))
    for job,name in [('bands','bands'),('predictiveSCF','predictive_scf'),
                     ('activeSpace','active_design'),('selectedCI','selected_ci')]:
        if k==job:return module(name)['calculate'](q)
    return module('materials_study')['calculate'](q)


def extract(r):
    vals={}
    def add(name,x):
        if type(x) in (float,int) and math.isfinite(x):vals[name]=x
    for name in ('energyHa','gapEV','deltaGapMeV','deltaEnergyMeV','hEnergyHa','dEnergyHa',
                 'correlationHa','totalEnergyEV','idealEnergyHa','residualHa','spinSquare','exactEnergyHa','variationalEnergyHa','correctedEnergyHa','pt2StdErrHa','pt2Ha','nuclearResidual'):
        add(name,r.get(name))
    if r.get('kind')=='isolatedSkill':add('voltageV',r.get('voltageV'))
    if r.get('kind') in ('orca','psi4'):
        for name in ('orbitalGapEV','homoEV','lumoEV'):add(name,r.get(name))
    for k in ('H','D','clamped'):
        for name in ('energyHa','gapEV'):
            add(k+'.'+name,(r.get(k) or {}).get(name) if isinstance(r.get(k),dict) else None)
    if r.get('pcet') and r.get('kind') in ('PCET','ISOTOPE'):
        pcet=r['pcet']
        for key in ('kie','log10Kie'):add(key,pcet.get(key))
        for isotope in ('H','D'):
            for key in ('ratePerSecond','log10Rate','overlap00Squared','deltaG00EV'):
                add(isotope+'.'+key,pcet[isotope].get(key))
    if r.get('kind') in ('instanton','transferRoutes'):
        for isotope in ('H','D'):
            if isotope not in r:continue
            section=r[isotope]
            best=next((x for x in section.get('routes',[]) if x['id']==section.get('bestRoute')),section)
            add(isotope+'.actionOverHbar',best.get('actionOverHbar'))
            if (section.get('spectralCheck') or {}).get('converged'):
                add(isotope+'.referenceSplittingEV',section['spectralCheck']['splittingEV'])
            fluctuation=section.get('fluctuations') or {}
            if fluctuation.get('converged'):
                for key in ('splittingEV','splittingHz','prefactorEV'):
                    add(isotope+'.'+key,fluctuation.get(key))
        add('logAmplitudeRatioHD',r.get('logAmplitudeRatioHD'))
    if r.get('kind')=='instantonSampling':
        for name in ('logAmplitudeRatioHD','priorStd','posteriorStd'):add(name,r.get(name))
    if r.get('kind')=='isotopeSweep':
        add('fullDActionChange',r.get('fullDActionChange'))
    if r.get('kind')=='overlapCI':
        add('correlationHa',r['correlationHa'])
        add('errorHa',r.get('errorHa'))
    if r.get('kind')=='quantumConformers':
        for iso in ('H','D'):
            ranked=r.get('rankings',{}).get(iso,[])
            if ranked:add('best'+iso+'Ha',ranked[0]['energyHa'])
    if r.get('kind')=='methodComparison':
        for row in r['rows']:
            if row['status']=='ok':
                for key in ('energyHa','deltaMilliHa','deltaFullCIMilliHa'):
                    add(row['method']+'.'+key,row.get(key))
        add('activeSweep.lastDeltaMilliHa',(r.get('activeSweep') or {}).get('lastDeltaMilliHa'))
    if r.get('kind')=='comparisonBenchmark':
        for row in r['summary']:
            for key in ('mae','rmse','bias','maxAbsError'):
                add('.'.join((row['methodId'],row['property'],row['unit'],row['referenceType'],key)),row.get(key))
    if r.get('kind')=='quantumObservation':
        for name in ('survival','maxAbsDelta','balanceError'):
            add(name,r.get(name))
        if r.get('observationEngine')=='esipt':
            for k in ('H','D'):
                for key in ('transfer63Fs','enolDecayFs','maxPopulation','finalPopulation',
                            'maxEdgeProbability','energyDriftEV','memory0PerFs2','windowDragPerFs'):
                    add(k+'.'+key,r[k][key])
            add('transferTimeRatioDoverH',r.get('transferTimeRatioDoverH'))
        if r.get('observationEngine')=='isotope-pulse':
            for k in ('H','D'):
                for key in ('fundamentalCm','excitedFraction','dark','closed'):
                    add(k+'.'+key,r[k][key])
            add('deltaDminusH',r['deltaDminusH'])
        if r.get('observationEngine')=='reduced':
            for row in r['rows']:
                add('yield.'+r['observe']+'.'+str(row['nm'])+'nm',row['yield'])
            add('maxBalanceError',max(x['maxBalanceError'] for x in r['rows']))
        if 'productYield' in r:add('productYield',r['productYield']['value'])
    if r.get('kind')=='mp2Derivatives':
        add('maxChangeHaBohr2',r['convergence']['maxChangeHaBohr2'])
    if r.get('kind')=='gfn2Xtb':
        for key in ('maxGradientHaBohr','rawAsymmetryHaBohr2'):
            add(key,r.get(key))
    if r.get('kind')=='tunnelDynamics':
        add('splittingScale',r['calibration']['splittingScale'])
        add('holdoutMismatchCount',len(r['validation']['holdoutMismatchIds']))
        add('unscoredCount',len(r['validation']['unscoredIds']))
        for model in (r.get('challenge') or {}).get('models',[]):
            if model['verdict']!='unresolved':
                add('mismatches.'+model['model'],len(model['mismatchIds']))
        for row in r['cases']:
            for name in ('scaledSplittingHz','forwardPerS','reversePerS'):
                add(row['id']+'.'+name,row.get(name))
    if r.get('energyUnit')=='Ha':add('energyHa',r.get('energy'))
    if isinstance(r.get('results'),dict):
        for k in ('gapEV','totalEnergyEV'):add(k,r['results'].get(k))
    return vals


def rejection(q,r):
    if q['kind']=='gfn2Xtb' and r.get('rawAsymmetryHaBohr2',0)>1e-4:
        return 'Check raw GFN2 Hessian asymmetry, SCC tolerance and displacement'
    if (r.get('pcet') or {}).get('converged') is False:return 'Unresolved PCET thermal sum or proton grid'
    if q['kind']=='localNEO' and q.get('action','select')!='calculate':return 'Region selection only. No NEO energies'
    if r.get('selectionConverged') is False:return 'CI selection stopped before threshold convergence'
    if r.get('converged') is False or r.get('status') in ('failed','unconverged','invalid','unresolved'):
        return 'Calculation failed a convergence or validation check'
    if q['kind']=='salmon':
        if r.get('status')!='parsed':return 'Input only. No measured output'
        if r.get('results',{}).get('converged') is not True:return 'Missing or failed SALMON ground-state convergence'
    if q['kind']=='periodicNEO':
        if r.get('edgeCheck') and r['edgeCheck'].get('deltaGapMeV') is None:return 'Band overlap on edge mesh'
        if not r.get('converged'):return 'Missing periodic SCF convergence'
        if r.get('deltaGapMeV') is None or any(r.get(i,{}).get('gapEV') is None for i in ('D','H')):
            return 'No resolved gap at the sampled points'
        if not math.isclose(1000*(r['D']['gapEV']-r['H']['gapEV']),r['deltaGapMeV'],abs_tol=1.e-8,rel_tol=1.e-10):return 'Inconsistent gap difference'
    return ''


def _worker(q,seconds):
    env=dict(os.environ,PYSCF_CONFIG_FILE=os.devnull)
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
        env[k]=str(q.get('cores',1))
    with __import__('tempfile').TemporaryDirectory(prefix='aether-worker-') as tmp:
        proc=subprocess.run([sys.executable,'-I','-B','-X','utf8',str(HERE/'study_api.py'),'--worker'],
            input=encode(q).encode(),capture_output=True,timeout=seconds,cwd=tmp,env=env)
    if proc.returncode:raise ValueError(proc.stderr.decode('utf8','replace')[-2500:] or f'Worker exited {proc.returncode}')
    return json.loads(proc.stdout)


def _live(pid):
    if os.name=='nt':
        import ctypes
        from ctypes import wintypes
        kernel=ctypes.WinDLL('kernel32',use_last_error=True)
        kernel.OpenProcess.restype=wintypes.HANDLE
        handle=kernel.OpenProcess(0x1000,False,pid)
        if not handle:return ctypes.get_last_error()!=87
        try:
            code=wintypes.DWORD()
            return not kernel.GetExitCodeProcess(wintypes.HANDLE(handle),ctypes.byref(code)) or code.value==259
        finally:kernel.CloseHandle(wintypes.HANDLE(handle))
    try:os.kill(pid,0)
    except ProcessLookupError:return False
    except PermissionError:return True
    return True


class Results:
    def __init__(self,study,ids):
        self.study=study
        self.ids=list(dict.fromkeys(ids))

    @property
    def records(self):
        return [self.study.get(k) for k in self.ids]

    def validate(self,metric=None,tolerance=None,axes=None):
        rows=self.records
        valid=[x for x in rows if x['status']=='complete']
        return dict(total=len(rows),complete=len(valid),excluded=[dict(id=x['id'],status=x['status'],reason=x['error'])
                    for x in rows if x['status']!='complete'],warnings={x['id']:x['result']['warnings'] for x in valid
                    if x['result'].get('warnings')},convergence=self.study.convergence(rows,metric,tolerance,axes),
                    interpretation='Numerical controls only. Physical validity requires independent evidence.')

    def plot(self,metric=None):
        return self.study.figure(self.records,metric)


class Study:
    """One local SQLite ledger per project. Inputs and every attempt remain queryable."""
    def __init__(self,title,root=None,*,timeout=1800,max_workers=None,max_cores=None,max_memory_mb=None):
        if not isinstance(title,str) or not title.strip():raise ValueError('Study title required')
        if type(timeout)!=int or timeout<1:raise ValueError('Use positive seconds')
        self.title,self.timeout=title,timeout
        self._operator=_operator(max_workers,max_cores,max_memory_mb)
        root=Path(root or '.aether-studies').absolute()
        self.path=root/digest(title)[:24]
        if self.path.is_symlink() or self.path.resolve().parent!=root.resolve():raise ValueError('Unsafe study directory')
        self.path.mkdir(exist_ok=True,parents=True)
        self.file=self.path/'study.sqlite'
        if self.file.is_symlink():raise ValueError('Unexpected study link')
        self.env=versions()
        with self.db() as c:
            c.executescript("""
            CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY, hash TEXT, status TEXT, owner TEXT, data TEXT);
            CREATE INDEX IF NOT EXISTS lookup ON jobs(hash,status);
            CREATE INDEX IF NOT EXISTS active ON jobs(status) WHERE status='running';
            CREATE TABLE IF NOT EXISTS events(seq INTEGER PRIMARY KEY, created TEXT, body TEXT);
            """)
        with self.db() as c:
            c.execute('BEGIN IMMEDIATE')
            if not c.execute('SELECT 1 FROM events LIMIT 1').fetchone():
                c.execute('INSERT INTO events(created,body) VALUES(?,?)',(stamp(),encode(dict(category='title',text=title))))

    @contextlib.contextmanager
    def db(self):
        with contextlib.closing(sqlite3.connect(self.file,timeout=30)) as c:
            with c:yield c

    def note(self,category,text):
        with self.db() as c:c.execute('INSERT INTO events(created,body) VALUES(?,?)',(stamp(),encode(dict(category=category,text=text))))

    def events(self):
        with self.db() as c:return [dict(seq=i,created=t,**json.loads(d)) for i,t,d in c.execute('SELECT * FROM events ORDER BY seq')]

    def _checked(self,c,k):
        r=c.execute('SELECT hash,status,data FROM jobs WHERE id=?',(k,)).fetchone()
        if not r:raise KeyError('No such job in this study')
        h,status,raw=r
        data=_unpack_job(raw)
        q,result=data['input'],data['result']
        if (data['id']!=k or status!=data['status'] or data['method']!=q['kind'] or
                digest(q)!=data['inputHash'] or h!=digest([q,data['versions']])):
            raise ValueError('Study record changed. Inspect the original archive.')
        if status in ('complete','excluded'):
            reason=rejection(q,result)
            if (data['digest']!=digest(result) or encode(data['metrics'])!=encode(extract(result))
                    or reason!=data['error'] or bool(reason)!=(status=='excluded')):
                raise ValueError('Stored values or eligibility changed. Check original results.')
        elif status not in ('running','pending','failed') or result or data['metrics'] or data['digest']:
            raise ValueError('Inconsistent attempt')
        return data

    def get(self,k):
        with self.db() as c:return self._checked(c,k)

    def compact(self):
        """Compress legacy result rows in an idle study, then release free pages.

        Make a backup before upgrading a ledger shared with older Aether
        versions. SQLite VACUUM requires temporary space on the same volume.
        Existing publication files and their audit records are untouched.
        """
        before=self.file.stat().st_size
        count=0
        with self.db() as c:
            c.execute('BEGIN IMMEDIATE')
            if c.execute("SELECT 1 FROM jobs WHERE status='running' LIMIT 1").fetchone():
                raise ValueError('Wait for the running Study jobs to finish before compacting')
            ids=c.execute("""SELECT id FROM jobs WHERE status IN ('complete','excluded')
                            AND typeof(data)='text' AND length(CAST(data AS BLOB))>=?""",(_PACK_MIN,)).fetchall()
            for k, in ids:
                # Check the result, eligibility and digests before recompressing.
                data=_pack_job(encode(self._checked(c,k)))
                if isinstance(data,bytes):
                    c.execute('UPDATE jobs SET data=? WHERE id=?',(data,k))
                    count+=1
            c.commit()
            if c.execute('PRAGMA freelist_count').fetchone()[0]:
                c.execute('VACUUM')
        return dict(recordsCompressed=count,bytesBefore=before,bytesAfter=self.file.stat().st_size)

    def monitor(self,*,detail=False):
        with self.db() as c:
            c.execute('BEGIN')
            for k, in c.execute('SELECT id FROM jobs ORDER BY rowid'):
                row=self._checked(c,k)
                if not detail:
                    for key in ('input','result','versions'):row.pop(key)
                yield row

    _workflow_input=staticmethod(_request)
    _workflow_digest=staticmethod(digest)

    def _workflow_limits(self,jobs,workers,cores,memory):
        limits=self._limits(workers,cores,memory)
        for step in jobs:
            q=step['input']
            if limits:_fits(q,limits)
            sec=q.get('maxSeconds',self.timeout)
            if type(sec)!=int or not 0<sec<=self.timeout:
                raise ValueError('Adjust operator timeout for step '+step['id'])

    @staticmethod
    def skills(query='',*,key=None,limit=8):
        lib=module('research_skills')
        return lib['skill'](key) if key else lib['search'](query,limit)

    def solve(self,spec,*,max_new=0,workers=1,max_cores=None,max_memory_mb=None):
        """Compile one observable into a local workflow, execute within budget and return recorded values."""
        return module('research_goals')['solve'](self,spec,max_new=max_new,workers=workers,max_cores=max_cores,max_memory_mb=max_memory_mb)

    def observable(self,job_id,spec):
        """Read or check one scalar against the recorded observable, unit and calculation status."""
        row=self.get(job_id)
        outcome=module('local_engines')['observable'](row,spec)
        outcome.update(id=job_id,digest=row['digest'])
        self.note('observable-check',dict(request=spec,outcome=outcome))
        return outcome

    def reparse(self,job_id,*,max_new=0):
        """Compare two readers of one completed ORCA record without repeating electronic structure."""
        if type(max_new)!=int or max_new not in (0,1):raise ValueError('Choose max_new 0 or 1')
        original=self.get(job_id)
        if original['method']!='orca' or original['status']!='complete':raise ValueError('Use a completed ORCA job id')
        data=original['result']
        text=data['outputText']
        if hashlib.sha256(text.encode()).hexdigest()!=data['outputSHA256']:raise ValueError('Output digest mismatch')
        q=dict(kind='isolatedSkill',skill='orca-output',input=dict(text=text))
        module('isolated_skills')['validate'](q)
        answer=dict(state='preview',sourceId=job_id,sourceDigest=original['digest'],outputSHA256=data['outputSHA256'],
                    scope='Two readers of a single calculation. No independent physical prediction.')
        if not max_new:return answer
        parsed=self.run(q)
        answer.update(parserId=parsed['id'],parserDigest=parsed['digest'],state=parsed['status'],error=parsed['error'])
        if parsed['status']=='complete':
            out=parsed['result']['output']
            checks=dict(energy=parsed['metrics']['energyHa']==data['energyHa'])
            if 'frequenciesCm' in data:checks['frequencies']=data['frequenciesCm']==out['frequencies']['frequencies_cm1']
            if 'orbitalGapEV' in data:
                gap=out['orbital_energies'].get('homo_lumo_gap_eV')
                checks['orbitalGap']=gap is not None and abs(gap-data['orbitalGapEV'])<1e-10
            answer.update(checks=checks,consistent=all(checks.values()))
        self.note('parser-comparison',answer)
        return answer

    def crosscheck(self,spec,*,max_new=0,workers=1,max_cores=None,max_memory_mb=None):
        """Matched ground-state calculations. Default is a preview with no jobs."""
        return module('local_engines')['crosscheck'](self,spec,max_new,workers,max_cores,max_memory_mb)

    def reference(self,spec):
        """Check a declared external value against a calculation and log exclusions."""
        return module('study_reference')['assess'](self,spec)

    def workflow(self,spec,*,max_new=0,workers=1,max_cores=None,max_memory_mb=None):
        """Preview by default. A positive budget runs released local jobs only."""
        return module('research_skills')['execute'](self,spec,max_new,workers,max_cores,max_memory_mb)

    def plan(self,requests,*,force=False):
        ids=[]
        with self.db() as c:
            c.execute('BEGIN IMMEDIATE')
            for q in requests:
                q=_request(q)
                h=digest([q,self.env])
                existing=c.execute("SELECT id FROM jobs WHERE hash=? AND status IN ('complete','pending','running') ORDER BY rowid DESC LIMIT 1",(h,)).fetchone()
                if existing and not force:ids.append(existing[0]);continue
                k=uuid.uuid4().hex
                d=dict(id=k,method=q['kind'],input=q,inputHash=digest(q),result={},status='pending',error='',
                       created=stamp(),digest='',metrics={},versions=self.env)
                c.execute('INSERT INTO jobs VALUES (?,?,?,?,?)',(k,h,'pending','',encode(d)))
                ids.append(k)
        return Results(self,ids)

    def _claim(self,k,limits=None):
        with self.db() as c:
            c.execute('BEGIN IMMEDIATE')
            d=self._checked(c,k)
            s=d['status']
            owner=c.execute('SELECT owner FROM jobs WHERE id=?',(k,)).fetchone()[0]
            if s=='running':
                host,pid=json.loads(owner)
                if host!=platform.node() or _live(pid):return None
            elif s!='pending':return None
            if d['versions']!=self.env:raise ValueError('Calculation environment changed. Re-plan explicitly to record the new version.')
            if digest(d['input'])!=d['inputHash']:raise ValueError('Input digest mismatch')
            if limits:
                # The check and claim share a write transaction. Two clients
                # resuming the same ledger cannot both consume the last slot.
                cores,ram=_fits(d['input'],limits)
                n,used_c,used_m=1,cores,ram
                rows=c.execute("SELECT id,owner FROM jobs WHERE status='running' AND id!=?",(k,))
                for key,who in rows:
                    node,other_pid=json.loads(who)
                    if node!=platform.node() or (other_pid!=os.getpid() and not _live(other_pid)):continue
                    other=self._checked(c,key)
                    try:c_other,m_other=_reservation(other['input'])
                    except ValueError:return _BUSY
                    n+=1
                    used_c+=c_other
                    used_m+=m_other
                    if n>limits['workers'] or used_c>limits['maxCores'] or used_m>limits['maxMemoryMB']:
                        return _BUSY
                d['reservation']=dict(cores=cores,memoryMB=ram,**limits)
            else:d.pop('reservation',None)
            d.update(status='running',started=stamp())
            c.execute('UPDATE jobs SET status=?,owner=?,data=? WHERE id=?',('running',encode([platform.node(),os.getpid()]),encode(d),k))
            return d

    def _run_claim(self,d):
        k=d['id']
        q=d['input']
        start=time.monotonic()
        try:
            sec=q.get('maxSeconds',self.timeout)
            if type(sec)!=int or sec<=0 or sec>self.timeout:raise ValueError('Increase Study timeout to cover request.maxSeconds')
            r=_worker(q,sec)
            reason=rejection(q,r)
            d.update(result=r,metrics=extract(r),digest=digest(r),error=reason,status='excluded' if reason else 'complete')
        except Exception as e:
            d.update(status='failed',error=str(e))
        except BaseException:
            with self.db() as c:c.execute("UPDATE jobs SET status='pending',owner='',data=? WHERE id=?",(encode(dict(d,status='pending')),k))
            raise
        d.update(finished=stamp(),wallSeconds=time.monotonic()-start)
        payload=encode(d)
        if d['status'] in ('complete','excluded'):payload=_pack_job(payload)
        with self.db() as c:c.execute("UPDATE jobs SET status=?,owner='',data=? WHERE id=?",(d['status'],payload,k))

    def _limits(self,workers,max_cores,max_memory_mb):
        _positive(workers,'workers')
        if workers==1 and max_cores is None and max_memory_mb is None and not any(self._operator[1:]):
            return None
        cap=_capacity(self._operator)
        if workers>cap['maxWorkers']:raise ValueError(f"workers exceeds operator or host limit {cap['maxWorkers']}")
        limits=dict(workers=workers)
        for k,v in (('maxCores',max_cores),('maxMemoryMB',max_memory_mb)):
            if v is not None and _positive(v,k)>cap[k]:raise ValueError(f"{k} exceeds operator or host limit {cap[k]}")
            limits[k]=cap[k] if v is None else v
        return limits

    def _schedule(self,ids,max_new,limits):
        # Preflight the planned set before consuming any points. Workers
        # exclusively run the isolated subprocess, never solver code in threads.
        queues={}
        with self.db() as c:
            for position,k in enumerate(ids):
                status=c.execute('SELECT status,owner FROM jobs WHERE id=?',(k,)).fetchone()
                if status is None:raise KeyError('No such job in this study')
                if status[0]=='running':
                    node,pid=json.loads(status[1])
                    if node!=platform.node() or _live(pid):continue
                elif status[0]!='pending':continue
                d=self._checked(c,k)
                if d['versions']!=self.env:raise ValueError('Calculation environment changed. Re-plan explicitly.')
                size=_fits(d['input'],limits)
                queues.setdefault(size,deque()).append((position,k))
        active=set()
        count=0
        start=time.monotonic()
        slots=min(limits['workers'],limits['maxCores'])
        with ThreadPoolExecutor(max_workers=slots,thread_name_prefix='study') as pool:
            while queues or active:
                # If one size does not fit, skip its entire queue until the next
                # completion. A RAM-bound sweep then needs no per-point retry scan.
                blocked=set()
                while len(active)<slots and len(blocked)<len(queues):
                    if max_new is not None and count>=max_new:break
                    size=min((x for x in queues if x not in blocked),key=lambda x:queues[x][0][0])
                    _,k=queues[size][0]
                    d=self._claim(k,limits)
                    if d is _BUSY:
                        blocked.add(size)
                        continue
                    queues[size].popleft()
                    if not queues[size]:del queues[size]
                    if d is None:continue
                    try:future=pool.submit(self._run_claim,d)
                    except BaseException:
                        d.update(status='pending')
                        with self.db() as c:
                            c.execute("UPDATE jobs SET status='pending',owner='',data=? WHERE id=?",(encode(d),k))
                        raise
                    active.add(future)
                    count+=1
                if not active:break  # Only another caller holds capacity. Keep pending.
                done,active=wait(active,return_when=FIRST_COMPLETED)
                for f in done:f.result()
        self.note('local_schedule',dict(**limits,startedJobs=count,wallSeconds=time.monotonic()-start))

    def resume(self,ids=None,max_new=None,*,workers=1,max_cores=None,max_memory_mb=None):
        if max_new is not None and (type(max_new)!=int or max_new<0):raise ValueError('Invalid max_new')
        limits=self._limits(workers,max_cores,max_memory_mb)
        if ids is None:ids=[r['id'] for r in self.monitor() if r['status'] in ('pending','running')]
        ids=list(dict.fromkeys(ids))
        if max_new==0:return Results(self,ids)
        if limits:
            self._schedule(ids,max_new,limits)
        else:
            count=0
            for k in ids:
                if max_new is not None and count>=max_new:break
                d=self._claim(k)
                if d is None:continue
                count+=1
                self._run_claim(d)
        return Results(self,ids)

    def run(self,spec=None,*,force=False,**settings):
        tasks=self.plan([_request(spec,**settings)],force=force)
        return self.resume(tasks.ids).records[0]

    def sweep(self,spec=None,*,structure=None,method=None,isotopes=None,axes=None,plan_only=False,max_new=None,
              workers=1,max_cores=None,max_memory_mb=None,**kw):
        self._limits(workers,max_cores,max_memory_mb)
        axes=dict(axes or {})
        for k in ('basis','kmesh','clusterRadiusA','quantumRadiusA','convergence','toleranceHa','electronicSolver'):
            if isinstance(kw.get(k),list):
                if k in axes:raise ValueError('Duplicate sweep axis')
                axes[k]=kw.pop(k)
        if any(not isinstance(a,list) or not a for a in axes.values()):raise ValueError('Supply nonempty lists for axes')
        def requests():
            for vals in itertools.product(*axes.values()):
                q=json.loads(encode(spec or {}))
                for key,value in zip(axes,vals):
                    if '.' in key:
                        dest=q
                        for path in key.split('.')[:-1]:dest=dest.setdefault(path,{})
                        dest[key.split('.')[-1]]=value
                    else:q[key]=value
                yield _request(q,structure=structure,method=method,isotopes=isotopes,**kw)
        tasks=self.plan(requests())
        return tasks if plan_only else self.resume(tasks.ids,max_new=max_new,workers=workers,
                                                   max_cores=max_cores,max_memory_mb=max_memory_mb)

    def converge(self,spec,axes,*,metric,tolerance,max_new=0):
        """One-factor-at-a-time trials about explicit reference settings."""
        if not isinstance(axes,dict) or not axes or not metric:raise ValueError('Specify controls and target metric')
        if type(tolerance) not in (int,float) or not math.isfinite(tolerance) or tolerance<0:
            raise ValueError('Invalid tolerance')
        if type(max_new)!=int or max_new<0:raise ValueError('Choose a nonnegative job budget')
        base=_request(spec)
        requests=[base]
        for path,options in axes.items():
            keys=path.split('.')
            if not isinstance(options,list) or not options:raise ValueError('Expected control arrays')
            for val in options:
                trial=json.loads(encode(base))
                dest=trial
                for field in keys[:-1]:
                    dest=dest.get(field) if isinstance(dest,dict) else None
                if not isinstance(dest,dict) or keys[-1] not in dest:
                    raise ValueError('Supply the explicit reference value for '+path)
                dest[keys[-1]]=val
                requests.append(trial)
        tasks=self.plan(requests)
        self.note('convergence',dict(ids=tasks.ids,axes=axes,metric=metric,tolerance=tolerance))
        self.resume(tasks.ids,max_new=max_new)
        report=tasks.validate(metric,tolerance,list(axes))
        measured={x['axis'] for x in report['convergence']}
        report.update(ids=tasks.ids,unassessed=sorted(set(axes)-measured))
        report['sampledControlsPass']=not report['unassessed'] and not report['excluded'] and all(
            x['status']=='within-sampled-tolerance' for x in report['convergence'])
        return report

    def retry(self,k,changes=None):
        prev=self.get(k)
        if prev['status'] not in ('failed','excluded'):raise ValueError('Choose an excluded or failed attempt')
        q={**prev['input'],**(changes or {})}
        tasks=self.plan([q],force=True)
        self.note('retry',dict(previous=k,next=tasks.ids[0],changes=changes or {}))
        return self.resume(tasks.ids).records[0]

    def estimate(self,requests):
        runs=list(self.monitor(detail=True))
        items=[]
        for q in requests:
            q=_request(q)
            prior=[r['wallSeconds'] for r in runs if r['inputHash']==digest(q) and r['status']=='complete' and r['versions']==self.env]
            item=dict(kind=q['kind'],wallSeconds=statistics.median(prior) if prior else None,
                      cores=q.get('cores'),memoryBudgetMB=q.get('memoryMB'),timeoutSeconds=q.get('maxSeconds',self.timeout),
                      charge='local only, no external submission')
            if q['kind']=='pyscf' and q.get('method') in ('casci','casscf'):
                opts=q.get('pyscf',{})
                try:item.update(module('cas_resources')['estimate'](opts.get('activeOrbitals',2),opts.get('activeElectrons',2),
                   q.get('multiplicity',1)-1,q.get('memoryMB',1024),mode=q['method']))
                except ValueError as e:item.update(warning=str(e))
            if q['kind']=='periodicNEO':
                try:
                    q=prepared(q)
                    p,b=module('periodic_neo')['validate'](q)
                    item.update(kPoints=math.prod(b['mesh']),quantumNuclei=len(q['sites']),memoryBudgetMB=p['memoryMB'])
                except (ValueError,TypeError,KeyError) as e:item.update(warning=str(e))
            items.append(item)
        return items

    def convergence(self,rows=None,metric=None,tolerance=None,axes=None):
        rows=list(self.monitor(detail=True)) if rows is None else rows
        axes=axes or ['bands.mesh','mesh','bands.basis','bands.precision','precision','edgeMesh','fftMesh','toleranceHa','sites','exponents',
                      'bands.repeat','clusterRadiusA','quantumRadiusA','basis','pyscf.activeOrbitals']
        if tolerance is not None and (type(tolerance) not in (int,float) or not math.isfinite(tolerance) or tolerance<0):
            raise ValueError('Specify a finite, non-negative tolerance in metric units')
        if tolerance is not None and not metric:raise ValueError('Specify the metric for this tolerance')
        report=[]
        for axis in axes:
            groups={}
            for r in rows:
                q=json.loads(encode(r['input']))
                parts=axis.split('.')
                obj=q
                for a in parts[:-1]:obj=obj.get(a,{}) if isinstance(obj,dict) else {}
                if not isinstance(obj,dict) or parts[-1] not in obj:continue
                v=obj.pop(parts[-1])
                groups.setdefault(digest([q,r['versions']]),[]).append((v,r))
            for g in groups.values():
                if len({encode(v) for v,_ in g})<2:continue
                keys=[metric] if metric else sorted(set.union(*(set(r['metrics']) for _,r in g)))
                for key in keys or [None]:
                    valid=[(v,r) for v,r in g if r['status']=='complete' and key in r['metrics']]
                    vals=[r['metrics'][key] for _,r in valid]
                    span=max(vals)-min(vals) if len(vals)>1 else None
                    missing={encode(v) for v,_ in g}-{encode(v) for v,_ in valid}
                    status='incomplete' if missing or len(vals)<2 else ('measured' if tolerance is None else
                        'within-sampled-tolerance' if span<=tolerance else 'refine')
                    report.append(dict(axis=axis,metric=key,span=span,tolerance=tolerance,status=status,
                                       excludedIds=[r['id'] for _,r in g if r['status']!='complete'],
                                       ids=[r['id'] for _,r in g],values=[v for v,_ in g]))
        return report

    def compare(self,metric,ids=None):
        rows=Results(self,ids).records if ids else list(self.monitor(detail=True))
        items=[dict(id=r['id'],method=r['method'],value=r['metrics'][metric]) for r in rows
               if r['status']=='complete' and metric in r['metrics']]
        if not items:raise ValueError('No completed jobs with this metric')
        a=[i['value'] for i in items]
        return dict(metric=metric,items=items,minimum=min(a),maximum=max(a),mean=statistics.mean(a),
                    spread=max(a)-min(a),warning='Descriptive only. Check method and structure before physical comparison.')

    def figure(self,rows,metric=None):
        from html import escape
        completed=[r for r in rows if r['status']=='complete' and r['metrics']]
        if not completed:raise ValueError('No completed calculations with numeric metrics')
        if not metric:
            metric=next((k for k in ['deltaGapMeV','deltaEnergyMeV','energyHa','gapEV'] if k in completed[0]['metrics']),
                        next(iter(completed[0]['metrics'])))
        pts=[(r['id'],r['metrics'][metric]) for r in completed if metric in r['metrics']]
        if not pts:raise ValueError('Metric not found')
        lo=min(p[1] for p in pts);hi=max(p[1] for p in pts)
        pad=(hi-lo)*.08 or max(abs(hi)*.01,1e-6)
        lo-=pad;hi+=pad
        fig=['<svg xmlns="http://www.w3.org/2000/svg" width="920" height="500" viewBox="0 0 920 500">',
             '<rect width="100%" height="100%" fill="white"/><g font-family="Arial,sans-serif" font-size="16" fill="#16181c">',
             '<path fill="none" stroke="black" d="M170 58H880V423H170Z"/>',
             f'<text x="170" y="33">{escape(metric)}</text><text x="531" y="480" text-anchor="middle">Completed calculation index</text>']
        for i in range(6):
            y=423-73*i
            fig.append(f'<path d="M170 {y}h8" stroke="black"/><text x="160" y="{y+5}" text-anchor="end">{lo+(hi-lo)*i/5:.9g}</text>')
        for i,(ident,v) in enumerate(pts):
            x=170+710*(i+.5)/len(pts)
            y=423-365*(v-lo)/(hi-lo)
            fig.append(f'<circle cx="{x}" cy="{y}" r="4"><title>{ident}  {v}</title></circle>')
            if i%max(1,math.ceil(len(pts)/12))==0:fig.append(f'<text x="{x}" y="448" text-anchor="middle">{i+1}</text>')
        out=self.path/('figure-'+digest([metric,pts])[:20]+'.svg')
        if not out.exists():
            with out.open('x',encoding='utf8') as f:f.write(''.join(fig)+'</g></svg>')
        return str(out)

    def validate(self,**params):
        return Results(self,[r['id'] for r in self.monitor()]).validate(**params)

    def export(self,kind='publication',*,metric=None,tolerance=None,axes=None):
        if kind!='publication':raise ValueError('Use publication')
        rows=list(self.monitor(detail=True))
        if not rows:raise ValueError('No records')
        replay="""from pathlib import Path
import json
from aether_research import Study
folder = Path(__file__).parent
manifest = json.loads((folder / 'study-replay.json').read_text(encoding='utf8'))
s = Study(manifest['title']+' / replication', root=folder.parent/'replication',timeout=manifest['timeout'])
failed = False
for ref in manifest['jobs']:
    r = s.run(ref['input'], force=True)
    diff = {k:v-ref['metrics'][k] for k,v in r['metrics'].items() if k in ref['metrics']}
    print(ref['id'],r['id'],r['status'],r['error'],'version match',r['versions']==ref['versions'],'deltas',diff)
    failed |= r['status']!='complete' or ref['metrics'].keys()!=r['metrics'].keys()
if failed: raise SystemExit('Some calculations failed or metrics are missing')
"""
        # Replay reads the bundled input archive and runs the same local-only dispatcher.
        payload=dict(title=self.title,timeout=self.timeout,jobs=[{k:r[k] for k in ('id','input','metrics','versions')} for r in rows if r['status']=='complete'])
        replay=replay.replace("json.loads((folder / 'study-replay.json').read_text(encoding='utf8'))",
                              'json.loads('+repr(encode(payload))+')')
        out=module('publication_bundle')['export'](self.path,self.title,rows,
           self.convergence(rows,metric,tolerance,axes),replay=replay)
        self.note('export',dict(directory=Path(out['directory']).name,
                            manifestHash=hashlib.sha256(Path(out['manifest']).read_bytes()).hexdigest(),
                            jobs={r['id']:digest(r) for r in rows}))
        return out

    def audit(self):
        prior=[v for v in self.events() if v['category']=='export']
        if not prior:return dict(ok=False,reason='No verified export yet')
        last=prior[-1]['text']
        old=last['jobs']
        if not re.fullmatch(r'publication(?:-[0-9]+)?',last['directory']):raise ValueError('Invalid publication event')
        rows={r['id']:digest(r) for r in self.monitor(detail=True)}
        report=module('publication_bundle')['audit'](self.path/last['directory'])
        report.update(newJobs=sorted(set(rows)-set(old)),staleJobs=sorted(k for k in old if old[k]!=rows.get(k)))
        file=self.path/last['directory']/'provenance.json'
        report['sameManifest']=file.is_file() and hashlib.sha256(file.read_bytes()).hexdigest()==last.get('manifestHash')
        report['ok']=bool(report['ok'] and rows==old and report['sameManifest'])
        if not report['ok']:
            affected=report['newJobs']+report['staleJobs']
            report['review']=['manuscript.html','manuscript.tex','supporting_information.pdf','tables','figures','convergence'] if affected else report.get('changed',[])+report.get('missing',[])
        return report


if __name__=='__main__' and sys.argv[1:]==['--worker']:
    # Isolate native and Python log output from the JSON response.
    output=os.dup(1)
    os.dup2(2,1)
    try:
        job=json.loads(sys.stdin.buffer.read())
        result=execute(job)
        with os.fdopen(output,'wb') as stream:stream.write(encode(result).encode())
    except Exception as error:
        print(type(error).__name__+': '+str(error),file=sys.stderr)
        sys.exit(1)

