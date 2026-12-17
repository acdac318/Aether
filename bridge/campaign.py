"""A local, resumable photophysics investigation. No remote commands or services."""
from pathlib import Path
import argparse
import concurrent.futures
import contextlib
import hashlib
import importlib.metadata
import json
import math
import os
import runpy
import subprocess
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
def encode(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True, separators=(',', ':'))

def sha(obj):
    return hashlib.sha256(encode(obj).encode()).hexdigest()

def write(path, data):
    stage=path.with_name('.'+uuid.uuid4().hex+'.tmp')
    stage.write_text(data,encoding='utf8')
    stage.replace(path)

def plan(request):
    allowed={'goal','atoms','charge','basis','isotopeAtom','dielectrics','cpuHours','workers','memoryMB','timeout','roots','steps','root','method'}
    if not isinstance(request,dict) or set(request)-allowed:
        raise ValueError('Unknown fields in request')
    p=dict(goal='emission',charge=0,basis='sto-3g',method='rhf',dielectrics=[],cpuHours=0.25,workers=1,
           memoryMB=1024,timeout=180,roots=3,root=1,steps=15)
    p.update(request)
    if p['goal']!='emission' or p['basis'] not in ('sto-3g','3-21g','6-31g','6-31g*','6-31g**','def2-svp','cc-pvdz') or p['method'] not in ('rhf','pbe0','b3lyp'):
        raise ValueError('Select emission with a supported TDA method and basis')
    def integer(n,low,high):
        return type(n) is int and low<=n<=high
    def number(n,low,high):
        return type(n) in (int,float) and low<=n<=high
    for key,lo,hi in [('charge',-5,5),('workers',1,4),('timeout',2,7200),('memoryMB',512,32768),('roots',1,10),('root',1,10),('steps',1,60)]:
        if not integer(p[key],lo,hi):raise ValueError(key)
    if p['root']>p['roots'] or not number(p['cpuHours'],.001,1000):raise ValueError('Check root and CPU budget')
    if not isinstance(p['dielectrics'],list) or len(p['dielectrics'])>8 or any(not number(e,1.01,200) for e in p['dielectrics']):raise ValueError('dielectrics')
    atoms=p.get('atoms')
    elements='X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split()
    if not isinstance(atoms,list) or not 2<=len(atoms)<=24 or not all(
        isinstance(a,dict) and set(a)==set(('el','x','y','z')) and a['el'] in elements[1:] and all(number(a[k],-1000,1000) for k in 'xyz') for a in atoms):
        raise ValueError('Provide 2–24 H–Ar atoms in angstrom')
    if (sum(elements.index(a['el']) for a in atoms)-p['charge'])%2:raise ValueError('Requires a singlet with an even electron count')
    base=dict(atoms=atoms,charge=p['charge'],multiplicity=1,method=p['method'],basis=p['basis'],memoryMB=p['memoryMB'],cores=1)
    jobs={'vertical':dict(base,kind='TDA',roots=p['roots'],root=p['root']),
          'relax':dict(base,kind='TDA',roots=p['roots'],root=p['root'],track=True,steps=p['steps'])}
    if 'isotopeAtom' in p:
        n=p['isotopeAtom']
        if not integer(n,1,len(atoms)) or atoms[n-1]['el']!='H':raise ValueError('Use the one-based atom number of H')
        for isotope in ['H','D']:
            jobs['nuclear-'+isotope]=dict(base,kind='NEO-HF',method='rhf',nuclei=[dict(atom=n,isotope=isotope)])
    for i,eps in enumerate(p['dielectrics']):
        jobs['solvent-'+str(i+1)]=dict(base,kind='ddCOSMO',epsilon=eps,roots=p['roots'])
    return p,jobs

def compute(spec):
    if spec['kind']!='ddCOSMO':
        return runpy.run_path(str(HERE/'theory.py'))['calculate'](spec,advanced=True)
    from pyscf import gto,scf,dft,solvent,lib
    import numpy as np
    lib.num_threads(1)
    m=gto.M(atom=[(a['el'],tuple(a[k] for k in 'xyz')) for a in spec['atoms']],charge=spec['charge'],
            spin=0,basis=spec['basis'],max_memory=spec['memoryMB'],verbose=0,unit='Angstrom')
    if m.nao>80 or np.min(gto.inter_distance(m)+np.eye(m.natm)*100)<.45:raise ValueError('Limit 80 AOs. Check geometry.')
    mf=solvent.ddCOSMO(scf.RHF(m) if spec['method']=='rhf' else dft.RKS(m,xc=spec['method']))
    mf.chkfile=None  # Solvated TDA receives the converged reference in memory.
    mf.with_solvent.eps=spec['epsilon']
    mf.conv_tol=1e-11
    mf.kernel()
    if not mf.converged:raise ValueError('Solvated SCF failed')
    td=mf.TDA()
    if not getattr(td,'with_solvent',None):raise ValueError('Solver lacks solvent response')
    td.nstates=spec['roots']
    td.kernel()
    if len(td.e)!=spec['roots'] or np.min(td.e)<=0 or not np.all(td.converged):raise ValueError('Unreliable solvent roots')
    return dict(energyHa=float(mf.e_tot),epsilonStatic=float(mf.with_solvent.eps),epsilonResponse=float(td.with_solvent.eps),
                states=[dict(root=i,excitationEV=float(e*27.211386245981),oscillatorStrength=float(f)) for i,(e,f) in enumerate(zip(td.e,td.oscillator_strength()),1)],
                warnings=['ddCOSMO vertical response only. Root order can change across solvents.'])

def launch(name,spec,limit):
    env={**os.environ,**{k:'1' for k in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')}}
    begin=time.monotonic()
    entry=dict(name=name,input=spec,status='failed')
    try:
        result=subprocess.run([sys.executable,'-I','-B','-X','utf8',str(Path(__file__).resolve()),'--worker'],
            input=encode(spec),capture_output=True,text=True,encoding='utf8',timeout=limit,env=env)
        if result.returncode:raise ValueError(result.stderr.strip().splitlines()[-1][:450])
        value=json.loads(result.stdout)
        if not math.isfinite(value['energyHa']):raise ValueError('Nonfinite energy')
        entry.update(status='review' if value.get('converged') is False else 'done',result=value)
    except subprocess.TimeoutExpired:
        entry.update(error='Wall-time reservation expired')
    except Exception as e:
        entry.update(error=str(e))
    entry['reservedSeconds']=limit
    entry['elapsedSeconds']=time.monotonic()-begin
    return entry

def report(directory,ledger):
    rows=ledger['records']
    ok={r['name']:r['result'] for r in rows if r['status']=='done'}
    lines=['# Aether · Emission study', '', 'Run SHA-256  '+ledger['digest'],'',
           'Local CPU / PySCF. Input coordinates in Å. Inspect the complete settings, warnings and results in handoff.json.','',
           '|Calculation|Model|Status|Seconds|Energy (Ha)|','|---|---|---|---:|---:|']
    for r in rows:
        job=r['input']
        lines.append('|{}|{} · {}/{}|{}|{:.3f}|{}|'.format(r['name'],job['kind'],job['method'],job['basis'],r['status'],
            r.get('elapsedSeconds',0),r.get('result',{}).get('energyHa','—')))
    lines+=['','## Interpretation','']
    if 'vertical' in ok:
        states=ok['vertical']['states']
        peak=max(states,key=lambda s:s['oscillatorStrength'])
        lines+=['Largest computed absorption strength at root {} ({:.5f} eV, f = {:.6f}).'.format(peak['root'],peak['excitationEV'],peak['oscillatorStrength'])]
        if states[ledger['request']['root']-1]['oscillatorStrength']<1e-5:
            lines.append('Target is nearly dark at this geometry. A vertical gap is insufficient evidence of fluorescence.')
        top=max(s['excitationEV'] for s in states)*1.07
        ymax=max(1e-9,max(s['oscillatorStrength'] for s in states))
        svg=['<svg xmlns="http://www.w3.org/2000/svg" width="920" height="470" viewBox="0 0 920 470"><title>Vertical absorption</title><desc>'+ledger['digest']+'</desc><rect width="920" height="470" fill="white"/><g font-family="sans-serif" fill="#252737" font-size="16"><text x="52" y="40">Oscillator strength</text><path d="M66 60V384H875" stroke="#252737" fill="none"/>']
        for i in range(6):
            svg.append(f'<text x="50" y="{387-i*62}" text-anchor="end">{i*ymax/5:.3g}</text><text x="{66+i*160}" y="407" text-anchor="middle">{i*top/5:.2f}</text>')
        for s in states:
            x=66+800*s['excitationEV']/top
            svg.append(f'<path d="M{x} 384v{-310*s["oscillatorStrength"]/ymax}" stroke="#126785" stroke-width="4"><title>Root {s["root"]}</title></path>')
        svg+=['<text x="462" y="446" text-anchor="middle">Excitation energy (eV)</text></g></svg>']
        write(directory/'absorption.svg',''.join(svg))
    if 'relax' in ok and 'verticalEmissionEV' in ok['relax']:
        lines.append('Gas-phase vertical emission at the relaxed geometry = {:.6f} eV. Verify a minimum and inspect state tracking.'.format(ok['relax']['verticalEmissionEV']))
    else:lines.append('Emission unresolved. Verify the relaxation and target state before drawing conclusions.')
    if 'nuclear-H' in ok and 'nuclear-D' in ok:
        delta=ok['nuclear-D']['energyHa']-ok['nuclear-H']['energyHa']
        lines.append(f'Ground-state NEO-HF difference E(D) − E(H) = {delta:.9g} Ha. This quantity alone does not predict an emission isotope shift.')
    if any(k.startswith('solvent') for k in ok):
        lines.append('Solvation results are vertical absorption probes. Check root character and response dielectric before comparison.')
        lines+=['','|Medium|Static ε|Response ε|Root|Vertical gap (eV)|f|','|---|---:|---:|---:|---:|---:|']
        for k,result in ok.items():
            if k.startswith('solvent') or k=='vertical':
                for state in result['states']:
                    lines.append('|{}|{}|{}|{}|{:.6f}|{:.6g}|'.format(k,result.get('epsilonStatic',1),result.get('epsilonResponse',1),state['root'],state['excitationEV'],state['oscillatorStrength']))
    lines+=['','## Review and handoff','']
    for r in rows:
        for warning in r.get('result',{}).get('warnings',[]):lines.append('- '+r['name']+' · '+warning)
        if r.get('error'):lines.append('- '+r['name']+' · '+r['error'])
    lines+=['','Remaining or unresolved tasks: '+(', '.join(ledger['pending']) or 'none'),
            'The study omits spin–orbit coupling, nonradiative rates and absolute quantum yield. Test basis convergence before interpretation.']
    write(directory/'report.md','\n'.join(lines)+'\n')

def run(request,directory,execute=False,max_new=None):
    p,jobs=plan(request)
    directory=Path(directory)
    versions={k:importlib.metadata.version(k) for k in ('numpy','scipy','pyscf')}
    sources={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in HERE.glob('*.py')}
    identity=sha([p,jobs,versions,sources,sys.version])
    info=dict(format='aether.campaign.v1',digest=identity,request=p,jobs=jobs,versions=versions,sources=sources,
              maxWorkerSeconds=p['cpuHours']*3600,requestedMemoryMB=p['memoryMB']*p['workers'])
    if not execute:return info
    directory.mkdir(parents=True,exist_ok=True)
    file=directory/'handoff.json'
    lock=directory/'campaign.lock'
    if not file.exists() and any(directory.iterdir()):raise ValueError('Choose a new or empty campaign directory.')
    with lock.open('x') as f:f.write(str(os.getpid()))
    try:
        if file.exists():
            ledger=json.loads(file.read_text(encoding='utf8'))
            seal=ledger.pop('checksum')
            if sha(ledger)!=seal or any(ledger[k]!=v for k,v in info.items()):raise ValueError('Handoff checksum, request or runtime changed. Use a new directory.')
        else:ledger={**info,'records':[],'pending':list(jobs),'spent':0}
        def save():
            ledger['pending']=[n for n in jobs if not any(x['name']==n and x['status']=='done' for x in ledger['records'])]
            write(file,encode({**ledger,'checksum':sha(ledger)}))
            report(directory,ledger)
        save()
        queue=list(ledger['pending'])
        if max_new is not None:
            if not isinstance(max_new,int) or max_new<0:raise ValueError('Invalid task limit')
            queue=queue[:max_new]
        while queue:
            batch=[]
            for _ in range(min(p['workers'],len(queue))):
                limit=min(p['timeout'],int(info['maxWorkerSeconds']-ledger['spent']))
                if limit<2:break
                name=queue.pop(0)
                # Charge reservations before launch, including a crash between launches.
                ledger['spent']+=limit
                job=dict(name=name,status='reserved',input=jobs[name],reservedSeconds=limit)
                ledger['records'].append(job);batch.append(job)
            if not batch:break
            save()
            with concurrent.futures.ThreadPoolExecutor(len(batch)) as pool:
                futures={pool.submit(launch,j['name'],j['input'],j['reservedSeconds']):j for j in batch}
                for future in concurrent.futures.as_completed(futures):
                    r=future.result()
                    ledger['spent']+=r['elapsedSeconds']-r['reservedSeconds']
                    futures[future].update(r);save()
        return dict(digest=identity,remaining=ledger['pending'],workerSeconds=ledger['spent'],records=len(ledger['records']))
    finally:lock.unlink()

if __name__=='__main__':
    if sys.argv[1:]==['--worker']:
        with contextlib.redirect_stdout(sys.stderr):
            result=compute(json.load(sys.stdin))
        print(encode(result))
    else:
        cli=argparse.ArgumentParser(description=__doc__)
        cli.add_argument('request',type=Path)
        cli.add_argument('directory',type=Path)
        cli.add_argument('--execute',action='store_true')
        cli.add_argument('--max-new',type=int,help='Pause after this many new tasks')
        args=cli.parse_args()
        print(encode(run(json.loads(args.request.read_text(encoding='utf-8-sig')),args.directory,args.execute,args.max_new)))
