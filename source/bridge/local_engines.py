"""Strict scalar molecular jobs. Only an operator can choose local executable paths."""
import hashlib, json, math, os, re, subprocess, tempfile, sys
from pathlib import Path

SYMBOLS='X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split()
def check(ok,why):
    if not ok:raise ValueError(why)
def sha(data):return hashlib.sha256(data).hexdigest()

def coordinates(q):
    check(not set(q)-{'kind','basis','method','charge','multiplicity','atoms','task','memoryMB','cores','maxSeconds'},'Unknown external engine control')
    check(q['kind'] in ('orca','psi4'),'Unknown engine')
    check(q.get('basis') in ('sto-3g','3-21g','6-31g','cc-pvdz','def2-svp'),'Specify a supported orbital basis')
    check(q.get('method') in ('rhf','uhf','mp2') and q.get('task','sp') in ('sp','freq'),'Supported methods are RHF, UHF and restricted MP2')
    check(q.get('task','sp')!='freq' or q['method']=='rhf','Use RHF for the frequency route')
    check(q.get('cores',1)==1 and type(q.get('cores',1))==int,'Local adapter uses one core')
    check(type(q.get('memoryMB',1024))==int and 256<=q.get('memoryMB',1024)<=4096,'Choose 256–4096 MB')
    check(type(q.get('maxSeconds',120))==int and 1<=q.get('maxSeconds',120)<=1800,'Check local time budget')
    c,m=q.get('charge'),q.get('multiplicity')
    check(type(c)==type(m)==int and m>0 and abs(c)<=32,'Specify charge and multiplicity')
    check(q['method']=='uhf' or m==1,'Use UHF for open shell')
    atoms=q.get('atoms')
    check(type(atoms)==list and 1<=len(atoms)<=64,'Supply 1–64 Cartesian sites in angstrom')
    lines=[]
    pts=[]
    ne=-c
    for a in atoms:
        check(isinstance(a,dict) and set(a)=={'el','x','y','z'} and a['el'] in SYMBOLS[1:],'Check element or coordinates')
        xyz=[a[d] for d in 'xyz']
        check(all(type(x) in (int,float) and math.isfinite(x) and abs(x)<1e4 for x in xyz),'Invalid coordinates')
        check(all(math.dist(r,xyz)>1e-6 for r in pts),'Duplicate sites')
        pts.append(xyz)
        lines.append(a['el']+' '+' '.join(format(x,'.17g') for x in xyz))
        ne+=SYMBOLS.index(a['el'])
    check(ne>0 and ne>=m-1 and (ne-m+1)%2==0,'Check electron count and spin')
    return f'{c} {m}\n'+'\n'.join(lines)+'\n'

def deck(q):
    geom=coordinates(q)
    if q['kind']=='psi4':return geom+'units angstrom\nsymmetry c1\nno_com\nno_reorient\n'
    method={'rhf':'RHF','uhf':'UHF','mp2':'MP2'}[q['method']]
    task='Freq' if q.get('task')=='freq' else 'SP'
    return f"! {method} {q['basis']} VeryTightSCF NoAutoStart NoRI {task}\n%maxcore {q.get('memoryMB',1024)}\n* xyz "+geom+'*\n'

def parse_orca(text,q):
    check('ORCA TERMINATED NORMALLY' in text and 'SCF CONVERGED AFTER' in text and
          not re.search('SCF NOT CONVERGED|SCF DID NOT CONVERGE|SCF NOT FULLY CONVERGED',text,re.I),'Incomplete ORCA job or SCF failed')
    energies=re.findall(r'FINAL SINGLE POINT ENERGY\s+([-+0-9.eE]+)',text)
    version=re.search(r'Program Version\s+([\w.-]+)',text)
    check(len(energies)==1 and version and math.isfinite(float(energies[0])),'Missing or ambiguous ORCA energy/version')
    data=dict(energyHa=float(energies[0]),version=version[1],converged=True)
    freq=[float(v) for v in re.findall(r'^\s*\d+:\s+([-\d.]+)\s+cm\*\*-1',text,re.M)]
    if q.get('task')=='freq':
        check(len(freq)==3*len(q['atoms']),'Incomplete frequency table')
        data['frequenciesCm']=freq
    if q['method']=='rhf':
        rows=re.findall(r'^\s*\d+\s+([02]\.0+)\s+([-\d.]+)\s+([-\d.]+)\s*$',text.split('ORBITAL ENERGIES')[-1].split('E(eV)')[-1].strip().split('\n\n')[0],re.M)
        occ=[float(x[2]) for x in rows if float(x[0])>0]
        virt=[float(x[2]) for x in rows if float(x[0])==0]
        if occ and virt:data.update(homoEV=max(occ),lumoEV=min(virt),orbitalGapEV=min(virt)-max(occ))
    return data

def binary(engine):
    name={'orca':'AETHER_ORCA_BIN','psi4':'AETHER_PSI4'}[engine]
    p=Path(os.environ.get(name,''))
    check(p.is_absolute() and p.is_file() and os.access(p,os.X_OK),'Operator must set '+name+' to a trusted installed executable')
    return p.resolve()

def crosscheck(study,spec,max_new,workers,cores,memory):
    check(type(max_new)==int and max_new>=0,'Invalid job budget')
    check(isinstance(spec,dict) and set(spec)=={'engines','atoms','basis','charge','multiplicity','method','toleranceHa'},'Declare engines, exact geometry, basis, charge, multiplicity, method and toleranceHa')
    engines=spec['engines']
    check(isinstance(engines,list) and 2<=len(engines)<=3 and all(k in ('pyscf','orca','psi4') for k in engines)
          and len(set(engines))==len(engines),'Choose distinct local engines')
    tol=spec['toleranceHa']
    check(type(tol) in (float,int) and math.isfinite(tol) and tol>0,'Set an absolute tolerance in Ha')
    # Frozen cores and the spherical/Cartesian d-shell convention can differ across solvers.
    check(spec['method'] in ('rhf','uhf') and spec['basis'] in ('sto-3g','3-21g','6-31g'),'Use an unpolarized HF reference')
    settings={k:spec[k] for k in ('atoms','basis','charge','multiplicity','method')}
    coordinates(dict(kind='orca',**settings))
    jobs=[dict(kind=k,**settings) for k in engines]
    study._workflow_limits([dict(id=j['kind'],input=j) for j in jobs],workers,cores,memory)
    absent=[k for k in engines if k!='pyscf' and not isinstance(study.env.get(k),dict) or k=='pyscf' and not study.env.get(k)]
    answer=dict(state='preview',jobs=jobs,unavailable=absent,toleranceHa=tol,physicalConvergence='unresolved',
                scope='Same Cartesian input and HF basis label. Internal thresholds and state selection may differ. Check spin and occupations.')
    if not max_new:return answer
    check(not absent,'Configure locally installed engines first: '+', '.join(absent))
    planned=study.plan(jobs)
    study.resume(planned.ids,max_new=max_new,workers=workers,max_cores=cores,max_memory_mb=memory)
    records=planned.records
    answer['results']={r['method']:{k:r.get(k) for k in ('id','digest','metrics','status','wallSeconds','error')} for r in records}
    answer['state']='blocked' if any(r['status'] in ('failed','excluded') for r in records) else 'paused'
    if len(records)==len(engines) and all(r['status']=='complete' and 'energyHa' in r['metrics'] for r in records):
        vals=[r['metrics']['energyHa'] for r in records]
        spread=max(vals)-min(vals)
        answer.update(state='complete',spreadHa=spread,withinTolerance=spread<=tol)
    study.note('engine-comparison',answer)
    return answer

# One record, one physical quantity. Reject unsupported quantities and absent evidence.
OBSERVABLES={
    'energy':('energyHa','Ha',r'total (?:electronic |scf )?energy|single.point energy|全エネルギー|総エネルギー'),
    'orbitals':('orbitalGapEV','eV',r'frontier (?:molecular )?orbital (?:gap|separation|spacing)|homo.{0,32}lumo|lumo.{0,32}homo|highest occupied.{0,60}lowest (?:unoccupied|vacant)|軌道間隔|軌道ギャップ'),
    'vibrations':('frequenciesCm','cm^-1',r'vibrational (?:frequency|frequencies|wavenumber|mode)|harmonic (?:frequency|frequencies|stretch)|stretching|wavenumber|振動数|波数|伸縮振動'),
    'voltage':('voltageV','V',r'insertion voltage|intercalation voltage|挿入電圧'),
    'dipole':('dipoleDebye','D',r'dipole moment|双極子モーメント')}
def identify(text):
    task=text.lower()
    hits=[k for k,(_,_,pattern) in OBSERVABLES.items() if re.search(pattern,task)]
    if len(hits)!=1:return None
    if hits==['orbitals']:
        task=re.sub(r'energy difference between (?:the )?homo and (?:the )?lumo|homo.{0,8}lumo (?:energy )?difference|homo.{0,8}lumo(?:の|間の)?(?:エネルギー)?差','gap',task)
    if re.search(r'\b(?:delta|shift|change|barrier|transition|reaction|binding|relative|thermal|rate|yield|intensity|splitting|absorption|emission|dissociation|overtone|anharmonic|zpe|gradient|optimization)\b|差|変化|遷移|experimental|measured|optical|activation|free energy|difference|isotope shift|zero.point|fundamental|実測|実験|吸収|光学|自由エネルギー|同位体|分裂|速度定数|勾配|最適化|非調和|基本振動',task):
        return None
    return hits[0]

def observable(record,spec):
    check(type(spec)==dict and not set(spec)-{'goal','action','unit','value','modeIndex'},'Provide goal, optional action, unit, value and zero-based modeIndex')
    text=spec.get('goal')
    check(type(text)==str and 0<len(text.strip())<=1500,'Give a single observable as goal')
    task=text.lower()
    key=identify(text)
    def reject(reason,**fields):
        return dict(status='withheld',reason=reason,**fields)
    if not key:
        return reject('Choose one computed quantity. Experimental values, shifts and derived quantities require a separate comparison.')
    field,unit,_=OBSERVABLES[key]
    request=dict(action=key,unit=unit,field=field)
    if spec.get('action',key)!=key or spec.get('unit',unit)!=unit:
        return reject('Check the requested observable and unit before reporting a value.',expected=request)
    if record['status']!='complete' or record['result'].get('converged') is False:
        return reject('No converged calculation available.',expected=request)
    value=record['metrics'].get(field)
    if key=='orbitals' and record['input'].get('kind')=='pyscf' and record['input'].get('method')=='rhf':
        levels=record['result'].get('orbitals',[])
        occ=[x['energy'] for x in levels if x.get('occupation')==2]
        virt=[x['energy'] for x in levels if x.get('occupation')==0]
        if occ and virt and len(occ)+len(virt)==len(levels):
            value=(min(virt)-max(occ))*27.211386245988
            request['formula']='(min virtual - max occupied) in Ha x 27.211386245988 eV/Ha'
    if key=='dipole':
        vector=record['result'].get('dipole') or []
        if record['result'].get('dipoleUnit')!='D' or len(vector)!=3 or not all(type(v) in (int,float) and math.isfinite(v) for v in vector):
            return reject('No reference dipole vector in Debye.')
        value=math.hypot(*vector)
        request['source']='SCF reference vector norm'
    if key=='vibrations':
        modes=record['result'].get(field) or []
        if record['input'].get('kind')=='pyscf':modes=record['result'].get('frequencies') or []
        if not modes:return reject('Run a frequency calculation first.',expected=request)
        i=spec.get('modeIndex')
        if i is None and len(record['input'].get('atoms',[]))==2 and not re.search('imaginary|虚振動',task):
            if max(modes)<=0 or min(modes)<-1.0:return reject('Inspect nonpositive or imaginary modes before assigning a stretch.')
            i=modes.index(max(modes))
        if type(i)!=int or not 0<=i<len(modes):
            return reject('Select a zero-based modeIndex after inspecting modes.',count=len(modes))
        value=modes[i]
        request['modeIndex']=i
    elif 'modeIndex' in spec:return reject('Mode index only applies to vibrations.')
    if type(value) not in (float,int) or not math.isfinite(value):
        return reject('No matching quantity in this record. Do not relabel an energy.',expected=request)
    if 'value' in spec:
        claimed=spec['value']
        if type(claimed) not in (float,int) or not math.isfinite(claimed) or 'unit' not in spec or claimed!=value:
            return reject('Claim differs from stored value. Request the original value before rounding.',expected=request)
    return dict(status='matched',value=value,**request,physicalConvergence='unresolved',warnings=record['result'].get('warnings',[]))

def via_wsl(engine):
    return os.name=='nt' and engine=='orca' and bool(os.environ.get('AETHER_ORCA_WSL'))

def relay(q=None):
    host=Path(__file__).resolve()
    exe=os.environ['AETHER_ORCA_WSL']
    check(re.fullmatch(r'/[a-zA-Z0-9./_+-]+',exe) and '..' not in exe.split('/'),'Use a trusted absolute Linux ORCA path')
    args=[str(Path(os.environ['SystemRoot'])/'System32/wsl.exe'),'--cd',str(host.parent),'--exec','/usr/bin/python3','-I','-B',host.name,'--local-orca',exe]
    p=subprocess.run(args,input=json.dumps(q,allow_nan=False).encode(),capture_output=True,timeout=30+(q or {}).get('maxSeconds',120))
    check(p.returncode==0,'WSL ORCA adapter failed. '+p.stderr.decode('utf8','replace')[-400:])
    return json.loads(p.stdout)

def file_digest(p):
    h=hashlib.sha256()
    with p.open('rb') as src:
        for block in iter(lambda:src.read(1024**2),b''):h.update(block)
    return h.hexdigest()

def identity(engine):
    if via_wsl(engine):return relay()
    p=binary(engine)
    result=dict(binarySHA256=file_digest(p),installation=os.environ.get('AETHER_'+engine.upper()+'_BUILD','unspecified'))
    if engine=='psi4':
        # The configured executable is the interpreter, not the numerical library.
        path=subprocess.run([str(p),'-I','-B','-X','utf8','-c',
            "import importlib.util as u; print(u.find_spec('psi4').origin)"],capture_output=True,timeout=15)
        check(path.returncode==0,'Check Psi4 in the configured interpreter')
        directory=Path(path.stdout.decode().strip()).parent
        libs=[x for x in directory.glob('core*') if x.suffix in ('.pyd','.so','.dylib')]
        check(len(libs)==1,'Expected exactly one Psi4 numerical library')
        result.update(coreSHA256=file_digest(libs[0]),moduleSHA256=file_digest(directory/'__init__.py'))
    return result

def psi4_run(q):
    import psi4
    psi4.set_num_threads(1)
    psi4.set_memory(str(q.get('memoryMB',1024))+' MB')
    psi4.core.set_output_file('psi4.out',False)
    mol=psi4.geometry(deck(q))
    psi4.set_options({'basis':q['basis'],'reference':'uhf' if q['method']=='uhf' else 'rhf','scf_type':'pk',
                       'mp2_type':'conv','e_convergence':1e-10,'d_convergence':1e-9,'fail_on_maxiter':True})
    method='mp2' if q['method']=='mp2' else 'scf'
    run=psi4.frequency if q.get('task')=='freq' else psi4.energy
    options={'dertype':1} if q.get('task')=='freq' else {}
    energy,wfn=run(method,molecule=mol,return_wfn=True,**options)
    data=dict(energyHa=float(energy),version=psi4.__version__,converged=True)
    if q['method']=='rhf':
        eps=list(wfn.epsilon_a().to_array())
        n=wfn.nalpha()
        if 0<n<len(eps):
            h,l=(float(eps[i])*27.211386245988 for i in (n-1,n))
            data.update(homoEV=h,lumoEV=l,orbitalGapEV=l-h)
    if q.get('task')=='freq':
        data['derivative']='central differences of analytic gradients'
        data['frequenciesCm']=[float(x.real if not x.imag else -abs(x.imag)) for x in wfn.frequency_analysis['omega'].data]
    Path('answer.json').write_text(json.dumps(data,allow_nan=False),encoding='utf8')

def calculate(q):
    inp=deck(q)
    engine=q['kind']
    if via_wsl(engine):return relay(q)
    p=binary(engine)
    with tempfile.TemporaryDirectory(prefix='aether-engine-') as tmp:
        path=Path(tmp)
        (path/'job.inp').write_text(inp,encoding='ascii')
        args=[str(p),'job.inp'] if engine=='orca' else [str(p),'-I','-B','-X','utf8',str(Path(__file__).resolve()),'--psi4']
        env={k:v for k,v in os.environ.items() if k.upper() in ('PATH','SYSTEMROOT','WINDIR','LD_LIBRARY_PATH','LANG','LC_ALL')}
        if engine=='psi4' and os.name=='nt':
            env['PATH']=os.pathsep.join([str(p.parent/'Scripts'),str(p.parent/'Library/bin'),str(p.parent),env.get('PATH','')])
        env.update(USERNAME='aether-worker',PYTHONIOENCODING='utf-8',PYTHONUTF8='1',USERPROFILE=tmp,HOME=tmp,TMP=tmp,TEMP=tmp,TMPDIR=tmp,PSI_SCRATCH=tmp,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
        with (path/'log').open('wb') as f:
            run=subprocess.run(args,cwd=tmp,env=env,timeout=q.get('maxSeconds',120),stdout=f,stderr=f,input=json.dumps(q).encode())
        out=(path/'log').read_text(encoding='utf8',errors='replace')
        check(run.returncode==0,'Engine failed. Inspect basis availability and installation. '+out[-2100:])
        if engine=='orca':data=parse_orca(out,q)
        else:
            data=json.loads((path/'answer.json').read_bytes())
            out=(path/'psi4.out').read_text(encoding='utf8',errors='replace')
        check(math.isfinite(data['energyHa']),'Missing finite energy')
        return dict(**data,engine=engine,kind=engine,inputText=inp,outputText=out,outputSHA256=sha(out.encode()),
                    identity=identity(engine),method=q['method'],basis=q['basis'],energyUnit='Ha',
                    warnings=['Fixed coordinates. Verify stationarity before interpreting frequencies.'] if q.get('task')=='freq' else [])

if __name__=='__main__' and sys.argv[1:]==['--psi4']:psi4_run(json.load(sys.stdin))
if __name__=='__main__' and sys.argv[1:2]==['--local-orca'] and sys.platform=='linux':
    os.environ['AETHER_ORCA_BIN']=sys.argv[2]
    q=json.load(sys.stdin)
    check(q is None or q['kind']=='orca','ORCA only')
    print(json.dumps(identity('orca') if q is None else calculate(q),allow_nan=False))
