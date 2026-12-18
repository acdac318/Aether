"""Three-dimensional equilibrium path integrals in Å, eV, fs, u.

calculate is JSON-only. trusted_ase is a separate, local Python entry point.
"""
import hashlib
import math
import time
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

KB, HBAR, U = 8.617333262145e-5, .6582119569, 103.64269653
ELEMENTS = set(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '
                'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce '
                'Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn '
                'Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split())


def check(valid, msg):
    if not valid:
        raise ValueError(msg)


def num(value, name, lo, hi, integer=False):
    check(type(value) in ((int,) if integer else (int, float)) and lo <= value <= hi, 'Check '+name)
    return value


def image(x, box):
    if box is None:
        return x
    return x - np.rint(x/box)*box


def inputs(job, trusted=False):
    defaults = dict(temperatureK=300, beads=16, replicas=2, dtFs=.2, frictionFs=10,
                    steps=1000, burnIn=300, stride=5, seed=142, cores=1, memoryMB=1024, maxSeconds=300)
    check(type(job) is dict and job.get('kind') == 'atomPimd', 'Expected atomPimd')
    check(set(job) <= set(defaults) | {'kind','atoms','boxA','repeat','potential','probe','safety'}, 'Unknown atomPimd option')
    j = {**defaults, **job}
    for key, lo, hi in [('beads',1,512),('replicas',1,64),('steps',1,200000),('burnIn',0,50000),
                        ('stride',1,j['steps']),('seed',0,2**32-1),('cores',1,64),('maxSeconds',1,2**53-1),
                        ('memoryMB',256,65536),('temperatureK',1,5000),('dtFs',.0001,5),('frictionFs',.02,5000)]:
        num(j[key],key,lo,hi,key not in ('temperatureK','dtFs','frictionFs'))
    atoms=j.get('atoms')
    check(type(atoms) is list and 1 <= len(atoms) <= 20000, 'Supply 1–20000 atoms')
    for a in atoms:
        check(type(a) is dict and set(a)=={'el','x','y','z','massU'} and type(a['el']) is str and
              a['el'] in ELEMENTS, 'Use el, x, y, z and explicit massU')
        num(a['massU'],'massU',.1,500)
        for k in 'xyz':
            num(a[k],k,-1e5,1e5)
    box=None
    if 'boxA' in j:
        b=j['boxA']
        check(type(b) is list and len(b)==3, 'Use an orthorhombic boxA')
        box=np.array([num(v,'boxA',.1,1e5) for v in b],float)
    repeat=j.get('repeat',[1,1,1])
    check(type(repeat) is list and len(repeat)==3 and ('repeat' not in j or box is not None), 'repeat requires boxA')
    copies=math.prod(num(v,'repeat',1,100,True) for v in repeat)
    n=len(atoms)*copies
    total=n*j['beads']*j['replicas']
    check(n<=20000 and total<=1000000 and total*(j['burnIn']+j['steps'])<=700000000,
          'Reduce atoms, beads, replicas or steps')
    budget=j['memoryMB']*1024**2
    check(total*850+n*1400 < budget*.6, 'Ring arrays exceed memory budget')
    xyz=np.array([[a[k] for k in 'xyz'] for a in atoms],float)
    if box is not None:
        offsets=np.indices(repeat).reshape(3,-1).T
        xyz=(xyz[None,:,:]+offsets[:,None,:]*box).reshape(n,3)
        box=box*repeat
    names=[a['el'] for a in atoms]*copies
    masses=np.array([a['massU'] for a in atoms]*copies,float)
    safety=j.get('safety',{})
    check(type(safety) is dict and set(safety)<={'minContactA','maxForceEVPerA'},'Invalid safety settings')
    if 'minContactA' in safety:
        check(n>1,'Contact guard needs multiple atoms')
        num(safety['minContactA'],'minContactA',1e-8,1e4)
    if 'maxForceEVPerA' in safety:
        num(safety['maxForceEVPerA'],'maxForceEVPerA',1e-12,1e6)
    if 'probe' in j:
        pair=j['probe']
        check(type(pair) is list and len(pair)==2 and all(type(i) is int and 0<=i<n for i in pair)
              and pair[0]!=pair[1], 'probe needs two distinct zero-based indices')
    spec=j.get('potential')
    check(type(spec) is dict and type(spec.get('type')) is str,'Specify potential.type')
    kind=spec['type']
    if kind=='harmonic':
        check(set(spec)=={'type','springEVPerA2'} and box is None,'Harmonic traps here are nonperiodic')
        k=num(spec['springEVPerA2'],'springEVPerA2',1e-5,5000)
        check(j['dtFs']*math.sqrt(k/(U*masses.min()))<2,'Harmonic timestep is unstable')
    elif kind=='lj':
        check(set(spec) <= {'type','epsilonEV','sigmaA','cutoffA','skinA'},'Unexpected LJ option')
        num(spec.get('epsilonEV'),'epsilonEV',1e-7,50)
        num(spec.get('sigmaA'),'sigmaA',.01,30)
        rc=num(spec.get('cutoffA'),'cutoffA',.1,100)
        num(spec.get('skinA',.6),'skinA',.01,10)
        check(rc>spec['sigmaA'] and (box is None or min(box)>2*rc),'Use sigma < cutoff < half the shortest cell edge')
    elif kind=='morse':
        check(set(spec)=={'type','depthEV','alphaInvA','reA','bonds'} and copies==1,
              'Morse needs explicit bonds in the full structure')
        num(spec['depthEV'],'depthEV',1e-6,500)
        num(spec['alphaInvA'],'alphaInvA',.001,25)
        num(spec['reA'],'reA',.1,20)
        pairs=spec['bonds']
        check(type(pairs) is list and 1<=len(pairs)<=8*n and
              all(type(p) is list and len(p)==2 and all(type(i) is int and 0<=i<n for i in p) and p[0]!=p[1] for p in pairs)
              and len({tuple(sorted(p)) for p in pairs})==len(pairs),'Use unique zero-based bond pairs')
    elif kind=='pyscf':
        check(box is None, 'PySCF bead forces require an isolated molecule. Periodic cells need a periodic force model.')
        check(set(spec) <= {'type','method','basis','charge','gridLevel','toleranceHa','maxCycles','reuseDensity','auditEvery','beadWorkers'},
              'Unknown PySCF bead option')
        check(spec.get('method') in ('RHF','PBE','PBE0','B3LYP'), 'Choose RHF, PBE, PBE0 or B3LYP')
        check(spec.get('basis') in ('sto-3g','3-21g','6-31g','6-31g*','def2-svp','def2-tzvp','cc-pvdz'),
              'Unsupported PySCF bead basis')
        check(set(names)<=set('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split()) and n<=32,
              'Use 1–32 H to Ar atoms for restricted PySCF sampling')
        check('gridLevel' not in spec or spec['method']!='RHF','gridLevel only applies to DFT')
        num(spec.get('charge',0),'charge',-8,8,True)
        num(spec.get('gridLevel',2),'gridLevel',0,5,True)
        num(spec.get('toleranceHa',1.e-10),'toleranceHa',1.e-13,1.e-7)
        num(spec.get('maxCycles',80),'maxCycles',1,300,True)
        num(spec.get('auditEvery',0),'auditEvery',0,10000,True)
        workers=num(spec.get('beadWorkers',1),'beadWorkers',1,min(j['cores'],j['beads']*j['replicas']),True)
        check(j['memoryMB']>=512*workers,'Reserve at least 512 MiB per PySCF bead worker')
        check(type(spec.get('reuseDensity',True)) is bool,'reuseDensity must be boolean')
        check(j['replicas']*j['beads']<=256 and j['cores']<=16 and j['memoryMB']>=512,
              'Use at most 256 electronic bead states, up to 16 threads and at least 512 MiB')
    else:
        check(trusted and spec=={'type':'ase'},'Only harmonic, lj, morse and pyscf are allowed via JSON')
    return j,xyz,box,names,masses


class PairForces:
    """One skin list per geometry; flatten all live pairs for compiled reductions."""
    def __init__(self, spec, box, budget):
        self.spec,self.box=spec,box
        self.limit=min(5000000,int(budget*.32/240))
        self.reference=None
        self.rebuilds=self.max_pairs=0
        self.lj=spec['type']=='lj'
        if self.lj:
            self.skin=spec.get('skinA',.6)
            self.rc=spec['cutoffA']
            self.uc,self.fc=self.raw(self.rc)

    def raw(self,r):
        z=(self.spec['sigmaA']/r)**6
        e=4*self.spec['epsilonEV']
        return e*z*(z-1), 6*e*z*(2*z-1)/r

    def rebuild(self,x):
        self.rebuilds+=1
        self.reference=x.copy()
        pairs=[]
        count=0
        tree_pairs=None
        n=len(x[0])
        for a,frame in enumerate(x):
            if a==0 or not np.array_equal(frame,x[0]):
                wrapped=frame if self.box is None else np.mod(np.mod(frame,self.box),self.box)
                tree=cKDTree(wrapped,boxsize=self.box)
                radius=self.rc+self.skin
                size=(int(tree.count_neighbors(tree,radius))-n)//2
                check(count+size<=self.limit,'Neighbor list exceeds memory budget')
                selected=tree.query_pairs(radius,output_type='ndarray')
                if a==0:
                    tree_pairs=selected
            else:
                selected=tree_pairs
            count+=len(selected)
            check(count<=self.limit,'Neighbor list exceeds memory budget')
            pairs.append(selected+a*n)
        self.pairs=np.concatenate(pairs).T
        self.max_pairs=max(self.max_pairs,count)

    def __call__(self,x,*,monitor=None,step=0):
        frames,n=x.shape[:2]
        if self.lj:
            if self.reference is None or np.max(np.sum((x-self.reference)**2,axis=-1)) >= (.5*self.skin)**2:
                self.rebuild(x)
        elif self.reference is None:
            self.max_pairs=frames*len(self.spec['bonds'])
            check(self.max_pairs<=self.limit,'Bond list exceeds memory budget')
            self.pairs=(np.array(self.spec['bonds'])[None,:,:]+np.arange(frames)[:,None,None]*n).reshape(-1,2).T
            self.reference=True
        i,j=self.pairs
        flat=x.reshape(-1,3)
        delta=image(flat[i]-flat[j],self.box)
        r2=np.einsum('ij,ij->i',delta,delta)
        if self.lj:
            active=r2<self.rc**2
            i,j,delta,r2=i[active],j[active],delta[active],r2[active]
            if monitor is not None:
                monitor.pair_contacts(step,x,i,j,r2)
        check(np.all(r2>1e-10),'Coincident atoms')
        r=np.sqrt(r2)
        if self.lj:
            check(np.all(r>.3*self.spec['sigmaA']),'Lennard-Jones overlap. Check geometry or timestep.')
            e,f=self.raw(r)
            e=e-self.uc+(r-self.rc)*self.fc
            f=f-self.fc
        else:
            a,d=self.spec['alphaInvA'],self.spec['depthEV']
            z=np.exp(-a*(r-self.spec['reA']))
            e=d*(1-z)**2
            f=2*d*a*z*(z-1)
        pair=delta*(f/r)[:,None]
        force=np.empty_like(flat)
        for k in range(3):
            force[:,k]=np.bincount(i,pair[:,k],len(flat))-np.bincount(j,pair[:,k],len(flat))
        return np.bincount(i//n,e,minlength=frames),force.reshape(x.shape)


def ase_forces(calculator,names,box,pool=None):
    from ase import Atoms
    if isinstance(calculator,(list,tuple)):
        check(len(calculator)>0 and pool is not None and len(set(map(id,calculator)))==len(calculator),
              'Use a separate in-memory calculator per worker')
        evaluators=[ase_forces(c,names,box) for c in calculator]
        def parallel(x):
            parts=np.array_split(x,min(len(x),len(evaluators)))
            futures=[pool.submit(fn,part) for fn,part in zip(evaluators,parts)]
            values=[f.result() for f in futures]
            return tuple(np.concatenate(items,axis=0) for items in zip(*values))
        return parallel
    atoms=Atoms(names,cell=box,pbc=box is not None)
    atoms.calc=calculator
    def evaluate(x):
        energy=np.empty(len(x))
        force=np.empty_like(x)
        for i,positions in enumerate(x):
            atoms.set_positions(positions)
            energy[i]=atoms.get_potential_energy()
            force[i]=atoms.get_forces()
        return energy,force
    return evaluate


class ElectronicForces:
    """Closed-shell Born–Oppenheimer bead forces, with optional cold-start checks."""
    EV, BOHR = 27.211386245981, .529177210903

    def __init__(self,j,names,xyz,deadline,pool=None):
        self.pool=pool
        from pyscf import gto, dft, scf, __version__
        self.deadline=deadline
        spec=j['potential']
        method=spec['method']
        self.tol=spec.get('toleranceHa',1.e-10)
        self.maxCycles=spec.get('maxCycles',80)
        self.reuse=spec.get('reuseDensity',True)
        self.audit=spec.get('auditEvery',0)
        self.grid=None if method=='RHF' else spec.get('gridLevel',2)
        workers=spec.get('beadWorkers',1)
        self.mol=gto.M(atom=list(zip(names,xyz)),unit='Angstrom',basis=spec['basis'],spin=0,
                       charge=spec.get('charge',0),verbose=0,max_memory=j['memoryMB']*.65/workers)
        check(0<self.mol.nelectron<=2*self.mol.nao and self.mol.nelectron%2==0,
              'Choose a closed shell with even electron count')
        frames=j['beads']*j['replicas']
        check(self.mol.nao<=180 and self.mol.nao**2*8*frames*2<j['memoryMB']*2**20*.1,
              'Reduce basis or number of PySCF bead states')
        self.guess=[None]*frames
        self.factory=scf.RHF if self.grid is None else dft.RKS
        self.method=method
        self.metrics=dict(version=__version__,beadWorkers=workers,threadsPerWorker=j['cores']//workers,method=method,basis=spec['basis'],charge=self.mol.charge,
                          gridLevel=self.grid,toleranceHa=self.tol,maxCycles=self.maxCycles,
                          reuseDensity=self.reuse,auditEvery=self.audit,orbitalCount=self.mol.nao,
                          geometryEvaluations=0,duplicateGeometries=0,scfCalls=0,scfCycles=0,warmStarts=0,
                          coldRetries=0,coldChecks=0,maxAuditEnergyEV=None,maxAuditForceEVPerA=None)

    def solve(self,mol,dm,counts):
        check(time.perf_counter()<self.deadline,'atomPimd electronic time budget exceeded')
        mf=self.factory(mol)
        mf.chkfile=None
        mf.max_cycle=self.maxCycles
        mf.conv_tol=self.tol
        # A first-order force is more sensitive than the variational SCF
        # energy to residual orbital errors, especially after warm starts.
        mf.conv_tol_grad=max(1.e-9,.01*self.tol**.5)
        if self.grid is not None:
            mf.xc=self.method
            mf.grids.level=self.grid
        counts['scfCalls']+=1
        energy=mf.kernel(dm0=dm)
        counts['scfCycles']+=mf.cycles
        if not mf.converged:
            if dm is not None:
                counts['coldRetries']+=1
                return self.solve(mol,None,counts)
            raise ValueError('Unconverged electronic bead. No force used.')
        grad=mf.nuc_grad_method()
        if self.grid is not None:
            grad.grid_response=True
        force=-grad.kernel()*(self.EV/self.BOHR)
        check(np.isfinite(energy) and np.isfinite(force).all(),'Invalid PySCF energy or gradient')
        return float(energy*self.EV),force,mf.make_rdm1()

    def _frame(self,task):
        i,mol,dm,audit=task
        counts=dict(scfCalls=0,scfCycles=0,coldRetries=0)
        energy,force,density=self.solve(mol,dm,counts)
        errors=None
        if audit:
            ref,g,_=self.solve(mol,None,counts)
            de=abs(energy-ref)
            df=float(np.max(abs(force-g)))
            check(de<=max(1.e-7,100*self.EV*self.tol) and df<=1.e-4,
                  f'Cold-start check failed at bead frame {i}. ΔE={de:g} eV, ΔF={df:g} eV/Å')
            errors=de,df
        return i,energy,force,density,counts,errors

    def __call__(self,x):
        # Plan in bead order, with a separate molecule and SCF instance per task.
        # Only the coordinator writes to the density cache and audit counters.
        tasks,duplicates,seen=[],[],{}
        stats=self.metrics
        warm=stats['warmStarts']
        for i,coords in enumerate(x):
            key=coords.tobytes()
            if self.reuse and key in seen:
                duplicates.append((i,seen[key]))
                continue
            seen[key]=i
            dm=self.guess[i] if self.reuse else None
            if dm is not None:warm+=1
            audit=dm is not None and self.audit and warm%self.audit==0
            tasks.append((i,self.mol.set_geom_(coords,unit='Angstrom',inplace=False),dm,audit))
        dispatch=self.pool.map if self.pool and len(tasks)>1 else map
        results=list(dispatch(self._frame,tasks))
        e=np.empty(len(x))
        f=np.empty_like(x,dtype=float)
        stats['warmStarts']=warm
        stats['duplicateGeometries']+=len(duplicates)
        stats['geometryEvaluations']+=len(tasks)
        for i,energy,force,density,counts,errors in results:
            e[i],f[i],self.guess[i]=energy,force,density
            for k,v in counts.items():stats[k]+=v
            if errors is not None:
                stats['coldChecks']+=1
                stats['maxAuditEnergyEV']=max(stats['maxAuditEnergyEV'] or 0.,errors[0])
                stats['maxAuditForceEVPerA']=max(stats['maxAuditForceEVPerA'] or 0.,errors[1])
        for i,src in duplicates:
            e[i],f[i],self.guess[i]=e[src],f[src],self.guess[src]
        return e,f


def calculate(job,*,on_sample=None):
    prepared=inputs(job)
    if job['potential']['type']=='pyscf':
        from concurrent.futures import ThreadPoolExecutor
        from pyscf import lib
        workers=job['potential'].get('beadWorkers',1)
        threads=prepared[0]['cores']//workers
        with lib.with_omp_threads(threads):
            if workers>1:
                with ThreadPoolExecutor(workers,initializer=lib.num_threads,initargs=(threads,)) as pool:
                    return simulate(prepared,on_sample=on_sample,pool=pool)
            return simulate(prepared,on_sample=on_sample)
    return simulate(prepared,on_sample=on_sample)


def trusted_ase(job,backend,model_path,*,sha256,on_sample=None,device='cpu',bead_workers=1):
    """Python-only. The caller must trust both the installed loader and the local model."""
    prepared=inputs(job,True)
    check(job['potential']=={'type':'ase'},'Specify potential.type=ase')
    check(backend in ('mace','nequip','deepmd'),'Select mace, nequip or deepmd')
    check(device in ('cpu','cuda') and (backend!='deepmd' or device=='cpu'),'Use CPU or a CUDA MACE/NequIP model')
    j=prepared[0]
    num(bead_workers,'bead_workers',1,min(j['cores'],j['replicas']*j['beads']),True)
    check(bead_workers==1 or device=='cpu','Multiple ASE workers require independent CPU models')
    path=Path(model_path)
    check(path.is_absolute() and not str(path).startswith(('//',chr(92)*2)) and
          not any(c in str(path) for c in '*?[]'),'Use an absolute local model file without wildcards')
    path=path.resolve(strict=True)
    check(path.is_file() and not str(path).startswith(('//',chr(92)*2)) and
          not any(c in str(path) for c in '*?[]'),'Expected a single local model file')
    digest=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024**2),b''):
            digest.update(chunk)
    check(digest.hexdigest()==sha256,'Model SHA-256 mismatch')
    if device=='cuda':
        import torch
        check(torch.cuda.is_available(),'CUDA unavailable. No device fallback.')
    def make_calculator():
        if backend=='mace':
            from mace.calculators import MACECalculator
            calc=MACECalculator(model_paths=str(path),device=device)
        elif backend=='nequip':
            try:
                from nequip.integrations.ase import NequIPCalculator
            except ModuleNotFoundError as e:
                if e.name not in ('nequip.integrations','nequip.integrations.ase'):raise
                from nequip.ase import NequIPCalculator
            import os
            script=str(path)
            if os.name=='nt' and not script.isascii() and path.drive==Path.cwd().drive:
                relative=os.path.relpath(path)
                if relative.isascii():script=relative
            calc=NequIPCalculator.from_compiled_model(script,device=device)
        else:
            from deepmd.calculator import DP
            calc=DP(model=str(path))
        return calc
    if bead_workers==1:
        out=simulate(prepared,make_calculator(),on_sample=on_sample)
    else:
        from concurrent.futures import ThreadPoolExecutor
        calculators=[make_calculator() for _ in range(bead_workers)]
        with ThreadPoolExecutor(bead_workers) as pool:
            out=simulate(prepared,calculators,on_sample=on_sample,pool=pool)
    out['statistics']['beadWorkers']=bead_workers
    out['model']={'backend':backend,'sha256':sha256,'device':device if backend!='deepmd' else 'backend default'}
    return out


def local_pair_ase(job,training,*,on_sample=None):
    """Fit Aether's own local radial model to explicit energy and force training labels."""
    import json
    import runpy
    from ase.calculators.calculator import Calculator, all_changes
    prepared=inputs(job,True)
    check(job['potential']=={'type':'ase'},'Specify potential.type=ase')
    pair_model=runpy.run_path(str(Path(__file__).with_name('mlp_search.py')))['PairModel']
    model=pair_model(training)
    if prepared[2] is not None:
        check(min(prepared[2])>2*model.cut,'Cell must be wider than twice the fitted model cutoff')
    digest=hashlib.sha256(json.dumps(training,sort_keys=True,allow_nan=False).encode()).hexdigest()

    class Radial(Calculator):
        implemented_properties=['energy','forces']

        def calculate(self,atoms=None,properties=('energy','forces'),system_changes=all_changes):
            super().calculate(atoms,properties,system_changes)
            out=model.evaluate(self.atoms.get_chemical_symbols(),self.atoms.positions,prepared[2])
            check(out is not None,'Pair model would extrapolate beyond training distances. Simulation stopped.')
            self.results={'energy':float(out[0]),'forces':out[1]}

    out=simulate(prepared,Radial(),on_sample=on_sample)
    out['model']={'backend':'Aether radial regression via ASE','trainingInputSHA256':digest,
                  'training':model.training,'validation':model.validation}
    out['warnings'].append('A pair model cannot assess coordination changes or many-body transferability.')
    return out


class SiteMonitor:
    """Online extrema over every site, replica, bead and integration step."""
    def __init__(self,j,n,box):
        self.j,self.box,self.n=j,box,n
        self.indices=np.arange(n)
        self.peak=np.full(n,-1.)
        self.distance=np.full(n,np.inf)
        self.f_event=np.empty((n,3),int)
        self.r_event=np.empty((n,4),int)
        self.settings=j.get('safety',{})
        self.limit=self.settings.get('minContactA',0.)
        self.cap=self.settings.get('maxForceEVPerA',math.inf)
        self.beats=0
        self.shared=0

    def _record(self,step,flat,peer=None):
        closest=peer is not None
        values,events=(self.distance,self.r_event) if closest else (self.peak,self.f_event)
        frame=(np.argmin if closest else np.argmax)(flat,axis=0)
        extreme=flat[frame,self.indices]
        update=(extreme<values) if closest else (extreme>values)
        if np.any(update):
            idx=self.indices[update]
            fr=frame[update]
            values[idx]=extreme[idx]
            events[idx,0]=step
            events[idx,1],events[idx,2]=np.divmod(fr,self.j['beads'])
            if closest:
                events[idx,3]=peer[fr,idx]

    def pair_contacts(self,step,x,i,j,r2):
        # A Verlet list contains every pair inside the force cutoff. Whenever
        # each site has one such partner this also proves the minimum over
        # *all* pairs. Isolated sites need the ordinary global search.
        n=self.n
        if n<2:
            return
        nearest=np.full(len(x)*n,np.inf)
        np.minimum.at(nearest,i,r2)
        np.minimum.at(nearest,j,r2)
        if not np.isfinite(nearest).all():
            return self.contacts(step,x)
        peer=np.empty(len(nearest),int)
        for a,b in ((i,j),(j,i)):
            closest=nearest[a]==r2
            peer[a[closest]]=b[closest]%n
        self.shared+=1
        self._record(step,np.sqrt(nearest).reshape(-1,n),peer.reshape(-1,n))
        if self.distance.min()<self.limit:
            check(False,'Contact below minContactA '+str(self.worst()['closestPair']))

    def contacts(self,step,x):
        if self.n<2:
            return
        z=x.reshape(-1,self.n,3)
        if self.n<=8:
            # Tiny molecules avoid constructing thousands of small trees.
            delta=image(z[:,:,None,:]-z[:,None,:,:],self.box)
            sq=np.einsum('...i,...i->...',delta,delta)
            sq[:,self.indices,self.indices]=np.inf
            peer=np.argmin(sq,axis=2)
            dist=np.sqrt(np.take_along_axis(sq,peer[...,None],axis=2)[...,0])
        else:
            dist=np.empty(z.shape[:2])
            peer=np.empty(z.shape[:2],int)
            for i,frame in enumerate(z):
                points=frame if self.box is None else np.mod(np.mod(frame,self.box),self.box)
                tree=cKDTree(points,boxsize=self.box)
                d,which=tree.query(points,k=2,workers=1)
                # Duplicate positions can swap the identity of the first neighbor.
                peer[i]=np.where(which[:,0]==self.indices,which[:,1],which[:,0])
                dist[i]=d[:,1]
        self._record(step,dist,peer)
        if self.distance.min()<self.limit:
            check(False,'Contact below minContactA '+str(self.worst()['closestPair']))

    def forces(self,step,f):
        self.beats+=1
        self._record(step,np.linalg.norm(f.reshape(-1,self.n,3),axis=-1))
        if self.peak.max()>self.cap:
            check(False,'Force exceeds maxForceEVPerA '+str(self.worst()['largestForce']))

    def worst(self):
        def event(i,force):
            steps=self.f_event if force else self.r_event
            s,r,p=map(int,steps[i,:3])
            record=dict(atom=int(i),step=s,replica=r,bead=p)
            if force:
                record['normEVPerA']=float(self.peak[i])
            else:
                record.update(neighbor=int(steps[i,3]),distanceA=float(self.distance[i]))
            return record
        return dict(largestForce=event(self.peak.argmax(),True) if self.beats else None,
                    closestPair=event(self.distance.argmin(),False) if self.n>=2 else None,
                    siteEvaluations=self.n*self.beats*self.j['beads']*self.j['replicas'])


def harmonic_reference(k,mass,kt,omega):
    w=np.sqrt(k/mass)
    continuum=1.5*HBAR*w/np.tanh(.5*HBAR*w/kt)
    finite=np.zeros_like(w)
    for freq in omega:
        finite+=3*kt*w*w/(w*w+freq*freq)
    return float(continuum.sum()),float(finite.sum())


def simulate(prepared,calculator=None,*,on_sample=None,pool=None):
    start=time.perf_counter()
    j,xyz,box,names,masses=prepared
    deadline=start+j['maxSeconds']
    r,p,n=j['replicas'],j['beads'],len(xyz)
    h=j['dtFs']
    kt=KB*j['temperatureK']
    m=U*masses[:,None]
    pot=j['potential']
    kind=pot['type']
    if kind=='harmonic':
        k=pot['springEVPerA2']
        def evaluate(z):
            d=z-xyz
            return .5*k*np.sum(d*d,axis=(1,2)),-k*d
    elif kind=='ase':
        evaluate=ase_forces(calculator,names,box,pool)
    elif kind=='pyscf':
        evaluate=ElectronicForces(j,names,xyz,deadline,pool)
    else:
        evaluate=PairForces(pot,box,j['memoryMB']*1024**2)
    rng=np.random.default_rng(j['seed'])
    x=np.broadcast_to(xyz,(r,p,n,3)).copy()
    v=rng.normal(size=x.shape)*np.sqrt(p*kt/m)
    # Half of the Cayley free-ring step, followed by a mode-wise OU thermostat,
    # then its other half. Unwrapped spring coordinates preserve bead continuity.
    omega=2*p*kt/HBAR*np.sin(np.pi*np.arange(p)/p)
    w=omega[:p//2+1,None,None]
    c=1/np.sqrt(1+(.5*h*w)**2)
    s=.5*h*c
    d=w*w*s
    gamma=2*w.copy()
    gamma[0]=1/j['frictionFs']
    decay=np.exp(-h*gamma)
    noise=np.sqrt(-np.expm1(-2*h*gamma)*p*kt/m)
    half=.5*h/m

    sites=SiteMonitor(j,n,box)

    def force(q,step):
        check(time.perf_counter()<deadline,'atomPimd time budget exceeded')
        check(np.isfinite(q).all() and np.max(np.abs(q))<1e6,'Unstable path. Reduce dtFs.')
        frames=q.reshape(r*p,n,3)
        if kind=='lj':
            e,f=evaluate(frames,monitor=sites,step=step)
        else:
            sites.contacts(step,q)
            e,f=evaluate(frames)
        check(np.isfinite(f).all(),'Non-finite forces')
        sites.forces(step,f)
        check(np.isfinite(e).all() and np.isfinite(f).all() and np.max(np.abs(f)*h*h/m)<10,
              'Force or step too large. Check geometry and reduce dtFs.')
        return e.reshape(r,p),f.reshape(q.shape)

    energy,forces=force(x,0)
    means=np.zeros((r,3))
    spread=np.zeros(n)
    count=0
    trace=[]
    monitor=math.ceil(j['steps']/j['stride']/240)
    distance=0.
    distance2=0.
    for step in range(j['burnIn']+j['steps']):
        v+=half*forces
        q,b,g=np.fft.rfft(np.stack((x,v,rng.normal(size=x.shape))),axis=2)
        q,b=c*q+s*b,c*b-d*q
        b=decay*b+noise*g
        x,v=np.fft.irfft(np.stack((c*q+s*b,c*b-d*q)),n=p,axis=2)
        energy,forces=force(x,step+1)
        v+=half*forces
        prod=step-j['burnIn']
        if prod>=0 and prod%j['stride']==0:
            count+=1
            offset=x-x.mean(axis=1,keepdims=True)
            virial=1.5*n*kt-.5*np.einsum('rpij,rpij->r',offset,forces)/p
            potential=energy.mean(axis=1)
            means+=np.column_stack([potential,virial,potential+virial])
            spread+=np.einsum('rpij,rpij->i',offset,offset)/(r*p)
            if 'probe' in j:
                ia,ib=j['probe']
                dist=np.linalg.norm(image(x[:,:,ia]-x[:,:,ib],box),axis=-1)
                distance+=dist.mean()
                distance2+=(dist*dist).mean()
            if on_sample is not None:
                on_sample(dict(productionStep=prod+1,energyEV=float((potential+virial).mean()),
                               meanEnergyEV=float(means[:,2].mean()/count),sites=sites.worst()))
            if count%monitor==0 or prod+j['stride']>=j['steps']:
                trace.append([prod+1,*(means.mean(axis=0)*1000/n/count).tolist()])
    check(time.perf_counter()<deadline,'atomPimd time budget exceeded')
    means/=count
    potential,kinetic,total=means.mean(axis=0).tolist()
    se=float(means[:,2].std(ddof=1)/math.sqrt(r)) if r>1 else None
    stats=dict(energyEV=total,potentialEV=potential,kineticEV=kinetic,energySEEV=se,
               energyPerReplicaEV=means[:,2].tolist(),framesPerReplica=count,
               configurationsEvaluated=(1+j['steps']+j['burnIn'])*r*p,
               rmsGyrationA=float(np.sqrt(spread.mean()/count)))
    if 'probe' in j:
        stats.update(pairMeanA=float(distance/count),pairStdA=math.sqrt(max(0,distance2/count-(distance/count)**2)))
    if isinstance(evaluate,PairForces):
        stats.update(neighborRebuilds=evaluate.rebuilds,maxBufferedPairs=evaluate.max_pairs)
        if kind=='lj':
            stats['contactListReuses']=sites.shared
    stats['sites']=sites.worst()
    accuracy={}
    warnings=['Equilibrium sampling only. The fictitious bead motion is not a real-time trajectory.',
              'Check timestep, bead count, cell size, burn-in and independent starts. Replica SE excludes systematic error.']
    if kind=='harmonic':
        exact,finite=harmonic_reference(k,m[:,0],kt,omega)
        accuracy=dict(exactEnergyEV=exact,finiteBeadEnergyEV=finite,samplingErrorEV=total-finite,
                      discretizationEV=finite-exact)
        warnings.append('Independent three-dimensional harmonic traps, not interacting chemical bonds.')
    if kind=='lj':
        warnings.append('Single-species force-shifted Lennard-Jones model. No long-range correction.')
    if kind=='morse':
        warnings.append('Explicit Morse bonds only. No angular, non-bonded or electrostatic forces.')
    if box is not None:
        warnings.append('Orthorhombic periodic forces, fixed cell, zero winding sector, distinguishable nuclei.')
        if np.max(np.sqrt(spread/count))>.2*min(box):
            warnings.append('Large ring size relative to cell. Test larger cells and winding assumptions.')
    if kind=='ase':
        warnings.append('Local trusted ASE model. Check training domain, units and model provenance. Model memory and setup are separate.')
    if kind=='pyscf':
        stats['electronic']=evaluate.metrics
        warnings.append('Isolated, restricted singlet Born–Oppenheimer surface. Check state stability, basis, grid and SCF tolerance separately.')
    if r<2:
        warnings.append('Single replica. Sampling error not estimated.')
    out_atoms=[dict(el=name,massU=float(masses[i]),gyrationA=float(np.sqrt(spread[i]/count)),
                    largestForceEVPerA=float(sites.peak[i]),
                    nearestDistanceA=float(sites.distance[i]) if n>1 else None,
                    lastCentroidA=x[0,:,i].mean(axis=0).tolist()) for i,name in enumerate(names)]
    lab=['Potential','Centroid-virial kinetic','Total']
    return dict(kind='atomPimd',format='aether.atom-pimd.v1',settings=j,
        engine='Aether · BCOCB / PILE · '+kind,converged=True,convergenceScope='trajectory finished only',
        physicalConvergence='unresolved',warnings=warnings,statistics=stats,accuracy=accuracy,atoms=out_atoms,
        summary=f'PIMD · {n} atoms · {p} beads · {r} replicas · {kind} · {total/n:.6g} eV/atom',
        boxA=box.tolist() if box is not None else None,elapsedSeconds=time.perf_counter()-start,
        table=dict(columns=['Step']+[label+' (meV/atom)' for label in lab],rows=trace),
        chart=dict(x=[row[0] for row in trace],xLabel='Production step',yLabel='Running mean (meV/atom)',
                   series=[dict(label=label,values=[row[i] for row in trace]) for i,label in enumerate(lab,1)]))
