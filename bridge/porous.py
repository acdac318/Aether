"""Rigid periodic pore screening and passive RASPA3 / Zeo++ interchange.

No file, network, command or executable is selected by a calculation request.
Å, K, u and bar are used at the API boundary.
"""
import json
import math
import re
import sys
import time
from itertools import product

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import qmc
from scipy.special import logsumexp

# Illustrative single-site parameters, not a transferable MOF force field.
# Mass, hard radius, LJ sigma, LJ well depth/kB
HOST = {
    'H':(1.008,1.2,2.5,20), 'C':(12.011,1.7,3.4,30), 'O':(15.999,1.52,3.1,45),
    'N':(14.007,1.55,3.3,36), 'B':(10.81,1.92,3.6,32), 'F':(18.998,1.47,3,28),
    'Zn':(65.38,1.39,2.8,50), 'Cu':(63.546,1.4,2.8,48), 'Zr':(91.224,2,3,64),
    'Al':(26.982,1.84,3.5,40), 'Si':(28.085,2.1,3.8,42), 'Fe':(55.845,1.8,2.9,46),
    'S':(32.06,1.8,3.6,55), 'P':(30.974,1.8,3.6,58), 'Cl':(35.45,1.75,3.5,68)
}
# Gas mass, sigma, well depth/kB, label
GAS = {'CH4':(16.043,3.73,148,'C'), 'CO2':(44.01,3.72,190,'C'),
       'H2':(2.016,2.96,34,'H'), 'D2':(4.028,2.96,34,'H'), 'N2':(28.014,3.65,95,'N')}
KB = 1.380649e-23
U = 1.66053906660e-27
HB = 6.62607015e-34/(2*math.pi)
R = 8.31446261815324


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def number(x, low, high, name, integer=False):
    check((type(x) is int if integer else type(x) in (float,int)) and low<=x<=high,
          f'{name} must be in [{low}, {high}]')
    return x


def vec(x, size, low, high, name):
    check(isinstance(x,list) and len(x)==size, f'Invalid {name}')
    return [number(t, low, high, name) for t in x]


def resolve(j):
    check(isinstance(j,dict) and j.get('kind')=='porous', 'Choose porous')
    defaults = dict(temperatureK=298.15, probeA=1.2, samples=8192, seed=17, gases=['H2','D2'],
                    pressuresBar=[.1,1,3,6,10], cutoffA=8, quantumCorrection='none', gcmcMoves=0,
                    hostParameters={}, memoryMB=512, maxSeconds=120, cores=1)
    check(not set(j)-set(defaults)-{'kind','cell','atoms'}, 'Unsupported porous setting')
    s = {**defaults, **j}
    for key,lo,hi in [('samples',1024,262144),('seed',0,2**32-1),('memoryMB',256,65536),
                      ('maxSeconds',1,2**53-1),('cores',1,64),('gcmcMoves',0,500000)]:
        number(s[key],lo,hi,key,True)
    check(s['samples'].bit_count()==1, 'samples must be a power of two')
    check(not s['gcmcMoves'] or s['gcmcMoves']>=1024, 'Use 0 or at least 1024 trial moves')
    for key,lo,hi in [('probeA',0,6),('temperatureK',20,2000),('cutoffA',5,24)]:
        number(s[key],lo,hi,key)
    check(s['quantumCorrection'] in ('none','FH2'), 'Unknown quantum correction')
    gases=s['gases']
    check(type(gases) is list and 1<=len(gases)<=len(GAS) and
          all(type(g) is str and g in GAS for g in gases) and len(set(gases))==len(gases),
          'Choose distinct H2, D2, CH4, CO2 or N2')
    p=s['pressuresBar']
    check(type(p) is list and 1<=len(p)<=32, 'Enter 1 to 32 pressures')
    check(all(np.diff(vec(p,len(p),1e-8,1000,'pressuresBar'))>0),'Pressures must increase')
    check(len(gases)*len(p)*s['gcmcMoves']<=2_000_000, 'Reduce move count or pressure points')
    check(type(j.get('cell')) is list and len(j['cell'])==3,'Three lattice vectors required')
    cell=np.array([vec(v,3,-500,500,'cell') for v in j['cell']],float)
    volume=float(np.linalg.det(cell))
    check(volume>27, 'Use a right-handed cell with volume above 27 Å³')
    inv=np.linalg.inv(cell)
    heights=1/np.linalg.norm(inv,axis=0)
    check(min(heights)>=3, 'Cell too thin. Build a supercell.')
    if s['gcmcMoves']:
        check(min(heights)>=2*s['cutoffA']-1e-9, 'GCMC requires face spacings ≥ twice cutoff. Build a supercell.')
    atoms=j.get('atoms')
    check(type(atoms) is list and 1<=len(atoms)<=50000,'Enter 1 to 50000 framework sites')
    params=HOST.copy()
    check(type(s['hostParameters']) is dict, 'Invalid host parameters')
    for el, row in s['hostParameters'].items():
        check(re.fullmatch('[A-Z][a-z]?',el), 'Use element labels for parameters')
        mass,r,sig,eps=vec(row,4,0,5000,'host parameter')
        check(.5<=mass<=300 and .1<=r<=5 and .1<=sig<=8,'Check mass, radius and sigma')
        params[el]=(mass,r,sig,eps)
    frac=[]; labels=[]
    for a in atoms:
        check(isinstance(a,dict) and type(a.get('el')) is str and a['el'] in params,
              'Supply hostParameters for every unsupported element')
        if set(a)=={'el','x','y','z'}:
            pos=np.array(vec([a['x'],a['y'],a['z']],3,-1e5,1e5,'Cartesian coordinates'))@inv
        else:
            check(set(a)=={'el','frac'}, 'Use el with either frac or x,y,z')
            pos=vec(a['frac'],3,-100,100,'fractional coordinates')
        frac.append(pos); labels.append(a['el'])
    check(set(s['hostParameters'])<=set(labels), 'Unused hostParameters')
    frac=np.asarray(frac,dtype=float)%1
    frac[frac>1-1e-12]=0
    check(len(set(labels))<=64,'Too many element types')
    if len(atoms)>1:
        check(cKDTree(frac,boxsize=1.).query(frac,k=2)[0][:,1].min()>1e-8, 'Duplicate periodic sites')
    s['hostParameters']={k:list(params[k]) for k in sorted(set(labels))}
    host=np.array([params[k] for k in labels])
    return s,cell,heights,volume,frac,labels,host


def images(frac,cell,heights,margin,max_images):
    """Cover points inside the fundamental cell, pruning images outside a face slab."""
    bound=margin/heights
    limit=np.ceil(bound).astype(int)
    check(np.prod(2*limit+1)*len(frac)<5e7, 'Too many periodic candidates')
    ids=[]; copies=[]; size=0
    for shift in product(*(range(-n,n+1) for n in limit)):
        xyz=frac+shift
        idx=np.where(np.all((xyz>=-bound)&(xyz<=1+bound),axis=1))[0]
        if len(idx):
            size+=len(idx)
            check(size<=max_images, 'Increase memoryMB or reduce cutoff')
            copies.append(xyz[idx]@cell)
            ids.append(idx)
    return np.vstack(copies),np.concatenate(ids)


def energy(r2, sigma, epsilon, rc, fh=0.):
    """Shifted 12-6, possibly with the leading fixed-host Feynman–Hibbs term, in K."""
    def value(x):
        a=(sigma*sigma/x)**3
        return 4*epsilon*a*((a-1)+fh*(132*a-30)/x)
    return value(np.maximum(r2,1e-12))-value(rc**2)


def gcmc(points,s,cell,weights,logpart,gas,pressure,rng,tick):
    """Independent pure gas on the quadrature sites, no interpolation.

    Propose a site with its host Boltzmann weight. The reverse uniform removal
    cancels that weight, leaving guest pair energies and the partition sum.
    """
    _,sigma,eps,_=GAS[gas]
    T=s['temperatureK']; moves=s['gcmcMoves']; rc=s['cutoffA']
    # SI pressure -> activity in Å^-3 times the host-weighted volume.
    logz=math.log(pressure*1e-25/(KB*T))+logpart
    inv=np.linalg.inv(cell)
    # A shorter-than-cutoff image must be within 1/2 along each reciprocal component.
    trial=rng.choice(len(points),size=moves,p=weights)
    insert=rng.random(moves)<.5
    draws=np.log(np.maximum(1e-300,rng.random(moves)))
    remove=rng.random(moves)
    ids=np.empty(min(len(points),8192),dtype=int)
    history=np.empty(moves,dtype=int)
    n=0; accepted=0
    xyz=points@inv
    for i in range(moves):
        if i%1024==0:
            tick()
        put=insert[i]
        if not put and not n:
            history[i]=0; continue
        index=int(remove[i]*n)
        pick=trial[i] if put else ids[index]
        de=0.
        if n:
            d=xyz[ids[:n]]-xyz[pick]
            d=(d-np.rint(d))@cell
            r2=np.einsum('ij,ij->i',d,d)
            if not put:
                r2[index]=np.inf
            close=r2[r2<rc*rc]
            if len(close):
                de=float(np.sum(energy(close,sigma,eps,rc)))/T
        ratio=logz-math.log(n+1 if put else n)-de
        if draws[i]<(ratio if put else -ratio):
            if put:
                check(n<len(ids),'Guest count exceeds capacity. Reduce pressure.')
                ids[n]=pick; n+=1
            else:
                n-=1; ids[index]=ids[n]
            accepted+=1
        history[i]=n
    blocks=np.array([v.mean() for v in np.array_split(history[moves//4:],8)])
    return dict(pressureBar=pressure,meanPerCell=float(blocks.mean()),
                blockSE=float(blocks.std(ddof=1)/math.sqrt(8)),accepted=accepted,
                driftPerCell=float(blocks[4:].mean()-blocks[:4].mean()))

def calculate(request):
    start=time.monotonic()
    s,cell,heights,V,frac,labels,host=resolve(request)
    def tick():
        check(time.monotonic()-start<s['maxSeconds'],'Time budget exceeded. Reduce samples or gcmcMoves.')
    probe=s['probeA']; rc=s['cutoffA']; count=s['samples']
    T=s['temperatureK']; mass=host[:,0].sum()
    gases=s['gases']; quantum=s['quantumCorrection']=='FH2'
    margin=max(rc,host[:,1].max()+probe)
    orthogonal=np.all(cell==np.diag(np.diag(cell))) and np.all(np.diag(cell)>0)
    budget=s['memoryMB']*1024**2
    check(count*(240+len(gases)*24)<budget*.45,'Increase memoryMB or reduce samples')
    xyz,ids=images(frac,cell,heights,margin,budget//650)
    radii=host[ids,1]
    def clearance(points):
        if orthogonal:
            out=np.full(len(points),np.inf)
            for radius in np.unique(host[:,1]):
                tick()
                tree=cKDTree(frac[host[:,1]==radius]@cell,boxsize=np.diag(cell))
                out=np.minimum(out,tree.query(points,workers=s['cores'])[0]-radius)
            return out
        out=np.full(len(points),margin-host[:,1].max())
        for radius in np.unique(radii):
            tick()
            tree=cKDTree(xyz[radii==radius])
            out=np.minimum(out,tree.query(points,workers=s['cores'])[0]-radius)
        return out
    # Four independently scrambled low-discrepancy estimates share no points.
    seeds=np.random.SeedSequence(s['seed']).generate_state(8)
    def sample(offset):
        return np.vstack([qmc.Sobol(3,scramble=True,seed=int(n)).random_base2(count.bit_length()-3)
                          for n in seeds[offset:offset+4]])
    points=sample(0)@cell
    free=clearance(points)
    access=free>=probe
    def se(v):
        return float(np.std(v.reshape(4,-1).mean(axis=1),ddof=1)/2)
    # Choose the origin sphere with probability proportional to inflated area.
    surf=sample(4)
    area=4*np.pi*(host[:,1]+probe)**2
    selected=np.searchsorted(np.cumsum(area)/area.sum(),surf[:,0]).clip(max=len(area)-1)
    z=2*surf[:,1]-1; xy=np.sqrt(1-z*z); az=2*np.pi*surf[:,2]
    shift=np.column_stack((xy*np.cos(az),xy*np.sin(az),z))*(host[selected,1]+probe)[:,None]
    surface=((frac[selected]+shift@np.linalg.inv(cell))%1)@cell
    exposed=clearance(surface)>=probe-1.e-9
    area_scale=float(area.sum()*1.e-20/(U*mass*1e3))
    max_free=np.linalg.norm(np.diag(cell))/2 if orthogonal else margin-host[:,1].max()
    counts,edges=np.histogram(2*free[free>0],bins=32,range=(0,2*max_free))
    geometry=dict(volumeA3=V, massU=float(mass),densityGPerCm3=float(mass*U*1e27/V),
                  voidFraction=float((free>=0).mean()),probeFraction=float(access.mean()),
                  probeFractionSE=se(access),probeAreaM2G=float(exposed.mean()*area_scale),
                  probeAreaSEM2G=se(exposed)*area_scale,diameterEdgesA=edges.tolist(),
                  diameterCounts=counts.tolist(),clippedPoints=int((free>=max_free).sum()),
                  sampledDiameterLowerBoundA=float(max(0,2*free.max())))
    # Build one sparse pair list per block and reuse it across all species.
    tree=cKDTree(xyz)
    energyK={g:np.zeros(count) for g in gases}
    heatK={g:np.zeros(count) for g in gases}
    fh={g:(HB**2*1e20/(24*GAS[g][0]*U*KB*T) if quantum else 0.) for g in gases}
    block=max(1,min(4096,budget//800//len(ids)))
    pairs=0
    for begin in range(0,count,block):
        tick()
        end=min(count,begin+block)
        part=cKDTree(points[begin:end])
        pair=part.sparse_distance_matrix(tree,rc,output_type='ndarray')
        pairs+=len(pair)
        d2=pair['v']**2; neighbor=ids[pair['j']]
        for g in gases:
            _,sigma,eps,_=GAS[g]
            sig=.5*(sigma+host[neighbor,2])
            mixed=np.sqrt(eps*host[neighbor,3])
            pot=energy(d2,sig,mixed,rc,fh[g])
            energyK[g][begin:end]=np.bincount(pair['i'],pot,minlength=end-begin)
            # d(βV)/dβ = 2V - U for V = U + βC.
            if quantum:
                heatK[g][begin:end]=np.bincount(pair['i'],2*pot-energy(d2,sig,mixed,rc),minlength=end-begin)
    warnings=['Rigid neutral one-site LJ screening. Verify geometry, force field and convergence independently.',
              'Probe volumes and surface areas include isolated pockets. Local clearance is not the Zeo++ pore size distribution.']
    if quantum:
        warnings.append('FH2 corrects guest–host pairs only. No rotations, framework motion or tunnelling.')
    if geometry['clippedPoints']:
        warnings.append('Large clearances are right-censored. Increase cutoffA to refine the final bin.')
    adsorption={}; x=s['pressuresBar']; series=[]
    if s['gcmcMoves']:
        warnings.append('Pure-gas lattice GCMC on the sampled sites with ideal fugacity. Block scatter does not establish equilibrium.')
    for gas in gases:
        tick()
        scores=-energyK[gas]/T
        norm=float(logsumexp(scores))
        logpart=norm+math.log(V/count)
        check(-300<logpart<300,'Insertion integral unresolved. Check force field, temperature or cell.')
        weights=np.exp(scores-norm)
        ess=float(1/(weights@weights))
        if ess<count*.01:
            warnings.append(gas+' has low insertion support. Increase samples or re-evaluate the force field.')
        # molecules per cell * 1000 / molar mass in g/mol -> mmol/g
        kh=float(math.exp(logpart)*1e-25/(KB*T)*1000/mass)
        q=float(R*(T-weights@(heatK if quantum else energyK)[gas])/1000)
        data=dict(henryMmolGBar=kh,henrySEMmolGBar=kh*se(weights*count),
                  insertionEffectivePoints=ess,zeroLoadingHeatKJMol=q,quantumLengthSquaredA2=fh[gas])
        if s['gcmcMoves']:
            rng=np.random.default_rng([s['seed'],list(GAS).index(gas),137])
            rows=[gcmc(points,s,cell,weights,logpart,gas,p,rng,tick) for p in x]
            data['gcmc']=rows
            vals=[float(r['meanPerCell']*1000/mass) for r in rows]
            if any(r['accepted']<50 for r in rows):
                warnings.append(gas+' has fewer than 50 accepted moves at some pressures. Use longer chains.')
        else:
            vals=[kh*p for p in x]
        adsorption[gas]=data
        series.append(dict(label=gas,values=vals))
    ratios={a+'/'+b:adsorption[a]['henryMmolGBar']/adsorption[b]['henryMmolGBar']
            for a in gases for b in gases if a!=b}
    y='Pure gas GCMC (mmol/g)' if s['gcmcMoves'] else 'Henry limit extrapolation (mmol/g)'
    if not s['gcmcMoves']:
        warnings.append('Henry slopes extrapolated through zero. Only valid at sufficiently low pressure.')
    return dict(kind='porous',format='aether.porous.v1',settings=s,engine='Aether · rigid pore model',
                summary=f"Probe {100*geometry['probeFraction']:.2f}% · {geometry['probeAreaM2G']:.1f} m²/g",
                warnings=warnings,converged=None,geometry=geometry,adsorption=adsorption,
                henrySelectivity=ratios,chart=dict(xLabel='Pressure (bar)',yLabel=y,x=x,series=series),
                table=dict(columns=['Pressure (bar)']+[g+' (mmol/g)' for g in gases],
                           rows=[list(r) for r in zip(x,*[v['values'] for v in series])]),
                external=export(s,cell,heights,frac,labels),statistics=dict(
                    pairs=pairs,imageSites=len(ids),elapsedSeconds=time.monotonic()-start))

def export(s,cell,heights,frac,labels):
    lengths=np.linalg.norm(cell,axis=1)
    cif=['data_framework',"_symmetry_space_group_name_H-M 'P 1'",
         "_symmetry_space_group_name_Hall 'P 1'",'_symmetry_Int_Tables_number 1']
    for i,axis in enumerate('abc'):
        cif.append(f'_cell_length_{axis} {lengths[i]:.12g}')
    for i,axis in enumerate(('alpha','beta','gamma')):
        j,k=(i+1)%3,(i+2)%3
        cosine=cell[j]@cell[k]/lengths[j]/lengths[k]
        cif.append(f'_cell_angle_{axis} {math.degrees(math.acos(cosine)):.12g}')
    cif.extend(['loop_', '_symmetry_equiv_pos_as_xyz', "'x,y,z'",'loop_',
                '_atom_site_label','_atom_site_type_symbol','_atom_site_fract_x',
                '_atom_site_fract_y','_atom_site_fract_z'])
    for n,(name,v) in enumerate(zip(labels,frac)):
        cif.append(f'{name}{n+1} {name} '+' '.join(f'{x:.14g}' for x in v))
    probe=str(s['probeA'])
    zeo=[['network','-ha','-'+opt]+([] if opt=='res' else [probe,probe,str(s['samples'])])+
         ['framework.'+opt,'framework.cif'] for opt in ('res','sa','vol','psd')]
    ff=dict(MixingRule='Lorentz-Berthelot',TruncationMethod='shifted',TailCorrections=False,
            CutOffVDW=s['cutoffA'],PseudoAtoms=[],SelfInteractions=[])
    def atom(name,host,el,mass,sig,eps):
        ff['PseudoAtoms'].append(dict(name=name,framework=host,print_to_output=True,element=el,
                                      print_as=el,mass=mass,charge=0.,source='Aether input'))
        ff['SelfInteractions'].append(dict(name=name,type='lennard-jones',parameters=[eps,sig],source='Aether input'))
    for el,(m,_,sig,e) in s['hostParameters'].items():
        atom(el,True,el,m,sig,e)
    reps=np.maximum(1,np.ceil(2*s['cutoffA']/heights)).astype(int).tolist()
    system=dict(Type='Framework',Name='framework',NumberOfUnitCells=reps,ChargeMethod='None',
                ExternalTemperature=s['temperatureK'])
    molecules={}; adsorption={}; diffusion={}
    for gas in s['gases']:
        m,sig,e,el=GAS[gas]
        atom(gas,False,el,m,sig,e)
        molecules[gas]=dict(pseudoAtoms=[[gas,[0.,0.,0.]]])
        common=dict(Name=gas,TranslationProbability=.5,ReinsertionProbability=.5)
        cycle=dict(NumberOfProductionCycles=100000,NumberOfInitializationCycles=5000,
                   NumberOfEquilibrationCycles=10000,PrintEvery=1000,ForceField='.')
        adsorption[gas]=[dict(**cycle,SimulationType='MonteCarlo',
            Systems=[dict(**system,ExternalPressure=pressure*1e5)],
            Components=[dict(**common,FugacityCoefficient=1.,IdealGasRosenbluthWeight=1.,
                             SwapProbability=1.,WidomProbability=1.,CreateNumberOfMolecules=0)])
                         for pressure in s['pressuresBar']]
        diffusion[gas]=dict(**cycle,SimulationType='MolecularDynamics',
            Systems=[dict(**system,Ensemble='NVT',ComputeMSD=True,SampleMSDEvery=10,WriteMSDEvery=5000)],
            Components=[dict(**common,CreateNumberOfMolecules=1)])
    return dict(cif='\n'.join(cif)+'\n',zeo=zeo,raspa=dict(forceField=ff,molecules=molecules,
              adsorption=adsorption,diffusion=diffusion),instructions=[
                  'External programs were not executed. Export only after reviewing parameters.',
                  'Zeo++ uses its own radii and percolation rules.',
                  'RASPA3 inputs use a classical rigid framework without FH2. Check temperature, loading and run length.'])


NUM=r'[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?'


def parse_output(kind,text,window_ps=None):
    """Import one external observable at a time. Never interpret a path or command."""
    check(type(text) is str and 0<len(text)<=4_000_000,'Supply text up to 4 MB')
    def one(pattern):
        found=re.findall(pattern,text,flags=re.MULTILINE)
        check(len(found)==1,'Expected one result. Split repeated runs or components.')
        v=np.asarray(found[0],float)
        check(np.isfinite(v).all() and (v>=0).all(),'Invalid external result')
        return v.tolist()
    if kind=='zeo-sa':
        return dict(accessibleAreaM2G=one(r'\bASA_m\^2/g:\s*('+NUM+r')\b'))
    if kind=='zeo-vol':
        v=one(r'\bAV_Volume_fraction:\s*('+NUM+r')\b')
        check(v<=1,'Invalid accessible fraction')
        return dict(accessibleFraction=v)
    if kind=='zeo-res':
        v=one(r'^\S+[ \t]+('+NUM+r')[ \t]+('+NUM+r')[ \t]+('+NUM+r')[ \t]*\r?$')
        check(v[0]>=v[2]>=v[1],'Invalid sphere diameter order')
        return dict(includedA=v[0],freeA=v[1],includedAlongFreeA=v[2])
    if kind in ('raspa-loading','raspa-henry'):
        henry=kind=='raspa-henry'
        tag=r'Average Henry coefficient:' if henry else r'Abs\. loading average'
        unit='mol/kg/Pa' if henry else 'mol/kg-framework'
        mean,err=one(tag+r'\s+('+NUM+r')\s+\+/-\s+('+NUM+r')\s+\['+unit+r'\]')
        return dict(value=mean,reportedUncertainty=err,unit=unit)
    check(kind=='raspa-msd','Unknown output format')
    a,b=vec(window_ps,2,0,1e12,'window_ps')
    check(b>a,'Choose an increasing time window')
    data=[]
    for line in text.splitlines():
        line=line.split('#')[0].strip()
        if line:
            cols=line.split()
            check(len(cols)>=2 and all(re.fullmatch(NUM,x) for x in cols[:2]),'Expected time and total MSD')
            data.append([float(x) for x in cols[:2]])
    m=np.asarray(data)
    check(len(m)>=5 and np.isfinite(m).all() and np.min(m)>=0 and np.all(np.diff(m[:,0])>0),'Invalid MSD series')
    t,y=m[(m[:,0]>=a)&(m[:,0]<=b)].T
    check(len(t)>=5 and np.ptp(y)>0,'Need five or more distinct MSD samples')
    slope,intercept=np.polyfit(t,y,1)
    check(slope>0,'No positive diffusion slope')
    r2=1-np.sum((y-slope*t-intercept)**2)/np.sum((y-y.mean())**2)
    return dict(diffusivityM2S=float(slope*1e-8/6),rSquared=float(r2),interceptA2=float(intercept),
                n=len(t),windowPs=[float(t[0]),float(t[-1])],
                warning='Check the diffusive regime and independent trajectories. Assumes 3D total MSD in Å² and time in ps.')


if __name__=='__main__':
    data=json.loads(sys.stdin.buffer.read(8388609).decode('utf-8-sig'))
    print(json.dumps(calculate(data),allow_nan=False))

