"""Reproduce the paired H/D density, derivative and water harmonic tests from the project root."""
from pathlib import Path
import json, runpy, time, platform, sys
import numpy as np
import pyscf
from pyscf import dft, gto, lib
ROOT=Path(__file__).resolve().parents[1]
engine=runpy.run_path(str(ROOT/'bridge/isotope_audit.py'))
jobs=runpy.run_path(str(ROOT/'bridge/jobs.py'))
lib.num_threads(1)
target=ROOT/'work/isotope-validation'
target.mkdir(parents=True,exist_ok=True)
def save(name,obj):
    (target/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf8')

def cases():
    water=[('O',0,0,0),('H',0,.757,.586),('H',0,-.757,.586)]
    bridge=[('F',0,0,-1.14),('H',0,0,0),('F',0,0,1.14)]
    for key,atoms,charge,sites in [('water',water,0,(2,3)),('fhf',bridge,-1,(2,))]:
        for iso in ('H','D'):
            yield key+iso,dict(kind="NEO-MP2",charge=charge,basis="sto-3g",atoms=[dict(el=a,x=x,y=y,z=z) for a,x,y,z in atoms],
                    nuclei=[dict(atom=i,isotope=iso) for i in sites],cores=1,memoryMB=1024,maxCycle=150,gradient=True)

def spectrum(basis,bridge=False):
    start=time.perf_counter()
    a=list(cases())[2 if bridge else 0][1]['atoms']
    mol=gto.M(atom=[(i['el'],[i[k] for k in 'xyz']) for i in a],charge=-1 if bridge else 0,basis=basis,verbose=0,max_memory=1700)
    def solve(m,dm):
        mf=dft.RKS(m,xc='b3lyp')
        mf.chkfile=None
        mf.grids.level=3
        mf.conv_tol=1.e-11
        mf.kernel(dm0=dm)
        if not mf.converged:raise ValueError('SCF failed')
        return mf,mf.e_tot
    mf,path,g,_=jobs['optimize'](mol,solve,60)
    opt=time.perf_counter()-start
    data=engine['harmonic_series'](mf,{k:([18.99840316,m,18.99840316] if bridge else [15.99491462,m,m]) for k,m in [('H',1.00782503),('D',2.01410178)]})
    if bridge:
        data.update(method='BO B3LYP/'+basis,gridLevel=3,geometryA=jobs['geometry'](mf.mol),optimizationSeconds=opt,
                    energyHa=mf.e_tot,gradientHaBohr=g,elapsedSeconds=time.perf_counter()-start,pyscf=pyscf.__version__)
        save('fhf-'+basis,data)
        print('FHF',basis,data['H']['wavenumbersCm'],data['D']['wavenumbersCm'],flush=True)
        return
    # Gas-phase fundamental frequencies. Used only after the calculations.
    for key,ref,cas in [('H',[1594.59,3656.65,3755.79],'7732185'),('D',[1178.33,2671.46,2788.05],'7789200')]:
        data[key].update(experimentCm=ref,source='https://webbook.nist.gov/cgi/cbook.cgi?ID=C'+cas+'&Mask=800',
                         residualCm=(np.array(data[key]['wavenumbersCm'])-ref).tolist())
    data['DminusH']={k:(np.array(data['D'][k])-data['H'][k]).tolist() for k in ('wavenumbersCm','experimentCm','residualCm')}
    data.update(method='BO B3LYP/'+basis,gridLevel=3,geometryA=jobs['geometry'](mf.mol),optimizationSeconds=opt,
                energyHa=mf.e_tot,gradientHaBohr=g,elapsedSeconds=time.perf_counter()-start,pyscf=pyscf.__version__)
    print(basis,data['H']['wavenumbersCm'],data['D']['wavenumbersCm'],data['elapsedSeconds'],flush=True)
    save(basis,data)

def densities():
    extra={'s':[1.957,8.734,16.010,31.997,55.0],'p':[9.438,13.795,24.028,42.0],'d':[10.524,19.016,35.0]}
    for key,spec in cases():
        if key.endswith('D'):continue
        spec.pop('gradient')
        for name,basis,nuc,kind in [('base','sto-3g','PB4-D','NEO-HF'),('electronic','6-31g','PB4-D','NEO-HF'),
                                     ('nuclear','6-31g',extra,'NEO-HF'),('correlated','sto-3g','PB4-D','NEO-CASCI')]:
            job=dict(spec,kind=kind,basis=basis,nuclearBasis=nuc)
            if kind=='NEO-CASCI':job.update(roots=1,activeElectrons=2,activeOrbitals=2)
            start=time.perf_counter()
            r=engine['paired'](job,anchor=1)
            r.update(job=job,elapsedSeconds=time.perf_counter()-start,pyscf=pyscf.__version__)
            save(key[:-1]+'-'+name,r)
            print(key,name,r['DminusH'][0],flush=True)

def refine():
    for key,spec in cases():
        if key.endswith('D'):continue
        job=json.loads((target/(key[:-1]+'-nuclear.json')).read_text(encoding='utf8'))['job']
        more={'s':[1.2,1.957,8.734,16.010,31.997,55.0,80.],
              'p':[5.,9.438,13.795,24.028,42.0],'d':[10.524,19.016,35.]}
        finer={**more,'s':[1.2,1.957,4.,8.734,16.010,31.997,55.,80.]}
        levels=[{'basis':'cc-pvdz'},{'nuclearBasis':more},{'basis':'def2-tzvp'},{'nuclearBasis':finer}]
        r=engine['scan'](job,anchor=1,levels=levels,target_a=1.e-4)
        print(key,r['sensitivity'],flush=True)
        save(key[:-1]+'-refined',r)


def optimized():
    for key,spec in cases():
        if key.endswith('D'):continue
        spec.pop('gradient')
        job=dict(spec,kind='NEO-HF',basis='6-31g',neoOptimize=True,steps=60)
        r=engine['paired'](job,anchor=1)
        save(key[:-1]+'-opt',dict(r,job=job,pyscf=pyscf.__version__))
        print(key,'NEO optimized',r['DminusH'][0],flush=True)

def bead_check():
    driver=runpy.run_path(str(ROOT/'bridge/atom_pimd.py'))
    job=json.loads((ROOT/'examples/pimd-water.json').read_text(encoding='utf8'))
    job.update(cores=2,beads=4,memoryMB=1536)
    trials=[]
    for workers in (1,2,2,1):
        start=time.perf_counter()
        r=driver['calculate'](dict(job,potential=dict(job['potential'],beadWorkers=workers)))
        elapsed=time.perf_counter()-start
        trials.append(dict(seconds=elapsed,workers=workers,table=r['table'],stats=r['statistics']['electronic']))
        print('PIMD',workers,elapsed,flush=True)
    table=np.array([t['table']['rows'] for t in trials])
    save('pimd',dict(job=job,trials=trials,maxTraceErrorMeV=float(np.max(abs(table-table[0])))))
    np.testing.assert_allclose(table.max(axis=0),table.min(axis=0),rtol=1.e-8,atol=1.e-6)

def gradients():
    calc=runpy.run_path(str(ROOT/'bridge/theory.py'))['calculate']
    for key,spec in cases():
        tests=[]
        for fast in [False,True,True,False]:
            start=time.perf_counter()
            r=calc(dict(spec,gradientSymmetry=fast),advanced=True)
            tests.append(dict(seconds=time.perf_counter()-start,gradient=r['gradientHaBohr'],energyHa=r['energyHa'],
                              reduced=fast,evaluations=r['neoGeometry']['evaluations']))
        delta=float(np.max(abs(np.array([i['gradient'] for i in tests])-tests[0]['gradient'])))
        if delta>1.e-7:raise ValueError(key+' gradient mismatch')
        save(key+'-gradient',dict(job=spec,tests=tests,maxErrorHaBohr=delta,pyscf=pyscf.__version__,platform=platform.platform()))
        print(key,delta,[t['seconds'] for t in tests],flush=True)

if __name__=='__main__':
    for task in sys.argv[1:] or ['density','cc-pvdz','def2-tzvp','bridge','gradient','pimd','opt','refine']:
        if task=='density':densities()
        elif task=='gradient':gradients()
        elif task=='pimd':bead_check()
        elif task=='bridge':spectrum('cc-pvdz',True)
        elif task=='opt':optimized()
        elif task=='refine':refine()
        else:spectrum(task)
