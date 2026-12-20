"""Reproduce the molecular HF comparison with two Aether source snapshots."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import runpy
import statistics
import time

for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
os.environ['PYSCF_CONFIG_FILE']=os.devnull
import numpy as np
import pyscf
from pyscf import gto,lib,scf

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'bridge/aether_scf.py'


def once(api,case):
    t=time.perf_counter()
    mol=gto.M(atom=case['geometry'],spin=case['spin'],basis=case['basis'],
              unit='Angstrom',verbose=0,max_memory=1024)
    mf=scf.UHF(mol) if mol.spin else scf.RHF(mol)
    mf.max_cycle=100
    mf.conv_tol=1.e-12
    mf.conv_tol_grad=1.e-7
    mf.chkfile=None
    mf,_,report=api['solve'](mf,target='reference',mode=case['mode'],cores=1)
    elapsed=time.perf_counter()-t
    if not mf.converged or not report['trace'][-1]['verification']:
        raise RuntimeError('Missing unshifted convergence')
    return mf,dict(seconds=elapsed,energyHa=report['energyHa'],cycles=report['cycles'],
                   gradient=report['trace'][-1]['gradient'],warnings=report['warnings'],
                   spinSquared=report['spinSquare'],packed=report['packedPairs'],
                   shared=report.get('sharedPairs',False),ao=mol.nao)


def compare(paths,repeat):
    lib.num_threads(1)
    apis={name:runpy.run_path(str(path)) for name,path in paths.items()}
    api=apis['current']
    result=dict(pyscf=pyscf.__version__,numpy=np.__version__,os=platform.system(),machine=platform.machine(),
                threads=lib.num_threads(),memoryMB=1024,tolHa=1e-12,gradTol=1e-7,
                sourceSHA256={k:hashlib.sha256(p.read_text(encoding='utf-8').encode()).hexdigest()
                              for k,p in paths.items()},cases=[])
    for label,geometry,spin,basis,mode in [
        ('N2 stretch','N 0 0 0; N 0 0 1.65',0,'cc-pvtz','auto'),
        ('O2 triplet','O 0 0 0; O 0 0 1.21',2,'cc-pvtz','auto'),
        ('NO radical','N 0 0 0; O 0 0 1.15',1,'cc-pvtz','auto'),
        ('N2 two starts','N 0 0 0; N 0 0 1.10',0,'cc-pvtz','search')]:
        case=dict(name=label,geometry=geometry,spin=spin,basis=basis,mode=mode,
                  runs={k:[] for k in apis},maxEnergyDeltaHa=0.,minOccupiedCosine=1.,
                  maxDensityDelta=0.,maxSpinDelta=0.,maxRebuildErrorHa=0.)
        for impl in apis.values():
            once(impl,case) # warm imports, no retained solver, geometry or integrals
        for index in range(repeat):
            runs={}
            for name in (list(apis) if index%2==0 else list(reversed(apis))):
                mf,record=once(apis[name],case)
                case['runs'][name].append(record)
                runs[name]=mf
            a,b=runs['previous'],runs['current']
            spaces=[api['occupied'](m.mo_coeff,m.mo_occ) for m in (a,b)]
            overlap=api['match'](*spaces,a.get_ovlp())
            error=abs(a.e_tot-b.e_tot)
            density=float(np.max(np.abs(a.make_rdm1()-b.make_rdm1())))
            spin_error=abs(float(a.spin_square()[0]-b.spin_square()[0]))
            refs={}
            if not api['verify_rebuild'](b,refs,1.e-12,1.e-7):
                raise RuntimeError('Independent PySCF Fock rebuild failed')
            case['minOccupiedCosine']=min(case['minOccupiedCosine'],overlap)
            case['maxEnergyDeltaHa']=max(case['maxEnergyDeltaHa'],error)
            case['maxSpinDelta']=max(case['maxSpinDelta'],spin_error)
            case['maxDensityDelta']=max(case['maxDensityDelta'],density)
            case['maxRebuildErrorHa']=max(case['maxRebuildErrorHa'],refs['rebuildErrorHa'])
            if (error>1.e-10 or overlap<.99999999 or spin_error>1.e-7 or density>1.e-6
                    or case['runs']['previous'][-1]['warnings']!=case['runs']['current'][-1]['warnings']):
                raise RuntimeError(f'Different electronic solutions at {label}')
        t={k:statistics.median(r['seconds'] for r in runs) for k,runs in case['runs'].items()}
        case.update(medianSeconds=t,speedup=t['previous']/t['current'])
        result['cases'].append(case)
        print(label,t,case['speedup'],flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--previous',required=True,type=Path,help='prior aether_scf.py')
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--repeat',type=int,default=4)
    opt=parser.parse_args()
    if opt.repeat<2 or opt.repeat%2 or opt.out.exists():
        parser.error('Choose an even repeat count >=2 and a new output file.')
    result=compare(dict(previous=opt.previous,current=SOURCE),opt.repeat)
    opt.out.write_text(json.dumps(result,allow_nan=False,indent=2)+'\n',encoding='utf-8')
