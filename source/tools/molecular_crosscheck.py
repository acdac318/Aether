"""Independent fixed-geometry checks of Aether SCF and analytic nuclear gradients."""
import argparse
import contextlib
import io
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SCF = ROOT/'bridge'/'aether_scf.py'
SCRIPT = Path(__file__).resolve()
FORMAT = 'aether.molecular-crosscheck.v1'
LIMIT = dict(energyHa=2e-7, scfEnergyHa=2e-7, gradientHaBohr=2e-6,
             translationHaBohr=2e-7, torqueHa=2e-6, spinSquared=2e-6,
             geometryBohr=1e-12, repulsionHa=1e-10,responseResidual=1e-11)
THREADS = {k:'1' for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS',
            'NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS','OMP_THREAD_LIMIT')}
Z = dict(H=1,Li=3,C=6,N=7,O=8,F=9)
# Diagnostic geometries in bohr, deliberately unsymmetrized and unrelaxed.
GEOMETRIES = {
    'water': (0,1,[['O',0,0,0],['H',0,1.4,1.1],['H',0,-1.4,1.1]]),
    'ammonia': (0,1,[['N',0,0,.2],['H',1.8,0,-.5],['H',-.9,1.53,-.42],['H',-.93,-1.52,-.41]]),
    'formaldehyde': (0,1,[['O',.01,.07,2.30],['C',0,0,0],['H',0,1.76,-1.12],['H',0,-1.79,-1.05]]),
    'carbon-dioxide': (0,1,[['O',.02,0,2.18],['C',0,-.08,0],['O',0,.01,-2.32]]),
    'lithium-fluoride': (0,1,[['Li',0,0,0],['F',.11,.12,3.05]]),
    'hydroxide': (-1,1,[['O',.2,-.3,1.0],['H',.3,.3,-.74]]),
    'ammonium': (1,1,[['N',.05,0,0],['H',1.15,1.09,1.11],['H',1.12,-1.13,-1.14],
                      ['H',-1.11,1.13,-1.15],['H',-1.12,-1.11,1.14]]),
    'nitrogen': (0,1,[['N',0,0,-1.04],['N',0,0,1.04]]),
    'stretched-nitrogen': (0,1,[['N',0,0,-1.55],['N',0,0,1.55]]),
    'methyl': (0,2,[['C',0,0,0],['H',2.03,0,0],['H',-1.03,1.76,.04],['H',-1.01,-1.74,.01]]),
    'oxygen': (0,3,[['O',0,0,-1.155],['O',0,0,1.155]]),
}


def catalog():
    cases = {}
    for name,(charge,mult,atoms) in GEOMETRIES.items():
        ref = 'RHF' if mult == 1 else 'UHF'
        for method in ([ref,'MP2'] if name in ('water','ammonia','formaldehyde','nitrogen','hydroxide') else [ref]):
            cases[name+'-'+method.lower()] = dict(method=method,reference=ref,basis='cc-pvdz',
                charge=charge,multiplicity=mult,atomsBohr=atoms,pointGroup='C1',spherical=True,
                frozenCore=0,densityFitting=False,derivative='analytic',threads=1,scfToleranceHa=1e-12)
    cases['lithium-fluoride-default-rhf']=dict(cases['lithium-fluoride-rhf'],control=True)
    cases['lithium-fluoride-rhf']['lithiumD']=.1144
    return cases


def radial_signature(shells):
    """Hash the contracted radial span, insensitive to shell ordering and rescaling."""
    import numpy as np
    groups={}
    for atom,angular,exponents,columns in shells:
        key=f'{atom+1}:{angular}'
        for column in columns:
            groups.setdefault(key,[]).append(dict(zip(exponents,column)))
    signature={}
    for key,columns in groups.items():
        exponents=sorted({float(e) for col in columns for e in col})
        mat=np.array([[col.get(e,0.) for col in columns] for e in exponents])
        u,s,_=np.linalg.svd(mat,full_matrices=False)
        if s[-1]<1.e-10 or len(s)!=len(columns):
            raise ValueError('Linearly dependent radial contractions')
        # A shell can include multiples of another available primitive.
        # Compare projectors in a common primitive basis.
        quantized=np.rint((u@u.T)*1.e8).astype('int64').tolist()
        signature[key]=hashlib.sha256(json.dumps([exponents,quantized]).encode()).hexdigest()
    return signature


def mp2_gradients(post):
    """Run stock MP2, then refine only the single real RHF CPHF solve in this isolated worker."""
    from pyscf.scf import cphf
    import scipy
    from scipy.sparse.linalg import LinearOperator, gmres
    from unittest.mock import patch
    import numpy as np
    original=cphf.solve
    initial=[]
    info=dict(scipy=scipy.__version__,solver='GMRES',absoluteTolerance=1.e-13)
    def response(fvind,energy,occ,h1,s1=None,**kw):
        gap=energy[occ==0,None]-energy[occ>0]
        if (s1 is not None or gap.shape!=h1.shape or np.iscomplexobj(h1) or
                not np.all(gap>0.) or set(kw)-{'max_cycle'}):
            raise ValueError('Expected one real restricted MP2 response without overlap derivatives')
        rhs=-h1/gap
        def action(x):
            x=x.reshape(gap.shape)
            return x+fvind(x).reshape(gap.shape)/gap
        if not initial:
            x,other=original(fvind,energy,occ,h1,**kw)
            initial.append((x.copy(),rhs.copy()))
            raw=action(x)-rhs
            info.update(stockResidual=float(np.linalg.norm(raw)),
                        stockUnscaledResidual=float(np.linalg.norm(raw*gap)))
            return x,other
        if len(initial)!=1 or not np.allclose(rhs,initial[0][1],rtol=0,atol=1.e-13):
            raise ValueError('Unexpected repeated response or changed right hand side')
        x=initial[0][0]
        initial.append(None)
        # Solve only for the correction. Use the same gap scaling and Fock response.
        op=LinearOperator((gap.size,gap.size),matvec=lambda z:action(z).ravel(),dtype=np.float64)
        history=[]
        dx,status=gmres(op,(rhs-action(x)).ravel(),atol=info['absoluteTolerance'],rtol=0.,
                        restart=30,maxiter=6,callback_type='pr_norm',callback=history.append)
        fixed=x+dx.reshape(gap.shape)
        residual=action(fixed)-rhs
        info.update(iterations=len(history),residual=float(np.linalg.norm(residual)),
                    unscaledResidual=float(np.linalg.norm(residual*gap)))
        if status or info['residual']>LIMIT['responseResidual']:
            raise ValueError('Refined CPHF failed the direct residual check')
        return fixed,None
    with patch.object(cphf,'solve',response):
        stock=post.nuc_grad_method().kernel()
        if len(initial)!=1:
            raise RuntimeError('Expected one stock CPHF solve')
        fixed=post.nuc_grad_method().kernel()
    if len(initial)!=2:
        raise RuntimeError('Missing corrected CPHF solve')
    info.update(stockGradientHaBohr=stock.tolist(),
                changeHaBohr=float(np.max(abs(fixed-stock))))
    return fixed,info


def aether_worker():
    from pyscf import gto, scf, lib, mp, __version__
    import numpy as np
    lib.num_threads(1)
    solve = runpy.run_path(str(SCF))['solve']

    def run(case):
        basis=case['basis']
        if 'lithiumD' in case:
            import copy
            li=copy.deepcopy(gto.basis.load(basis,'Li'))
            d=[s for s in li if s[0]==2]
            if len(d)!=1 or len(d[0])!=2 or len(d[0][1])!=2:
                raise ValueError('Unexpected lithium d contraction')
            d[0][1][0]=case['lithiumD']
            basis={'Li':li,'F':basis}
        mol = gto.M(atom=[(a[0],a[1:]) for a in case['atomsBohr']],basis=basis,cart=False,
                    unit='Bohr',charge=case['charge'],spin=case['multiplicity']-1,symmetry=False,
                    max_memory=800,verbose=0)
        mf = scf.RHF(mol) if case['reference']=='RHF' else scf.UHF(mol)
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-8
        mf.direct_scf_tol = 1e-14
        mf.max_cycle = 160
        mf.chkfile = None
        mf,_,report = solve(mf,mode='verify',target='reference',cores=1)
        if not (mf.converged and report['converged']):
            raise RuntimeError('Aether SCF failed its unshifted convergence check')
        ref = 'UHF' if mf.istype('UHF') else 'RHF'
        method = ref
        post = mf
        if case['method']=='MP2':
            post = mp.MP2(mf,frozen=0).run()
            method = 'MP2'
        if method=='MP2':
            gnuc,response=mp2_gradients(post)
        else:
            gnuc,response=post.nuc_grad_method().kernel(),None
        if not np.all(np.isfinite(gnuc)):
            raise ValueError('Nonfinite gradient')
        flags = {k:report[k] for k in ('cycles','internalStable','externalStable','warnings','packedPairs',
                                       'energyToleranceHa','gradientTolerance','state')}
        finite = None
        if method=='MP2':
            idx=int(abs(gnuc).argmax())
            def displaced(sign):
                xyz=mol.atom_coords().copy()
                xyz.flat[idx]+=sign*0.0002
                other=mol.set_geom_(xyz,unit='Bohr',inplace=False)
                check=scf.RHF(other)
                check.conv_tol=1e-12
                check.conv_tol_grad=1e-8
                check.direct_scf_tol=1e-14
                check.kernel(dm0=mf.make_rdm1())
                if not check.converged:
                    raise ValueError('SCF did not converge for finite difference')
                return float(mp.MP2(check,frozen=0).run().e_tot)
            finite=dict(componentIndex=idx,stepBohr=.0002,plusHa=displaced(1),minusHa=displaced(-1))
        shells=[(mol.bas_atom(i),mol.bas_angular(i),mol.bas_exp(i),mol.bas_ctr_coeff(i).T)
                for i in range(mol.nbas)]
        li_d=[float(ex[0]) for atom,l,ex,_ in shells if l==2 and mol.atom_symbol(atom)=='Li']
        return dict(version=__version__,threads=int(lib.num_threads()),basis=case['basis'],
                    radial=radial_signature(shells),lithiumD=li_d[0] if li_d else None,
                    reference=ref,method=method,charge=int(mol.charge),multiplicity=int(mol.spin+1),
                    alpha=int(mol.nelec[0]),beta=int(mol.nelec[1]),spherical=not mol.cart,
                    pointGroup=mol.groupname.upper(),derivative='analytic',nao=int(mol.nao),
                    frozenCore=int(post.frozen or 0) if post is not mf else 0,
                    densityFitting=any(getattr(obj,'with_df',None) is not None for obj in (mf,post)),
                    elements=[mol.atom_symbol(i) for i in range(mol.natm)],geometryBohr=mol.atom_coords().tolist(),
                    repulsionHa=float(mol.energy_nuc()),energyHa=float(post.e_tot),scfEnergyHa=float(mf.e_tot),
                    gradientHaBohr=gnuc.tolist(),spinSquared=float(mf.spin_square()[0]),
                    scf=flags,scfToleranceHa=report['energyToleranceHa'],finiteDifference=finite,
                    response=response)
    return run


def psi4_worker():
    os.environ['PSI_SCRATCH']='.'
    import psi4 as p
    import numpy as np
    p.core.set_output_file('psi4.log',False)
    p.core.IOManager.shared_object().set_default_path('.')
    p.set_num_threads(1)
    p.set_memory(800000000)

    def run(case):
        p.core.clean()
        p.core.clean_options()
        p.core.clean_variables()
        geom = [f"{case['charge']} {case['multiplicity']}"]
        geom += [' '.join(map(str,row)) for row in case['atomsBohr']]
        geom += ['units bohr','symmetry c1','no_com','no_reorient']
        mol = p.geometry('\n'.join(geom))
        # Psi4 1.11's conventional MP2 gradient dispatch checks a string-valued FREEZE_CORE.
        p.set_options(dict(basis=case['basis'],reference=case['reference'],puream=True,scf_type='pk',
                           mp2_type='conv',freeze_core='false',scf__maxiter=160,scf__e_convergence=1e-12,
                           scf__d_convergence=1e-10,ints_tolerance=1e-14,fail_on_maxiter=True))
        g,w = p.gradient('mp2' if case['method']=='MP2' else 'hf',molecule=mol,dertype=1,return_wfn=True)
        scf_type = p.core.get_global_option('SCF_TYPE')
        mp2_type = p.core.get_global_option('MP2_TYPE')
        a = w.Ca_subset('AO','OCC').np
        b = w.Cb_subset('AO','OCC').np
        spin = (w.nalpha()-w.nbeta())/2
        s2 = spin*(spin+1)+w.nbeta()-np.linalg.norm(a.T@w.S().np@b)**2
        if abs(w.energy()-p.variable('CURRENT ENERGY'))>1e-10:
            raise RuntimeError('Wavefunction and energy disagree')
        if case['method']=='MP2' and abs(w.energy()-p.variable('MP2 TOTAL ENERGY'))>1e-10:
            raise RuntimeError('MP2 energy mismatch')
        basis=w.basisset()
        shells=[]
        for i in range(basis.nshell()):
            sh=basis.shell(i)
            shells.append((sh.ncenter,sh.am,[sh.exp(j) for j in range(sh.nprimitive)],
                           [[sh.original_coef(j) for j in range(sh.nprimitive)]]))
        li_d=[ex[0] for atom,l,ex,_ in shells if l==2 and mol.symbol(atom).title()=='Li']
        return dict(version=p.__version__,threads=p.core.get_num_threads(),
                    radial=radial_signature(shells),lithiumD=li_d[0] if li_d else None,
                    reference=p.core.get_option('SCF','REFERENCE'),method=w.name(),
                    basis=w.basisset().name().lower(),charge=int(mol.molecular_charge()),
                    multiplicity=int(mol.multiplicity()),alpha=w.nalpha(),beta=w.nbeta(),
                    spherical=w.basisset().has_puream(),nao=w.basisset().nbf(),pointGroup=mol.schoenflies_symbol().upper(),
                    derivative='analytic',frozenCore=int(sum(w.frzcpi())),
                    densityFitting=(scf_type!='PK' or mp2_type!='CONV'),scfType=scf_type,mp2Type=mp2_type,
                    elements=[mol.symbol(i).title() for i in range(mol.natom())],geometryBohr=mol.geometry().np.tolist(),
                    repulsionHa=float(mol.nuclear_repulsion_energy()),energyHa=float(w.energy()),
                    scfEnergyHa=float(p.variable('SCF TOTAL ENERGY')),spinSquared=float(s2),
                    gradientHaBohr=g.np.tolist(),scfToleranceHa=p.core.get_option('SCF','E_CONVERGENCE'),
                    densityTolerance=p.core.get_option('SCF','D_CONVERGENCE'))
    return run


def worker(engine,names):
    run = psi4_worker() if engine=='psi4' else aether_worker()
    for name in names:
        try:
            log=io.StringIO()
            with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                row = run(catalog()[name])
            row['diagnostics']=[s.strip() for s in log.getvalue().splitlines() if 'warn' in s.lower() or 'error' in s.lower()]
            line = json.dumps(row,allow_nan=False)
        except Exception as exc:
            line = json.dumps(dict(error=type(exc).__name__+': '+str(exc)[:400]))
        Path(name+'.json').write_text(line,encoding='utf-8')
        print(name,line[:135],flush=True)


def collect(program,engine,names):
    with tempfile.TemporaryDirectory(prefix='aether-mol-') as scratch:
        proc = subprocess.run([str(Path(program).resolve()),'-I','-B','-X','utf8',str(SCRIPT),'--worker',engine,
                               *names],cwd=scratch,env={**os.environ,**THREADS,'TEMP':scratch,'TMP':scratch,
                               'TMPDIR':scratch},check=False)
        records = {}
        for case in names:
            file = Path(scratch)/(case+'.json')
            records[case]=json.loads(file.read_text(encoding='utf-8')) if file.exists() else dict(
                error=f'{engine} worker exited {proc.returncode} without writing a result')
        if proc.returncode:
            raise RuntimeError(f'{engine} worker exited {proc.returncode}')
        return records

def absmax(values):
    return max(abs(v) for v in values)


def vector(field,n):
    if not isinstance(field,list) or len(field)!=n or any(not isinstance(x,list) or len(x)!=3 for x in field):
        raise ValueError('Expected one xyz vector per atom in input order')
    return [v for x in field for v in x]


def residuals(coords,grad):
    translation = [math.fsum(g[i] for g in grad) for i in range(3)]
    torque = [math.fsum(r[i]*g[j]-r[j]*g[i] for r,g in zip(coords,grad))
              for i,j in [(0,1),(1,2),(2,0)]]
    return absmax(translation),absmax(torque)


def compare(case,a,b):
    if 'error' in a or 'error' in b:
        return dict(status='failed',flags=['worker failed'])
    atoms = case['atomsBohr']
    n = len(atoms)
    xyz = [row[1:] for row in atoms]
    elements = [r[0] for r in atoms]
    ne = sum(Z[el] for el in elements)-case['charge']
    nalpha = (ne+case['multiplicity']-1)//2
    expected = {**case,'elements':elements,'alpha':nalpha,'beta':ne-nalpha}
    expected.pop('atomsBohr')
    expected.pop('control',None)
    repulsion = math.fsum(Z[e]*Z[e2]/math.dist(xyz[i],xyz[j])
                          for i,e in enumerate(elements) for j,e2 in enumerate(elements[:i]))
    flags = []
    review = list(a['scf']['warnings'])
    for side,row in [('Aether',a),('Psi4',b)]:
        for key,val in expected.items():
            if row[key]!=val or type(row[key]) is not type(val):
                flags.append(side+' '+key)
        if type(row['nao']) is not int or row['nao']<nalpha:
            flags.append(side+' AO count')
        if not row.get('version'):
            flags.append(side+' engine version')
        if case['method']!='MP2' and abs(row['scfEnergyHa']-row['energyHa'])>1e-10:
            flags.append(side+' SCF energy mismatch')
        if case['method']=='MP2' and row['energyHa']>=row['scfEnergyHa']:
            flags.append(side+' missing correlation')
        if row.get('diagnostics'):
            review.append(side+' diagnostics')
    if a['nao']!=b['nao']:
        flags.append('AO dimension')
    radial=[key for key in sorted(set(a['radial'])|set(b['radial'])) if a['radial'].get(key)!=b['radial'].get(key)]
    if radial or not a['radial']:
        flags.append('radial basis')
    if b['scfType']!='PK' or b['mp2Type']!='CONV':
        flags.append('Psi4 integral route')
    if a['scf']['internalStable'] is not True or (
            case['reference']=='RHF' and a['scf']['externalStable'] is not True):
        review.append('stability')
    ideal = (case['multiplicity']**2-1)/4
    if max(abs(x['spinSquared']-ideal) for x in (a,b))>0.01:
        review.append('spin admixture > 0.01')
    coords = vector(xyz,n)
    ga,gb = vector(a['gradientHaBohr'],n),vector(b['gradientHaBohr'],n)
    delta = [x-y for x,y in zip(ga,gb)]
    worst = max(range(3*n),key=lambda i:abs(delta[i]))
    geometry = max(absmax(x-y for x,y in zip(vector(r['geometryBohr'],n),coords)) for r in (a,b))
    residual = [residuals(xyz,r['gradientHaBohr']) for r in (a,b)]
    errors = dict(energyHa=abs(a['energyHa']-b['energyHa']),scfEnergyHa=abs(a['scfEnergyHa']-b['scfEnergyHa']),
                  gradientHaBohr=abs(delta[worst]),translationHaBohr=max(x[0] for x in residual),
                  torqueHa=max(x[1] for x in residual),spinSquared=abs(a['spinSquared']-b['spinSquared']),
                  geometryBohr=geometry,repulsionHa=max(abs(r['repulsionHa']-repulsion) for r in (a,b)))
    if case['method']=='MP2':
        check = a['finiteDifference']
        data=a['response']
        stock=vector(data['stockGradientHaBohr'],n)
        errors['responseResidual']=data['residual']
        if (data['residual']<0 or data['stockResidual']<0 or
            abs(absmax(x-y for x,y in zip(stock,ga))-data['changeHaBohr'])>1e-14):
            flags.append('MP2 response audit')
        k = check['componentIndex']
        if k != max(range(len(ga)),key=lambda i:abs(ga[i])) or check['stepBohr']!=0.0002:
            flags.append('finite difference settings')
        slope = (check['plusHa']-check['minusHa'])/(2*check['stepBohr'])
        if max(abs(grad[k]-slope) for grad in (ga,gb))>LIMIT['gradientHaBohr']:
            flags.append('MP2 finite difference')
    flags.extend(k for k,v in errors.items() if not math.isfinite(v) or v>LIMIT[k])
    status='failed' if flags else 'agree'
    if (case.get('control') and radial==['1:2'] and a['lithiumD']!=b['lithiumD'] and
        set(flags)<={'radial basis','energyHa','scfEnergyHa','gradientHaBohr'}):
        status='incomparable'
    return dict(status=status,flags=flags,review=review,errors=errors,radialDifferences=radial,
                maxGradientComponent=dict(atom=1+worst//3,axis='xyz'[worst%3]),
                rmsGradientDifferenceHaBohr=math.sqrt(math.fsum(d*d for d in delta)/len(delta)))


def summarize(rows):
    if not rows or len(rows)!=len({r['id'] for r in rows}):
        raise ValueError('Missing or duplicated results')
    for row in rows:
        case = catalog()[row['id']]
        if row['input']!=case:
            raise ValueError('Input changed for '+row['id'])
        expected = compare(case,row['aether'],row['psi4'])
        if expected != row['comparison']:
            raise ValueError('Stale comparison for '+row['id'])
    passed = [r for r in rows if r['comparison']['status']=='agree']
    controls = [r for r in rows if r['comparison']['status']=='incomparable']
    done = [r['comparison']['errors'] for r in rows if 'errors' in r['comparison'] and r not in controls]
    return dict(count=len(rows),agree=len(passed),incomparable=len(controls),failed=len(rows)-len(passed)-len(controls),
                review=[r['id'] for r in rows if r['comparison'].get('review')],
                maximumAbsoluteDifferences={k:max(d[k] for d in done if k in d)
                                            for k in LIMIT if any(k in d for d in done)})


def digest(path):
    return hashlib.sha256(path.read_text(encoding='utf-8').encode()).hexdigest()


def audit(data):
    json.dumps(data,allow_nan=False)
    if data['format']!=FORMAT or data['limits']!=LIMIT:
        raise ValueError('Schema or acceptance limits differ')
    if data['sourceSHA256']!={p.name:digest(p) for p in (SCF,SCRIPT)}:
        raise ValueError('Source file hash mismatch. Regenerate checks with current files.')
    if data['summary']!=summarize(data['cases']):
        raise ValueError('Stale summary')
    if data['catalogComplete'] != (set(r['id'] for r in data['cases'])==set(catalog())):
        raise ValueError('Incorrect catalog coverage')
    return data['summary']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--psi4',type=Path,help='Python executable in a trusted local Psi4 environment')
    parser.add_argument('--output',type=Path,help='New JSON results file')
    parser.add_argument('--audit',type=Path,help='Check existing report against the local source and tolerances')
    parser.add_argument('--worker',choices=['aether','psi4'],help=argparse.SUPPRESS)
    parser.add_argument('cases',nargs='*',help='Optional subset of case identifiers')
    opts=parser.parse_args()
    if opts.audit:
        summary=audit(json.loads(opts.audit.read_text(encoding='utf-8')))
    else:
        names=opts.cases or list(catalog())
        if len(set(names))!=len(names) or set(names)-set(catalog()):
            parser.error('Choose distinct cases from '+', '.join(catalog()))
        if opts.worker:
            worker(opts.worker,names)
            return 0
        if not opts.psi4 or not opts.psi4.is_file() or not opts.output or opts.output.exists():
            parser.error('Supply --psi4 PYTHON and --output NEW_FILE')
        source={p.name:digest(p) for p in (SCF,SCRIPT)}
        a=collect(sys.executable,'aether',names)
        b=collect(opts.psi4,'psi4',names)
        rows=[dict(id=k,input=catalog()[k],aether=a[k],psi4=b[k],comparison=compare(catalog()[k],a[k],b[k]))
              for k in names]
        report=dict(format=FORMAT,limits=LIMIT,sourceSHA256=source,catalogComplete=len(names)==len(catalog()),
                    cases=rows,summary=summarize(rows))
        summary=audit(report)
        with opts.output.open('x',encoding='utf-8') as file:
            file.write(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary,indent=2))
    return int(summary['failed']>0)


if __name__=='__main__':
    sys.exit(main())

