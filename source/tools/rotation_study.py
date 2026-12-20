"""A curated, offline H2/HD/D2 spectroscopic study. Run with --output NEW_DIRECTORY."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import runpy
import shutil
import sys
from time import perf_counter

if __name__=='__main__':
    for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[var]='1'
import numpy as np
import scipy
from scipy.constants import physical_constants

ROOT=Path(__file__).resolve().parents[1]
EX=ROOT/'examples'
RADIAL=runpy.run_path(str(ROOT/'bridge/radial_levels.py'))
ISOTOPES=('H2','HD','D2')
PATHS=('tools/rotation_study.py','bridge/radial_levels.py','examples/rotation-study.json',
       'examples/rotation-curve.csv','examples/rotation-reference.csv')
OBSERVABLE='H2-D2 change in rotational softening at J=1'
CURVE='https://doi.org/10.1063/1.2173250'
REFERENCE='https://doi.org/10.1016/j.jms.2014.03.011'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path,obj):
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf8')


def read_plan(path):
    spec=json.loads(path.read_bytes())
    if (spec['observable']!=OBSERVABLE or spec['electronicSource']!=CURVE or
            spec['comparisonSource']!=REFERENCE or not isinstance(spec['question'],str)
            or not spec['question'].strip()):
        raise ValueError("This recipe is restricted to the hydrogen rotational isotope study")
    for key in ('targetCm1','numericalToleranceCm1','curvatureTargetCm1'):
        if type(spec[key]) not in (float,int) or not 0<spec[key]<math.inf:
            raise ValueError('Expected a finite positive tolerance')
    return spec


def contrasts(g):
    return dict(softening=g[0]-g[1],curvature=2*g[0]-3*g[1]+g[2])


def isotope_difference(c):
    return {key:c['H2'][key]-c['D2'][key] for key in ('softening','curvature')}


def predict(r,v,tolerance):
    """Select resolution by convergence of individual intervals, before reference I/O."""
    mp=physical_constants['proton-electron mass ratio'][0]
    md=physical_constants['deuteron-electron mass ratio'][0]
    masses={'H2':mp/2,'HD':mp*md/(mp+md),'D2':md/2}
    if r.shape!=(37,) or not np.allclose(r,np.arange(4,41)/10,atol=1.e-12,rtol=0):
        raise ValueError("Expected R=0.4 to 4.0 bohr in 0.1 bohr increments")
    def block(n,degree=9,box=(.4,4.),sines=0):
        pot=RADIAL['curve'](r,v,degree)
        levels={key:[RADIAL['levels'](pot,mu,j,box,n,sines=sines) for j in range(3)]
                for key,mu in masses.items()}
        values={key:[x['intervalCm1'] for x in rows] for key,rows in levels.items()}
        parts={key:contrasts(row) for key,row in values.items()}
        return dict(intervals=n,degree=degree,boxBohr=list(box),sineFunctions=sines,
                    levels=levels,intervalsCm1=values,contrastsCm1=parts,isotopeCm1=isotope_difference(parts))
    def compare(a,b):
        maximum=max(abs(x-y) for key in masses for x,y in zip(a['intervalsCm1'][key],b['intervalsCm1'][key]))
        return dict(interval=maximum,**{key:abs(a['isotopeCm1'][key]-b['isotopeCm1'][key])
                                       for key in a['isotopeCm1']})
    checks={}
    def check(name,x,y):
        checks[name]=compare(x,y)
        return max(checks[name].values())<=tolerance
    # Require at least two consecutive grid refinements. Retain all failed checks.
    grids=[]
    stable=0
    for n in (360,720,1440,2880,5760):
        grids.append(block(n))
        if len(grids)>1:
            ok=check('grid-'+str(n),grids[-1],grids[-2])
            stable=(stable+1 if ok else 0)
        if stable>=2:
            break
    best=grids[-1]
    n=best['intervals']
    controls={'box':block(round(n*3./3.6),box=(.5,3.5)),
              'spline7':block(n,degree=7),'spline11':block(n,degree=11),
              'sine64':block(n,sines=64),'sine96':block(n,sines=96)}
    for name,trial in controls.items():check(name,best,trial)
    edge=max(row['boundaryProbability'] for levels in best['levels'].values() for row in levels)
    valid=stable>=2 and edge<1.e-9 and all(max(checks[k].values())<=tolerance for k in controls)
    return dict(solver='BO radial nuclear motion, sixth-order FD and sine Galerkin',
                massesElectron=masses,hartreeCm1=RADIAL['CM'],radialHistory=grids,controls=controls,
                checksCm1=checks,maxBoundaryProbability=edge,numericallyConverged=valid)


def references(path):
    with path.open(encoding='utf8') as f:
        rows=[{k:(str(v) if k=='species' else int(v) if k=='J' else float(v) if v else None)
               for k,v in row.items()} for row in csv.DictReader(f)]
    if (len(rows)!=8 or {(x['species'],x['J']) for x in rows}!=
            {(s,j) for s in ISOTOPES for j in range(3)}-{('HD',2)}):
        raise ValueError('Expected eight distinct J-preserving transitions')
    for row in rows:
        keys=['totalTheory','measured','sigma']
        if (row['species'],row['J'])!=('HD',1):
            keys+=['BO','adiabatic','nonadiabatic','relQED']
        if not all(math.isfinite(row[k]) for k in keys) or row['sigma']<=0:
            raise ValueError("Invalid spectroscopy reference")
    return rows


def compare(prediction,ref,spec):
    """No measured values or published level corrections enter predict()."""
    result=prediction['radialHistory'][-1]
    by={(x['species'],x['J']):x for x in ref}
    table=[]
    for s in ISOTOPES:
        for j,x in enumerate(result['intervalsCm1'][s]):
            row=by.get((s,j),{})
            def diff(k):
                return x-row[k] if row.get(k) is not None else None
            table.append(dict(species=s,J=j,calculatedBO=x,referenceBO=row.get('BO'),
                              diffBO=diff('BO'),experiment=row.get('measured'),
                              sigma=row.get('sigma'),diffExperiment=diff('measured')))
    deviations=[abs(row['diffBO']) for row in table if row['diffBO'] is not None]
    rows={}
    for prop,weights in [('softening',[1,-1,0]),('curvature',[2,-3,1])]:
        terms=[(sign*w,by[s,j]) for s,sign in [('H2',1),('D2',-1)] for j,w in enumerate(weights) if w]
        def combine(column):return math.fsum(w*row[column] for w,row in terms)
        contributions={k:combine(k) for k in ('BO','adiabatic','nonadiabatic','relQED','totalTheory','measured')}
        error=math.sqrt(math.fsum((w*row['sigma'])**2 for w,row in terms))
        value=result['isotopeCm1'][prop]
        delta=value-contributions['measured']
        # Check the change when restoring omitted physics in external calculations.
        # Use absolute increments to avoid accepting a large cancellation.
        change=sum(abs(contributions[k]) for k in ('adiabatic','nonadiabatic','relQED'))
        publishedDiff=abs(value-contributions['BO'])
        high=abs(value-contributions['totalTheory'])
        sensitivity=max([x[prop] for x in list(prediction['checksCm1'].values())[-(len(prediction['controls'])+2):]])
        target=spec['targetCm1' if prop=='softening' else 'curvatureTargetCm1']
        numerical=prediction['numericallyConverged']
        independent=max(deviations)<=1.e-4
        refinement=max(high,change+publishedDiff)+sensitivity<=target
        measured=abs(delta)+error<=target
        rows[prop]=dict(value=value,referenceContributions=contributions,experimentSigmaIndependent=error,
            calculatedMinusMeasured=delta,absoluteModelSteps=change,changeToHigherTheory=high,
            numericalSensitivity=sensitivity,target=target,numerical=numerical,
            independentBO=independent,modelSensitivityPass=refinement,experimentPass=measured,
            status='supported-at-target' if numerical and independent and refinement and measured else 'unresolved')
    return dict(units='cm^-1',lines=table,maxPublishedBODifference=max(deviations),
        comparedBO=len(deviations),comparedExperiment=len(ref),isotope=rows,
        interpretation='Retrospective, target-specific check with unknown correlations of line errors and no rigorous uncertainty bound.',
        absoluteSpectrum='unresolved',novelty='not established')

def plot(analysis,path):
    rows=analysis['isotope']
    parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 384" width="900" height="384">',
           '<title>Isotope differences in vibration-rotation coupling</title>',
           '<rect width="900" height="384" fill="white"/>',
           '<g font-family="Arial, sans-serif" fill="#181818" font-size="15">']
    def label(x,y,s,anchor='start',size=15):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}">{s}</text>')
    def line(x1,y1,x2,y2,width=1):
        parts.append(f'<path d="M{x1},{y1} L{x2},{y2}" stroke="#181818" stroke-width="{width}"/>')
    label(36,34,'Isotope contrast   /   H₂ minus D₂',size=21)
    for left,k,title,lo,step,precision in [(125,'softening','a   Rotational softening',3.800,.002,3),
                                           (567,'curvature','b   Curvature',.028,.0006,4)]:
        row=rows[k]
        width=290
        label(left,78,title,size=18)
        def x(value):return left+width*(value-lo)/(5*step)
        line(left,103,left+width,103)
        line(left,261,left+width,261)
        for i in range(6):
            z=left+i*width/5
            line(z,103,z,110)
            line(z,261,z,254)
            label(z,283,f'{lo+i*step:.{precision}f}','middle',13)
        label(left+width/2,313,'Wavenumber difference (cm⁻¹)','middle')
        for idx,(name,value) in enumerate([('BO',row['value']),('Theory',row['referenceContributions']['totalTheory']),
                                             ('Measured',row['referenceContributions']['measured'])]):
            y=132+50*idx
            z=x(value)
            label(left-11,y+5,name,'end',14)
            if idx==2:
                for w in (-1,1):
                    u=x(value+w*row['experimentSigmaIndependent'])
                    line(u,y-7,u,y+7)
                    line(u,y,z,y)
            if idx==0:
                parts.append(f'<rect x="{z-5}" y="{y-5}" width="10" height="10"/>')
            else:
                fill='white' if idx==1 else '#181818'
                parts.append(f'<circle cx="{z}" cy="{y}" r="5" stroke="#181818" stroke-width="2" fill="{fill}"/>')
    label(36,360,'BO = Aether on the Sims–Hagstrom curve. Theory and measurements = Niu et al. Bars show 1σ assuming independent lines.',size=13)
    parts.append('</g></svg>')
    path.write_text('\n'.join(parts),encoding='utf8')


def publish(out,pred,analysis,spec,elapsed):
    with (out/'spectra.csv').open('w',newline='',encoding='utf8') as f:
        rows=analysis['lines']
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with (out/'convergence.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f)
        w.writerow(['test','max_line_cm-1','softening_cm-1','curvature_cm-1'])
        for name,row in pred['checksCm1'].items():w.writerow([name,row['interval'],row['softening'],row['curvature']])
    plot(analysis,out/'figure.svg')
    s,c=(analysis['isotope'][name] for name in ('softening','curvature'))
    hd=pred['radialHistory'][-1]['contrastsCm1']['HD']['curvature']
    worst=max(abs(t['diffExperiment']) for t in rows if t['diffExperiment'] is not None)
    summary=f"""# Hydrogen isotope effects on the rotational dependence of vibration

## Question

{spec['question']}

## Methods

We used 37 clamped-nuclei energies from Sims and Hagstrom, Table VI, at 0.4–4.0 bohr.
We interpolated the electronic energy without the proton repulsion using a ninth-degree spline
and restored 1/R. For each nuclear reduced mass we added J(J+1)/(2μR²), then solved for
the first two bound radial levels with a sixth-order finite difference stencil.
The final grid used {pred['radialHistory'][-1]['intervals']} intervals. A sine-function Galerkin calculation
checked the discretization. We used the published calculations and experimental
splittings of Niu et al., Tables 3–4, only for comparisons. This is retrospective.
The same theoretical surface is used for all isotopologues.

## Results

Let νJ denote E(1,J) − E(0,J) in cm⁻¹. Differences below subtract D₂ from H₂.

| Observable | Computed | Measured | Signed error | Target | Assessment |
|---|---:|---:|---:|---:|---|
| ν0 − ν1 | {s['value']:.7f} | {s['referenceContributions']['measured']:.5f} | {s['calculatedMinusMeasured']:+.7f} | {s['target']} | {s['status']} |
| 2ν0 − 3ν1 + ν2 | {c['value']:.7f} | {c['referenceContributions']['measured']:.5f} | {c['calculatedMinusMeasured']:+.7f} | {c['target']} | {c['status']} |

The largest difference across {analysis['comparedBO']} published Born–Oppenheimer intervals was
{analysis['maxPublishedBODifference']:.7f} cm⁻¹. Absolute intervals differ from the eight measured
values by up to {worst:.5f} cm⁻¹. The first contrast misses the measured value by
{abs(s['calculatedMinusMeasured'])/s['experimentSigmaIndependent']:.1f} experimental standard deviations
if the input errors are independent. Meeting a target on a difference has limited scope.

![Comparison of isotope differences](figure.svg)

## Limitations and a test

The second combination cancels both a constant and a term proportional to J(J+1).
The computed HD curvature is {hd:.7f} cm⁻¹. A J=2 HD measurement would test it alongside J=0 and 1.
The comparison table does not report that line. No claim of novelty is made.
Adiabatic, nonadiabatic, relativistic and radiative shifts enter the external checks only.
Model changes and numerical sensitivities are empirical diagnostics. They do not provide a rigorous uncertainty bound.

[Electronic energies]({CURVE}) · [Theory and spectroscopy]({REFERENCE})
"""
    (out/'manuscript.md').write_text(summary,encoding='utf8')
    (out/'references.bib').write_text("""@article{sims2006,
 author={Sims, James S. and Hagstrom, Stanley A.},
 title={High precision variational calculations for the Born-Oppenheimer energies of the ground state of the hydrogen molecule},
 journal={The Journal of Chemical Physics}, volume={124}, pages={094101}, year={2006}, doi={10.1063/1.2173250}
}
@article{niu2014,
 author={Niu, M. L. and Salumbides, E. J. and Dickenson, G. D. and Eikema, K. S. E. and Ubachs, W.},
 title={Precision spectroscopy of the {X¹Σ⁺g}, v = 0 to 1 (J = 0 to 2) rovibrational splittings in {H2, HD and D2}},
 journal={Journal of Molecular Spectroscopy}, volume={300}, pages={44--54}, year={2014}, doi={10.1016/j.jms.2014.03.011}
}
""",encoding='utf8')
    for name in PATHS:
        dest=out/name
        dest.parent.mkdir(exist_ok=True)
        shutil.copyfile(ROOT/name,dest)
    (out/'requirements.txt').write_text(f'numpy=={np.__version__}\nscipy=={scipy.__version__}\n',encoding='utf8')
    (out/'reproduce.py').write_text("""from pathlib import Path
import sys, subprocess, json, hashlib, math, tempfile
root=Path(__file__).resolve().parent
for name,digest in json.loads((root/'provenance.json').read_bytes())['files'].items():
    path=(root/name).resolve()
    if not path.is_relative_to(root) or hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError('Evidence changed: '+name)
def same(a,b):
    if type(a)!=type(b):return False
    if isinstance(a,dict):return a.keys()==b.keys() and all(same(v,b[k]) for k,v in a.items())
    if isinstance(a,list):return len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
    if isinstance(a,float):return math.isclose(a,b,rel_tol=1.e-11,abs_tol=1.e-7)
    return a==b
with tempfile.TemporaryDirectory() as folder:
    p=Path(folder)/'replay'
    subprocess.run([sys.executable,'-I','-B',str(root/'tools/rotation_study.py'),'--output',str(p)],check=True)
    for name in ('prediction.json','comparison.json'):
        if not same(json.loads((p/name).read_bytes()),json.loads((root/name).read_bytes())):
            raise ValueError('Replay mismatch: '+name)
print('Input hashes, levels, convergence and comparisons verified')
""",encoding='utf8')
    save(out/'provenance.json',dict(format='aether.rotation.v1',python=sys.version,platform=platform.platform(),
        solverSeconds=elapsed,energySource=CURVE,comparisonSource=REFERENCE,
        trace=['examples/rotation-curve.csv','prediction.json','examples/rotation-reference.csv','comparison.json',
               'spectra.csv','convergence.csv','figure.svg','manuscript.md'],
        files={p.relative_to(out).as_posix():sha(p) for p in sorted(out.rglob('*')) if p.is_file()}))


def run(out):
    spec=read_plan(EX/'rotation-study.json')
    out.mkdir(parents=True,exist_ok=False)
    save(out/'plan.json',dict(**spec,scan=list(ISOTOPES),rotation=[0,1,2],levels=[0,1],
        stoppingRule='Two consecutive stable grid refinements followed by box, interpolation and sine checks',
        selection='Ground electronic surface, bare isotope masses. No fitted shifts.'))
    r,v=np.loadtxt(EX/'rotation-curve.csv',delimiter=',',skiprows=1).T
    t=perf_counter()
    pred=predict(r,v,spec['numericalToleranceCm1'])
    elapsed=perf_counter()-t
    save(out/'prediction.json',pred)
    reference=references(EX/'rotation-reference.csv')
    analysis=compare(pred,reference,spec)
    save(out/'comparison.json',analysis)
    publish(out,pred,analysis,spec,elapsed)
    return analysis


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',required=True,type=Path)
    args=p.parse_args()
    result=run(args.output)
    print(json.dumps({k:q['status'] for k,q in result['isotope'].items()}))
    if any(q['status']!='supported-at-target' for q in result['isotope'].values()):
        sys.exit(1)
