"""GFN2-xTB comparison benchmark. Run explicitly with an installed libxtb and an xtb executable."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import statistics
import subprocess
import tempfile
import time

root = Path(__file__).resolve().parents[1]
module = runpy.run_path(str(root/'bridge/gfn2_xtb.py'))
solve = module['calculate']
bohr = module['BOHR_A']


def cases():
    water = json.loads((root/'examples/gfn2-xtb.json').read_bytes())
    yield 'water', water
    methane = [dict(el='C',x=0,y=0,z=0)]
    for a,b in [(1,1),(-1,-1),(-1,1),(1,-1)]:
        methane.append(dict(el='H',x=.631*a,y=.631*b,z=.631*a*b))
    yield 'methane', dict(water, atoms=methane)
    ring = [dict(el=e,x=r*math.cos(t),y=r*math.sin(t),z=0.0)
            for e,r in [('C',1.398),('H',2.485)] for t in [k*math.pi/3 for k in range(6)]]
    yield 'benzene', dict(water, atoms=ring)


def reference(job, exe):
    atoms = job['atoms']
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp)/'source.xyz'
        src.write_text(f'{len(atoms)}\nGFN2 check\n'+''.join(
            '{el} {x:.15f} {y:.15f} {z:.15f}\n'.format(**a) for a in atoms))
        p = subprocess.run([str(exe),src.name,'--grad','--gfn','2','--acc',str(job['accuracy']),
                            '--iterations',str(job['maxCycles']),'--norestart'],cwd=tmp,
                           check=True,text=True,capture_output=True,timeout=120)
        e = float(next(s.split()[3] for s in p.stdout.splitlines() if 'TOTAL ENERGY' in s))
        g = (Path(tmp)/'gradient').read_text().splitlines()[2+len(atoms):2+2*len(atoms)]
        return e, [float(v.replace('D','E')) for row in g for v in row.split()]


def compare(job, exe, repeats):
    e,g = reference(job,exe)
    sp = solve(job)
    analytic = sum(sp['gradientHaBohr'],[])
    assert len(g)==len(analytic)
    ge = max(abs(x-y) for x,y in zip(analytic,g))
    ee = abs(e-sp['energyHa'])
    assert ee<1.e-8 and ge<1.e-6,(ee,ge)
    verified = solve(dict(job,task='batch',verify='all'))
    checks = verified['restartChecks']
    # Independent central energy derivatives at the actual displaced geometries.
    pts = verified['points']
    fd = [(p['energyHa']-m['energyHa'])/(2*job['stepBohr']) for p,m in zip(pts[::2],pts[1::2])]
    err = max(abs(x-y) for x,y in zip(analytic,fd))
    assert err<2.e-6,err
    runs = []
    for i in range(repeats+1):
        rows = {}
        for warm in ((False,True) if i%2 else (True,False)):
            cpu,wall = time.process_time(),time.perf_counter()
            m = solve(dict(job,task='hessian',reuse=warm))
            rows['restart' if warm else 'fresh'] = dict(cpu=time.process_time()-cpu,
                wall=time.perf_counter()-wall, calls=m['evaluations'], asymmetry=m['rawAsymmetryHaBohr2'])
            if warm:
                assert m['restartCount']==len(pts)
                hw=m['hessianHaBohr2']
            else:
                hc=m['hessianHaBohr2']
        diff=max(abs(x-y) for x,y in zip(sum(hw,[]),sum(hc,[])))
        assert diff<1.e-4,diff
        if i:
            runs.append(dict(**rows,first='fresh' if i%2 else 'restart',maxHessianChangeHaBohr2=diff))
    def speed(k):
        return statistics.median(p['fresh'][k] for p in runs)/statistics.median(p['restart'][k] for p in runs)
    return dict(library=sp['library'],atoms=len(job['atoms']),stepBohr=job['stepBohr'],energyHa=sp['energyHa'],
                absCliEnergyErrorHa=ee,maxCliGradientErrorHaBohr=ge,maxCentralDifferenceErrorHaBohr=err,
                restarts=len(checks),maxRestartEnergyErrorHa=max(r['energyErrorHa'] for r in checks),
                maxRestartGradientErrorHaBohr=max(r['maxGradientErrorHaBohr'] for r in checks),
                timings=runs,medianCpuRatio=speed('cpu'),medianWallRatio=speed('wall'))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('xtb',type=Path)
    ap.add_argument('--repeats',type=int,default=6)
    args=ap.parse_args()
    assert args.xtb.is_absolute() and args.repeats>=2 and args.repeats%2==0
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
        os.environ[key]='1'
    report=dict(cliSHA256=hashlib.sha256(args.xtb.read_bytes()).hexdigest(),cases={})
    for name,job in cases():
        report['cases'][name]=compare(job,args.xtb,args.repeats)
    print(json.dumps(report,indent=2,allow_nan=False))
