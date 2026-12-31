"""Audit existing periodic NEO results or run a resumable mesh series.

See docs/periodic-series.md for examples and the acceptance rule.
"""
import argparse
import contextlib
import csv
import hashlib
from functools import lru_cache
from importlib.metadata import version
import json
import math
import os
from pathlib import Path
import runpy
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
SOLVER = ROOT / 'bridge' / 'periodic_neo.py'
BANDS = SOLVER.with_name('bands.py')
MODULES = tuple(SOLVER.with_name(k+'.py') for k in (
    'angular_nuclei','periodic_epc','periodic_gradient','bloch_grid','opencl_seed','cubic_grid'))
bands = runpy.run_path(str(BANDS))
check = bands['require']
STATES = ('clamped', 'H', 'D')
EDGE_TIE_EV = 1e-5


def encoded(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()


def digest(obj):
    return hashlib.sha256(encoded(obj)).hexdigest()


def read(path):
    check(0 < path.stat().st_size <= 16*1024**2, 'Expected a nonempty JSON file under 16 MiB')
    data = path.read_bytes()
    return json.loads(data.decode('utf-8-sig')), hashlib.sha256(data).hexdigest()


def fingerprint():
    return dict(python=sys.version.split()[0],
                dependencies={k:version(k) for k in ('numpy','scipy','pyscf')},
                code={f.name:hashlib.sha256(f.read_bytes()).hexdigest()
                      for f in (Path(__file__),SOLVER,BANDS,*MODULES)})


def finite(x):
    return type(x) in (float,int) and math.isfinite(x)


def mesh_key(m):
    check(type(m) is list and len(m)==3 and all(type(n) is int and 1<=n<=16 for n in m)
          and ((max(m)<=12 and math.prod(m)<=216) or len(set(m))==1), 'Use up to 216 k points or 16³ in cubic mode')
    return math.prod(m)


def ordered(meshes):
    check(1<=len(meshes)<=34, 'Use 1–34 distinct nested refinements')
    ms=sorted(meshes,key=mesh_key)
    for x,y in zip(ms,ms[1:]):
        check(x!=y and all(i<=j for i,j in zip(x,y)), 'Duplicate or incomparable meshes')
    return ms


def physical(p):
    # Resource limits affect scheduling. Keep them in each checkpoint and record.
    b = p['bands']
    check(b.keys() <= {'kind','atoms','cell','basis','pseudo','xc','mesh','precision','path','integration'}
          and p.keys() <= {'kind','bands','cores','memoryMB','maxCycles','maxSeconds','toleranceHa','sites','exponents',
                           'aoMode','epc','epcGrid','angular','gradient','optimization','device','fftMesh','symmetry','epcResponse','epcMassDamping'},
          'Unsupported setting in periodic NEO result')
    check(p.get('symmetry','time-reversal') in ('time-reversal','rocksalt'),'Unknown grid reduction')
    check(p.get('optimization') is None,'Mesh comparisons require fixed geometry')
    check(p.get('aoMode','direct') in ('auto','direct','reciprocal') and
          p.get('device','cpu') in ('cpu','opencl') and type(p.get('gradient',False)) is bool,
          'Invalid AO, device or gradient setting')
    epc=p.get('epc','none')
    grid=p.get('epcGrid','standard')
    check(epc in ('none','epc17-1','epc17-2','aether-epc-x') and grid in ('standard','fine'),'Invalid EPC model or grid')
    model = bands['validate']({**b,'mesh':[1,1,1],'pdos':False})
    check(not model['path'] and model['xc']=='lda,vwn' and model['integration']=='fft'
          and model['pseudo']=='gth-pade' and p['kind']=='periodicNEO','Unsupported periodic model')
    ids = p['sites']
    check(1<=len(ids)<=8 and len(set(ids))==len(ids) and all(type(i) is int and
          1<=i<=len(model['atoms']) and model['atoms'][i-1]['el']=='H' for i in ids),'Invalid quantum sites')
    ex = p['exponents']
    check(type(ex) is list and 2<=len(ex)<=10 and all(finite(a) and 1<=a<=1000 for a in ex)
          and all(a<b for a,b in zip(ex,ex[1:])), 'Invalid nuclear exponents')
    ang=p.get('angular')
    if ang is not None:
        check(type(ang) is dict and ang and ang.keys()<={'p','d','f'},'Invalid angular basis')
        for shell in ang.values():
            check(type(shell) is list and len(shell)<=10 and all(finite(a) and 1<=a<=1000 for a in shell)
                  and all(a<b for a,b in zip(shell,shell[1:])), 'Invalid angular exponents')
        check(len(ex)+sum(n*len(ang.get(l,[])) for l,n in zip('pdf',(3,5,7)))<=28,
              'Nuclear basis too large')
    check(finite(p['toleranceHa']) and 1e-11<=p['toleranceHa']<=1e-5,'Invalid SCF tolerance')
    return dict(bands={k:model[k] for k in ('cell','atoms','xc','basis','pseudo','precision','integration')},
                sites=ids,exponents=ex,symmetry=p.get('symmetry','time-reversal'),toleranceHa=p['toleranceHa'],angular=ang,epc=epc,
                epcGrid=grid if epc!='none' else None,epcParameters=[p['epcResponse'],p['epcMassDamping']] if epc=='aether-epc-x' else None)


def kpoint(q,mesh):
    check(len(q)==3 and all(finite(v) and abs(v)<=1 and abs(v*n-round(v*n))<1e-7
                            for v,n in zip(q,mesh)), 'Off-grid band point')
    return tuple(round((round(v*n)%n)/n,10) for v,n in zip(q,mesh))


def width(site, atom, ex):
    c=site['coefficients']
    check(site['atom']==atom and len(c)==len(ex) and all(map(finite,c)),'Invalid quantum site')
    norm = moment = 0.
    for a,x in zip(ex,c):
        for b,y in zip(ex,c):
            term=x*y*(2*math.sqrt(a*b)/(a+b))**1.5
            norm+=term
            moment+=term*1.5/(a+b)
    check(abs(norm-1)<1e-8 and abs(site['normalization']-1)<1e-8 and moment>0,
          'Nuclear normalization failed')
    rms=math.sqrt(moment)*bands['BOHR_A']
    check(abs(rms-site['rmsA'])<1e-8,'Nuclear RMS mismatch')
    return site['rmsA']


# Real spherical harmonics in PySCF AO order. Each polynomial is renormalized
# independently below. A monomial's string gives the Cartesian factors.
HARMONICS = {
    's':{'':{'':1}},
    'p':{q:{q:1} for q in 'xyz'},
    'd':{'xy':{'xy':1},'yz':{'yz':1},'z^2':{'zz':2,'xx':-1,'yy':-1},'xz':{'xz':1},
         'x2-y2':{'xx':1,'yy':-1}},
    'f':{'-3':{'xxy':3,'yyy':-1},'-2':{'xyz':1},'-1':{'yzz':4,'xxy':-1,'yyy':-1},
         '+0':{'zzz':2,'xxz':-3,'yyz':-3},'+1':{'xzz':4,'xxx':-1,'xyy':-1},
         '+2':{'xxz':1,'yyz':-1},'+3':{'xxx':1,'xyy':-3}}
}
MOMENTS = ('','x','y','z','xx','xy','xz','yy','yz','zz')


@lru_cache(maxsize=32)
def angular_integrals(shells):
    # Independent Cartesian Gaussian moments, without PySCF, NumPy or SciPy.
    @lru_cache(maxsize=None)
    def integral(alpha,term):
        x=(math.pi/alpha)**1.5
        for q in 'xyz':
            n=term.count(q)
            if n%2: return 0.
            for m in range(1,n,2): x*=m/(2*alpha)
        return x

    def pair(a,b,moment=''):
        return math.fsum(u*v*integral(a[0]+b[0],x+y+moment)
                         for x,u in a[1].items() for y,v in b[1].items())

    orbitals=[]
    labels=[]
    for l,(symbol,group) in enumerate(HARMONICS.items()):
        for j,exponent in enumerate(shells[l],l+1):
            for name,poly in group.items():
                orbitals.append((exponent,poly))
                labels.append(str(j)+symbol+name)
    norms=[math.sqrt(pair(a,a)) for a in orbitals]
    packed=[(i,j,tuple(pair(a,orbitals[j],moment)*(1 if i==j else 2)/(norms[i]*norms[j])
                       for moment in MOMENTS))
            for i,a in enumerate(orbitals) for j in range(i+1)]
    return labels,packed


def angular_basis(p):
    return angular_integrals((tuple(p['exponents']),*(tuple(p['angular'].get(l,())) for l in 'pdf')))


def angular_width(site,atom,p):
    labels,packed=angular_basis(p)
    c=site['coefficients']
    check(site['atom']==atom and len(c)==len(labels) and all(map(finite,c)),'Invalid quantum site')
    m={key:math.fsum(c[i]*c[j]*v[k] for i,j,v in packed)
       for k,key in enumerate(MOMENTS)}
    norm=m['']
    check(abs(norm-1)<1e-8 and abs(site['normalization']-norm)<1e-8,'Nuclear normalization failed')
    mu=site['meanOffsetA']
    cov=site['covarianceA2']
    check(len(mu)==3 and len(cov)==3 and all(len(row)==3 for row in cov),'Invalid nuclear moments')
    for i,x in enumerate('xyz'):
        check(abs(mu[i]-m[x]*bands['BOHR_A']/norm)<1e-8,'Invalid nuclear offset')
        for j,y in enumerate('xyz'):
            second=m[min(x+y,y+x)]*bands['BOHR_A']**2/norm
            check(abs(second-mu[i]*mu[j]-cov[i][j])<1e-8,'Invalid nuclear covariance')
    corner=math.fsum(m[x+x] for x in 'xyz')*bands['BOHR_A']**2/norm
    centered=corner-math.fsum(x*x for x in mu)
    check(centered>0 and abs(math.sqrt(centered)-site['rmsA'])<1e-8 and
          abs(math.sqrt(corner)-site['rmsFromCenterA'])<1e-8,'Nuclear RMS mismatch')
    for symbol in HARMONICS:
        population=math.fsum(c[i]*c[j]*v[0] for i,j,v in packed if symbol in labels[i])/norm
        check(abs(population-site['angularPopulation'][symbol])<1e-8,'Invalid angular population')
    return site['rmsA']


def state(result,p,mesh,name):
    trace=result['trace']
    check(2<=len(trace)<=p['maxCycles'] and trace[-1]['cycle']==len(trace)
          and 0<=trace[-1]['residualHa']<10*p['toleranceHa']
          and abs(trace[-1]['energyHa']-trace[-2]['energyHa'])<p['toleranceHa']
          and abs(trace[-1]['energyHa']-result['energyHa'])<1e-10,'Failed final SCF checks')
    ne=round(result['electrons'])
    check(0<ne<=142 and ne%2==0 and abs(ne-result['electrons'])<.002,'Invalid electron count')
    idx=ne//2
    pts=result['points']
    check(len(pts)==mesh_key(mesh) and len({kpoint(x['k'],mesh) for x in pts})==len(pts),
          'Incomplete or duplicate k mesh')
    n=len(pts[0]['energiesEV'])
    check(idx<n<=72 and all(len(q['energiesEV'])==n and all(map(finite,q['energiesEV']))
          and q['energiesEV']==sorted(q['energiesEV']) for q in pts),'Invalid band spectrum')
    calc = bands['explain'](pts, idx)
    check(not calc['metallic'] and result['metallic'] is False
          and calc['indirect']==result['indirect'],'Inconsistent gap type')
    for key in ('vbmEV','cbmEV','gapEV','directGapEV','signedGapEV'):
        check(abs(calc[key]-result[key])<1e-8, 'Inconsistent '+key)
    out = dict(gapEV=result['gapEV'], directGapEV=result['directGapEV'],indirect=result['indirect'],
               energyHa=result['energyHa'],cycles=len(trace),electrons=ne,bandCount=n)
    for side,band in [('vbm',idx-1),('cbm',idx)]:
        tied=sorted(kpoint(x['k'],mesh) for x in pts
                    if abs(x['energiesEV'][band]-calc[side+'EV'])<=EDGE_TIE_EV)
        representative=kpoint(result[side+'K'],mesh)
        check(representative in tied,'Reported extremum absent from sampled band')
        out[side+'K']=list(representative)
        out[side+'Set']=[list(v) for v in tied]
    ids = [] if name=='clamped' else p['sites']
    check(len(result['sites'])==len(ids),'Quantum-site count mismatch')
    if p.get('angular') is not None and ids:
        out['rmsA']=[angular_width(site,i,p) for site,i in zip(result['sites'],ids)]
        for key in ('meanOffsetA','covarianceA2','angularPopulation','rmsFromCenterA'):
            out[key]=[site[key] for site in result['sites']]
    else:
        out['rmsA']=[width(site,i,p['exponents']) for site,i in zip(result['sites'],ids)]
    if p.get('epc','none')!='none' and ids:
        check(0<=result['nuclearResidualHa']<=3e-7 and finite(result['epcEnergyHa']),
              'Invalid EPC stationarity or energy')
        out.update(nuclearResidualHa=result['nuclearResidualHa'],epcEnergyHa=result['epcEnergyHa'])
    else:
        check(result.get('epcEnergyHa',0)==0,'Unexpected EPC contribution')
    if p.get('gradient',False):
        g=result['gradientHaBohr']
        check(result['gradientType']=='analytic' and len(g)==len(p['bands']['atoms']) and
              all(len(v)==3 and all(map(finite,v)) for v in g),'Invalid gradient')
        err=max(abs(math.fsum(col)) for col in zip(*g))
        check(abs(err-result['translationResidualHaBohr'])<1e-10,'Invalid gradient residual')
        out.update(translationResidualHaBohr=err,gradientHaBohr=g)
    return out


def summarize(r):
    check(r['format']=='aether.periodic-neo.v1' and r['kind']=='periodicNEO' and r['converged'] is True,
          'Supply a converged periodic NEO result')
    check('geometry' not in r,'Mesh comparisons require fixed geometry')
    digest(r)  # Reject non-finite quantities, including in otherwise unused fields.
    p, mesh=r['settings'],r['mesh']
    key=physical(p)
    if p.get('fftMesh') is not None:
        check(p['fftMesh']==r['fftMesh'],'Resolved FFT mesh differs from request')
    if key['angular'] is not None:
        check(r['labels']==angular_basis(p)[0],'Nuclear AO label mismatch')
    if key['epc']!='none':
        check(0<=r['epcNormError']<=5e-6,'EPC quadrature did not pass normalization')
    mode=p.get('aoMode','direct')
    evaluation=r.get('aoEvaluation','direct')
    check(evaluation in ('direct','reciprocal') and mode in (evaluation,'auto'),'AO evaluation mismatch')
    size=mesh_key(mesh)
    check(mesh==p['bands'].get('mesh',[2,2,2]),'Mesh mismatch')
    expected=(size+math.prod(1+int(v%2==0) for v in mesh))//2
    if key['symmetry']=='rocksalt':
        import numpy as np
        b=key['bands']
        check(len(set(mesh))==1 and len(set(r['fftMesh']))==1 and not key['angular'] and not p.get('gradient'),
              'Invalid cubic study')
        group=runpy.run_path(str(SOLVER.with_name('cubic_grid.py')))['group'](
            np.asarray(b['cell']),np.asarray([[a[t] for t in 'xyz'] for a in b['atoms']]))
        # Count fixed points, independently of the orbit construction.
        coords=np.indices(mesh).reshape(3,-1).T
        expected=sum(int(np.all((coords@m.T-coords)%mesh[0]==0,axis=1).sum()) for m in group)//len(group)
    else:check(size<=216 and max(mesh)<=12,'Invalid time reversal mesh')
    check(r['inequivalentK']==expected and len(r['fftMesh'])==3 and
          all(type(v) is int and v>0 for v in r['fftMesh']) and 0<=r['gridOverlapError']<5e-4,
          'Check time-reversal weights or quadrature')
    values = {k:state(r[k],p,mesh,k) for k in STATES}
    for k in ('H','D'):
        check(abs((values[k]['gapEV']-values['clamped']['gapEV'])*1000-r[k]['gapChangeMeV'])<1e-6,
              'Invalid mass-dependent gap change')
    delta=1000*(values['D']['gapEV']-values['H']['gapEV'])
    check(abs(r['deltaGapMeV']-delta)<1e-6,'Invalid D minus H shift')
    counts={(x['electrons'],x['bandCount']) for x in values.values()}
    check(len(counts)==1,'Band or electron count differs between masses')
    key.update(model=r['model'],engine=r['engine'],fftMesh=r['fftMesh'],
               bandCount=values['H']['bandCount'],electrons=values['H']['electrons'])
    resources={k:p[k] for k in ('cores','memoryMB','maxCycles','maxSeconds')}
    resources.update(aoMode=mode,aoEvaluation=evaluation,device=p.get('device','cpu'),
                     gradient=p.get('gradient',False))
    if 'acceleration' in r:resources['acceleration']=r['acceleration']
    return key, dict(mesh=mesh,fullK=size,inequivalentK=expected,deltaGapMeV=delta,
                     resources=resources,epcNormError=r.get('epcNormError'),
                     inputSHA256=digest(p),resultSHA256=digest(r),elapsedSeconds=r['elapsedSeconds'],
                     **values)


def differences(a,b,thresholds):
    gaps={k:1000*(b[k]['gapEV']-a[k]['gapEV']) for k in STATES}
    widths={k:[j-i for i,j in zip(a[k]['rmsA'],b[k]['rmsA'])] for k in ('H','D')}
    changed,disjoint,representatives=[],[],[]
    for k in STATES:
        for edge in ('vbm','cbm'):
            x,y=a[k][edge+'Set'],b[k][edge+'Set']
            label=k+'.'+edge
            if a[k][edge+'K']!=b[k][edge+'K']:
                representatives.append(label)
            if x!=y:
                changed.append(label)
                if not any(item in x for item in y):
                    disjoint.append(label)
    shift=b['deltaGapMeV']-a['deltaGapMeV']
    flip=a['deltaGapMeV']*b['deltaGapMeV']<0
    reasons=[]
    if flip: reasons.append('Sign reversal')
    if abs(shift)>thresholds['shiftMeV']: reasons.append('Isotope shift changed')
    if abs(b['deltaGapMeV'])<=thresholds['shiftMeV']: reasons.append('Effect at or below tolerance')
    for k,value in gaps.items():
        if abs(value)>thresholds['gapMeV']: reasons.append(k+' gap changed')
    if any(abs(v)>thresholds['widthA'] for shifts in widths.values() for v in shifts):
        reasons.append('Nuclear RMS changed')
    # A translated or reoriented state can have an unchanged scalar width.
    # Compare each center and the covariance in units of length.
    offsets,shapes={},{}
    if 'meanOffsetA' in a['H']:
        for k in ('H','D'):
            x,y=a[k],b[k]
            offsets[k]=[math.dist(u,v) for u,v in zip(x['meanOffsetA'],y['meanOffsetA'])]
            shapes[k]=[math.sqrt(sum(math.dist(p,q)**2 for p,q in zip(u,v)))/(r+s)
                        for u,v,r,s in zip(x['covarianceA2'],y['covarianceA2'],x['rmsA'],y['rmsA'])]
        if any(max(v)>thresholds['widthA'] for v in offsets.values()): reasons.append('Nuclear center changed')
        if any(max(v)>thresholds['widthA'] for v in shapes.values()): reasons.append('Nuclear shape changed')
    if disjoint: reasons.append('No shared edge location')
    if any(a[k]['indirect']!=b[k]['indirect'] for k in STATES): reasons.append('Gap type changed')
    return dict(previousMesh=a['mesh'],mesh=b['mesh'],gapChangesMeV=gaps,shiftChangeMeV=shift,
                centerChangesA=offsets,covarianceChangesScaledA=shapes,
                rmsChangesA=widths,signReversal=flip,changedRepresentatives=representatives,
                changedEdgeSets=changed,disjointEdges=disjoint,withinTolerance=not reasons,reasons=reasons)


def compare(records, shift_meV=1., gap_meV=5., width_A=1e-4):
    thresholds=dict(shiftMeV=shift_meV,gapMeV=gap_meV,widthA=width_A)
    check(all(finite(t) and t>0 for t in thresholds.values()),'Use positive finite tolerances')
    ordered([r['mesh'] for r in records])
    rows=[]
    for r in sorted(records,key=lambda item:mesh_key(item['mesh'])):
        key,row=summarize(r)
        if rows:
            check(key==reference,'Incompatible periodic settings, model, band count or FFT grid')
        else:
            reference=key
        rows.append(row)
    steps=[differences(a,b,thresholds) for a,b in zip(rows,rows[1:])]
    reasons=sorted({s for pair in steps[-2:] for s in pair['reasons']})
    if len(steps)<2: reasons.append('Need three distinct meshes')
    return dict(format='aether.periodic-neo-series.v1',conditions=reference,thresholds=thresholds,
                samples=rows,comparisons=steps,signReversals=[p['mesh'] for p in steps if p['signReversal']],
                status='unresolved' if reasons else 'last two refinements within tolerance',reasons=reasons,
                limits='Mesh sensitivity only. Check orbital bases, pseudopotentials, FFT grid and nuclear model independently.')


def store_new(path,payload):
    # Publish a complete new file atomically, never overwriting an existing entry.
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
        temp=Path(f.name)
        try:
            f.write(payload)
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            f.close()
            temp.unlink(missing_ok=True)
            raise
    try:
        if os.name=='nt':
            os.rename(temp,path)  # Atomic no-overwrite rename, also supported on OneDrive.
        else:
            os.link(temp,path)
    finally:
        temp.unlink(missing_ok=True)


def series(job,meshes,folder,max_new=None,*,driver=None,runtime=None):
    check(job.get('optimization') is None,'Mesh comparisons require fixed geometry')
    if driver is None: driver=runpy.run_path(str(SOLVER))
    if runtime is None: runtime=fingerprint()
    requested=ordered(meshes)
    check(max_new is None or type(max_new) is int and max_new>=0,'Use nonnegative max-new')
    # Validate all inputs before beginning a calculation.
    jobs=[driver['validate']({**job,'bands':{**job['bands'],'mesh':m}})[0] for m in requested]
    for spec in jobs: physical(spec)
    folder.mkdir(parents=True,exist_ok=True)
    records,remaining=[],[]
    used=0
    for p in jobs:
        sig=dict(inputSHA256=digest(p),runtime=runtime)
        path=folder/(digest(sig)+'.json')
        if path.exists():
            entry,_=read(path)
            check(entry['fingerprint']==sig and digest(entry['result'])==entry['resultSHA256'],
                  'Invalid checkpoint. Inspect the cache or select a fresh directory.')
            r=entry['result']
        elif max_new is not None and used>=max_new:
            remaining.append(p['bands']['mesh'])
            continue
        else:
            with contextlib.redirect_stdout(sys.stderr):
                r=driver['calculate'](p)
            check(digest(r['settings'])==sig['inputSHA256'],'Solver changed requested inputs')
            summarize(r)
            store_new(path,encoded(dict(fingerprint=sig,result=r,resultSHA256=digest(r))))
            used+=1
        check(digest(r['settings'])==sig['inputSHA256'],'Checkpoint settings differ')
        summarize(r)
        records.append(r)
    check(records,'No completed meshes. Increase --max-new or inspect the checkpoint fingerprint.')
    return records,dict(mode='local',runtime=runtime,requested=requested,remaining=remaining,new=used,
                        reused=len(records)-used)


def csv_text(out):
    import io
    buf=io.StringIO(newline='')
    writer=csv.writer(buf,lineterminator='\n')
    names=out['conditions']['sites']
    fields=['mesh','fullK','inequivalentK','clamped_eV','H_eV','D_eV','D_minus_H_meV']
    fields += [f'{k}{i}_rms_A' for k in ('H','D') for i in names]
    fields += [f'{k}_{e}_fractional' for k in STATES for e in ('vbm','cbm')]
    fields += [f'{k}_change_meV' for k in STATES]
    fields += ['shift_change_meV','sign_reversal','changed_edge_sets','disjoint_edges','pair_status',
               'series_status','input_SHA256','result_SHA256']
    writer.writerow(fields)
    for i,r in enumerate(out['samples']):
        row=['x'.join(map(str,r['mesh'])),r['fullK'],r['inequivalentK']]
        row.extend(r[k]['gapEV'] for k in STATES)
        row.append(r['deltaGapMeV'])
        row.extend(v for k in ('H','D') for v in r[k]['rmsA'])
        row.extend(encoded(r[k][e+'K']).decode() for k in STATES for e in ('vbm','cbm'))
        if i:
            pair=out['comparisons'][i-1]
            row.extend(pair['gapChangesMeV'][k] for k in STATES)
            row.extend([pair['shiftChangeMeV'],pair['signReversal'],'|'.join(pair['changedEdgeSets']),
                        '|'.join(pair['disjointEdges']),'pass' if pair['withinTolerance'] else 'unresolved'])
        else:
            row.extend(['']*8)
        row.extend([out['status'],r['inputSHA256'],r['resultSHA256']])
        writer.writerow(row)
    return buf.getvalue()


def parse_mesh(token):
    parts=[int(s) for s in token.split('x')]
    return parts*3 if len(parts)==1 else parts


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results',type=Path,nargs='*')
    parser.add_argument('--execute',type=Path,metavar='INPUT')
    parser.add_argument('--meshes',nargs='+',type=parse_mesh,metavar='N|NxMxL')
    parser.add_argument('--cache',type=Path)
    parser.add_argument('--max-new',type=int)
    parser.add_argument('--shift-meV',type=float,default=1.)
    parser.add_argument('--gap-meV',type=float,default=5.)
    parser.add_argument('--width-A',type=float,default=1e-4)
    parser.add_argument('--csv',type=Path)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    check(all(finite(t) and t>0 for t in (args.shift_meV,args.gap_meV,args.width_A)),
          'Use positive finite tolerances')
    paths=[p.resolve() for p in (args.json,args.csv) if p]
    check(len(paths)==len(set(paths)) and all(not p.exists() for p in paths),
          'Use distinct new output files')
    if args.execute:
        check(not args.results and args.meshes and args.cache,'Run with --execute INPUT --meshes ... --cache DIR')
        for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
            os.environ[key]='1'
        job,sha=read(args.execute)
        data,info=series(job,args.meshes,args.cache,args.max_new)
        info['sourceSHA256']=sha
    else:
        check(args.results and args.max_new is None and not args.meshes and not args.cache,
              'Provide result files or request explicit execution')
        data,sha=zip(*(read(p) for p in args.results))
        info=dict(mode='audit',sourceSHA256=list(sha),solverCode='not attested by imported outputs',
                  analysisSHA256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    out=compare(data,args.shift_meV,args.gap_meV,args.width_A)
    out['provenance']=info
    if info.get('remaining'):
        out['status']='incomplete'
        out['reasons'].append('Requested meshes pending')
    text=json.dumps(out,indent=2,allow_nan=False)
    if args.csv: store_new(args.csv,csv_text(out).encode())
    if args.json: store_new(args.json,(text+'\n').encode())
    else: print(text)


if __name__=='__main__':
    try:
        main()
    except (ValueError,TypeError,KeyError,IndexError,OSError,TimeoutError) as error:
        print(str(error),file=sys.stderr)
        sys.exit(1)
