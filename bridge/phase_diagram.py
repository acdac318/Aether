"""Closed-system composition hulls and ideal electrode profiles from supplied energies."""
import json
import re
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, QhullError

FARADAY=96485.33212331002  # C/mol
EPS=1e-8


def check(ok,message):
    if not ok: raise ValueError(message)


def number(x,minimum=-1.e9,maximum=1.e9):
    return type(x) in (float,int) and minimum<=x<=maximum


def species(comp):
    return type(comp) is dict and 1<=len(comp)<=8 and all(
        type(k) is str and re.fullmatch('[A-Z][a-z]?',k) and number(v,1e-5,1e5)
        for k,v in comp.items())


class Hull:
    def __init__(self,phases):
        check(type(phases) is list and 2<=len(phases)<=400,'Supply 2–400 phases')
        names=[]
        for p in phases:
            check(type(p) is dict and set(p)=={'name','composition','energyEV'},
                  'Use name, composition and energyEV for each formula unit')
            name=p['name']
            check(type(name) is str and 0<len(name)<=90 and name.strip()==name
                  and name.isprintable() and name not in names,'Use distinct nonempty phase names')
            check(species(p['composition']) and number(p['energyEV']),'Check stoichiometry and energyEV')
            names.append(name)
        self.names=names
        self.elements=sorted(set().union(*(p['composition'] for p in phases)))
        check(2<=len(self.elements)<=8,'Require 2–8 elements')
        a=np.array([self.vector(p['composition']) for p in phases])
        self.count=a.sum(axis=1)
        self.fractions=a/self.count[:,None]
        e=np.array([p['energyEV'] for p in phases])/self.count
        refs=[]
        for k,s in enumerate(self.elements):
            pure=np.flatnonzero(self.fractions[:,k]==1)
            check(len(pure)>0,'Missing elemental reference for '+s)
            refs.append(pure[np.argmin(e[pure])])
        self.refs={s:dict(phase=names[i],energyEVPerAtom=float(e[i])) for s,i in zip(self.elements,refs)}
        self.formation=e-self.fractions@e[refs]
        self.formation[refs]=0.

    def vector(self,composition):
        return np.array([composition.get(k,0) for k in self.elements],float)

    def minimize(self,target):
        """Non-negative amounts in atoms. Pure references span every composition."""
        r=linprog(self.formation,A_eq=self.fractions.T,b_eq=target,bounds=(0,None),method='highs',
                  options={'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10})
        check(r.success,'Phase minimization failed. Inspect compositions and scaling.')
        mu=r.eqlin.marginals
        check(max(abs(r.x@self.fractions-target))<1e-7 and
              min(self.formation-self.fractions@mu)>-1e-7 and
              abs(r.fun-target@mu)<1e-7*max(1,target.sum()),'Phase balance or dual check failed')
        mixture=[dict(name=self.names[i],atomFraction=float(r.x[i]/target.sum()),
                      formulaUnits=float(r.x[i]/self.count[i]))
                 for i in np.flatnonzero(r.x>1e-10)]
        return float(r.fun),mu,mixture

    def phase_rows(self):
        rows=[]
        for name,f,e in zip(self.names,self.fractions,self.formation):
            floor,_,mix=self.minimize(f)
            check(floor<=e+EPS,'Invalid hull minimum')
            excess=max(0.,float(e-floor))
            rows.append(dict(name=name,fractions=f.tolist(),formationEVPerAtom=float(e),
                             hullEVPerAtom=floor,aboveHullMeVPerAtom=1000*excess,
                             onHull=excess<=EPS,decomposition=mix))
        return rows

    def facets(self):
        # Deduplicate identical energies at identical compositions. Qhull can
        # triangulate a coplanar face in several ways. LP remains authoritative.
        n=len(self.elements)
        if n>3:return []
        pts=np.column_stack([self.fractions[:,1:],self.formation])
        if min(self.formation)>=-EPS:
            return [[self.refs[k]['phase'] for k in self.elements]]
        points,indices=np.unique(pts,axis=0,return_index=True)
        try:
            hull=ConvexHull(points)
        except QhullError:return []
        return [sorted(self.names[indices[j]] for j in facet)
                for facet,plane in zip(hull.simplices,hull.equations) if plane[-2]<-1e-12]


def battery_profile(hull,p):
    allowed={'ion','host','valence','maxX','hostMassGmol','ionMassGmol'}
    check(type(p) is dict and not set(p)-allowed and allowed-{'ionMassGmol'}<=p.keys(),
          'Supply ion, host, valence, maxX and hostMassGmol')
    ion=p['ion']
    host=p['host']
    check(type(ion) is str and ion in hull.elements and species(host) and
          not set(host)-set(hull.elements) and ion not in host,'Host must exclude the inserted ion')
    z,mass,limit=p['valence'],p['hostMassGmol'],p['maxX']
    check(type(z) is int and 1<=z<=8 and number(mass,.1,1e8) and number(limit,1e-5,1e4),
          'Check valence, host mass and insertion range')
    if 'ionMassGmol' in p:check(number(p['ionMassGmol'],.1,500),'Check ion mass')
    v=hull.vector(host)
    k=hull.elements.index(ion)
    def point(x):
        target=v.copy()
        target[k]=x
        e,mu,mix=hull.minimize(target)
        return dict(x=float(x),formationEVPerHost=e,supportSlope=float(mu[k]),mixture=mix)
    left,right=point(0.),point(limit)
    # The LP dual gives supporting straight lines along the composition path.
    # Their intersection either locates a kink or reveals another stable
    # mixture. No x mesh or assumption of single-phase insertion is required.
    todo=[(left,right)]
    vertices=[left]
    calls=2
    tol=1e-8
    while todo:
        a,b=todo.pop()
        x,y=a['x'],b['x']
        lo,hi=a['supportSlope'],b['supportSlope']
        de=b['formationEVPerHost']-a['formationEVPerHost']
        if min(de-lo*(y-x),hi*(y-x)-de)<=tol:
            vertices.append(b)
            continue
        check(hi>lo and calls<1200,'Could not certify voltage intervals')
        t=x+(hi*(y-x)-de)/(hi-lo)
        check(x<t<y,'Unresolved narrow voltage interval')
        m=point(t)
        calls+=1
        if m['formationEVPerHost']-a['formationEVPerHost']-lo*(t-x)<=tol:
            vertices.extend([m,b])
        else:
            todo.extend([(m,b),(a,m)])
    # LP endpoint degeneracy can put extra knots on a straight segment.
    knots=[]
    def slope(a,b):
        return (b['formationEVPerHost']-a['formationEVPerHost'])/(b['x']-a['x'])
    for b in vertices:
        while len(knots)>1 and abs(slope(knots[-2],knots[-1])-slope(knots[-1],b))<=tol:knots.pop()
        knots.append(b)
    factor=FARADAY*z/(3.6*mass)
    steps=[]
    usable=energy=0.
    for a,b in zip(knots,knots[1:]):
        voltage=-slope(a,b)/z
        check(voltage>=-tol and (not steps or voltage<=steps[-1]['voltageV']+tol),
              'Nonphysical hull slope. Check normalization.')
        dx=b['x']-a['x']
        positive=voltage>tol
        if positive:
            usable+=dx
            energy+=dx*voltage
        steps.append(dict(fromX=a['x'],toX=b['x'],voltageV=max(0.,voltage),
                          capacityMAhG=factor*dx if positive else 0.,positiveVoltage=positive))
    result=dict(ion=ion,host=host,valence=z,hostMassGmol=mass,knots=knots,steps=steps,
                capacityBasis='initial ion-free host',capacityMAhG=usable*factor,
                averageVoltageV=energy/usable if usable else None,idealEnergyWhKg=energy*factor,
                positiveVoltageX=usable,reference=hull.refs[ion],lpCalls=calls)
    if 'ionMassGmol' in p:
        result['loadedCapacityMAhG']=usable*factor*mass/(mass+usable*p['ionMassGmol'])
    return result


def calculate(q):
    start=time.perf_counter()
    check(type(q) is dict and q.get('kind')=='phaseDiagram' and not set(q)-{'kind','phases','battery','synthetic'},
          'Expected phaseDiagram with phases and optional battery')
    check(type(q.get('synthetic',False)) is bool,'Expected a boolean synthetic flag')
    hull=Hull(q.get('phases'))
    rows=hull.phase_rows()
    facets=hull.facets()
    names=[r['name'] for r in rows if r['onHull']]
    warnings=['Only supplied phases compete. Use consistent energy references, methods and thermodynamic conditions.',
              'Degenerate decompositions can have multiple solutions. Coplanar facets may be triangulated.']
    if q.get('synthetic'):warnings.insert(0,'Synthetic teaching energies. Do not interpret as material predictions.')
    out={}
    if len(hull.elements)==3:
        # A, B and C in sorted element order occupy the left, right and
        # upper corners of a unit equilateral triangle, respectively.
        out['ternaryXY']=[dict(name=r['name'],x=r['fractions'][1]+.5*r['fractions'][2],
                               y=(3**.5/2)*r['fractions'][2]) for r in rows]
    if len(hull.elements)<=3 and not facets:
        warnings.append('Facet triangulation failed. Inspect phase balances from the linear programs.')
    summary=f'{len(names)} / {len(rows)} on hull'
    if 'battery' in q:
        b=battery_profile(hull,q['battery'])
        out['battery']=b
        steps=b['steps']
        chart=dict(xLabel='Ions per host',yLabel='Voltage vs '+b['ion']+' (V)',
                   x=[t[k] for t in steps for k in ('fromX','toX')],
                   series=[dict(label='Equilibrium',values=[t['voltageV'] for t in steps for _ in range(2)])])
        summary+=f" · {b['capacityMAhG']:.2f} mAh/g host"
        warnings.append('Equilibrium incl. conversion reactions. Zero-voltage uptake excluded. No kinetic, hysteresis or full-cell prediction.')
        if len(b['knots'][0]['mixture'])>1:warnings.append('The starting composition decomposes into multiple phases.')
    elif len(hull.elements)==2:
        order=sorted(rows,key=lambda s:s['fractions'][1])
        chart=dict(xLabel='Atomic fraction '+hull.elements[1],yLabel='Formation energy (eV/atom)',
                   x=[s['fractions'][1] for s in order],
                   series=[dict(label=label,values=[r[k] for r in order])
                           for k,label in [('formationEVPerAtom','Inputs'),('hullEVPerAtom','Hull')]])
    else:
        chart=dict(xLabel='Input phase',yLabel='Above hull (meV/atom)',x=list(range(1,len(rows)+1)),
                   series=[dict(label='Excess',values=[r['aboveHullMeVPerAtom'] for r in rows])])
    table=dict(columns=['Phase','Formation (eV/atom)','Above (meV/atom)','On hull','Products by atomic fraction'],
               rows=[[r['name'],r['formationEVPerAtom'],r['aboveHullMeVPerAtom'],'yes' if r['onHull'] else 'no',
                     ' + '.join(f"{p['atomFraction']:.5g} {p['name']}" for p in r['decomposition'])] for r in rows])
    return dict(kind='phaseDiagram',format='aether.phase-diagram.v1',settings=q,
                summary=('Synthetic · ' if q.get('synthetic') else '')+summary,
                engine='Aether · composition hull / HiGHS',converged=True,elements=hull.elements,
                references=hull.refs,phases=rows,onHull=names,lowerFacets=facets,
                warnings=warnings,chart=chart,table=table,elapsedSeconds=time.perf_counter()-start,**out)


if __name__=='__main__':
    try:print(json.dumps(calculate(json.loads(sys.stdin.buffer.read(2000000).decode('utf-8-sig'))),allow_nan=False))
    except (ValueError,TypeError) as e:
        print(str(e),file=sys.stderr)
        sys.exit(1)
