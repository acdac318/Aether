"""Fixed-geometry ground-channel PCET from four independently prepared NEO-HF records."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.constants import elementary_charge, hbar, k

# Monomial order exported by multicomponent._density_basis.
POWERS = ((0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,0,0),(0,2,0),(0,0,2),(1,1,0),(1,0,1),(0,1,1))


def check(test,message):
    if not test:
        raise ValueError(message)


def numeric(x,low,high):
    check(type(x) in (int,float) and low<=x<=high, f'Expected number in [{low}, {high}]')
    return float(x)


def _orbital(site):
    basis = site['densityBasis']
    a = np.asarray(basis['exponents'],dtype=float)
    d = np.asarray(site['densityAO'],dtype=float)
    p = np.asarray(basis['coefficients'],dtype=float)
    r = np.asarray(basis['originBohr'],dtype=float)
    check(a.ndim==1 and 1<=len(a)<=64 and np.all((a>0)&(a<1e6)) and
          p.shape==(len(a),10) and d.shape==(len(a),len(a)) and r.shape==(3,) and
          np.isfinite(r).all() and np.isfinite(p).all() and np.isfinite(d).all(),
          'Malformed nuclear AO expansion')
    # Recover a real, pure, one-particle orbital up to an immaterial global sign.
    i = np.argmax(np.diag(d))
    check(d[i,i]>0, 'Invalid nuclear occupation')
    c = d[i]/math.sqrt(d[i,i])
    check(np.allclose(np.outer(c,c),d,rtol=1e-8,atol=1e-11),
          'A single pure NEO-HF nuclear orbital is required')
    return a,r,p*c[:,None]


def _integral(left,right):
    """Signed log overlap. Gaussian product theorem and exact moments through degree four."""
    a,A,C = left
    b,B,D = right
    a,b = a[:,None],b[None,:]
    t = a+b
    delta = B-A
    logpref = 1.5*np.log(math.pi/t)-a*b/t*(delta@delta)
    pieces = []
    for x in delta:
        # About the Gaussian product centre u, variance 1/(2t).
        u,v,w = b*x/t,-a*x/t,.5/t
        pieces.append(((1,v,v*v+w),
                       (u,u*v+w,u*v*v+(u+2*v)*w),
                       (u*u+w,u*u*v+(v+2*u)*w,u*u*v*v+(u*u+4*u*v+v*v)*w+3*w*w)))
    polynomial = np.zeros_like(t)
    for j,f in enumerate(POWERS):
        for l,g in enumerate(POWERS):
            term = C[:,j,None]*D[None,:,l]
            for m,i,h in zip(pieces,f,g):
                term *= m[i][h]
            polynomial += term
    valid = polynomial!=0
    check(valid.any(),'Zero overlap. Cannot resolve the PCET channel.')
    shift = np.max(logpref[valid])
    terms = polynomial[valid]*np.exp(logpref[valid]-shift)
    value = math.fsum(terms)
    check(abs(value)>1e-12*math.fsum(abs(terms)), 'Ill-conditioned nuclear overlap')
    return math.copysign(1,value),float(shift+math.log(abs(value)))


def _overlap_log_squared(donor,acceptor):
    l,r = _orbital(donor),_orbital(acceptor)
    logs = []
    for orbital in (l,r):
        sign,norm = _integral(orbital,orbital)
        check(sign>0 and abs(norm)<1e-6,'Unnormalized nuclear orbital')
        logs.append(norm)
    value = 2*_integral(l,r)[1]-sum(logs)
    check(math.isfinite(value) and value<=1e-8,'Invalid overlap probability')
    return min(0.,value)


def overlap_squared(donor,acceptor):
    """Pass the single nuclei[0] record from each NEO-HF result."""
    return math.exp(_overlap_log_squared(donor,acceptor))


def _site(record,isotope):
    check(record['kind']==record['method']=='NEO-HF' and record['converged'] is True
          and record['multiplicity']==1 and len(record['nuclei'])==1,
          'One quantum H or D per converged closed-shell NEO-HF result is required')
    q = record['nuclei'][0]
    atoms = record['atoms']
    i = q['atom']-1
    check(q['isotope']==isotope and 0<=i<len(atoms) and atoms[i]['el']=='H' and len(atoms)>=2,
          'Quantum site or isotope mismatch')
    xyz = np.array([[a[key] for key in 'xyz'] for a in atoms],dtype=float)
    centre = np.array(q['centroidA'],dtype=float)
    basis = q['densityBasis']
    ang = numeric(basis['bohrA'],.52917,.52918)
    check(np.isfinite(xyz).all() and centre.shape==(3,) and np.isfinite(centre).all()
          and np.allclose(np.array(basis['originBohr'])*ang,xyz[i],atol=1e-6,rtol=0),
          'Check geometry and nuclear AO origin')
    signature = (i,[a['el'] for a in atoms],record['charge'],record['basis'],record['nuclearBasis'])
    return q,centre,signature,np.delete(xyz,i,axis=0)


def _exp(x):
    return math.exp(x) if -744<x<709 else None


def calculate(spec):
    """Classical solvent, weak coupling. deltaGEV means the isotope-specific 0→0 gap."""
    check(set(spec)<=set(('H','D','couplingEV','lambdaEV','temperature','diabaticEvidence')),
          'Unexpected ground-channel parameter')
    info = spec.get('diabaticEvidence')
    check(isinstance(info,str) and 1<=len(info.strip())<=2000,
          'Document independent diabatic state preparation in diabaticEvidence')
    lam = numeric(spec['lambdaEV'],.001,20)
    V = numeric(spec['couplingEV'],1e-12,1)
    temp = numeric(spec.get('temperature',298.15),10,2000)
    kt = temp*k/elementary_charge
    pref = math.log(2*math.pi*elementary_charge/hbar*V**2/math.sqrt(4*math.pi*lam*kt))
    common = None
    logs = []
    result = dict(format='aether.neo-pcet.ground.v1',temperature=temp,lambdaEV=lam,couplingEV=V,
                  diabaticEvidence=info.strip(),warnings=[
                      'Conditional 0→0 channel only. Unit initial ground population, fixed geometry, weak coupling and classical solvent.',
                      'Separate donor and acceptor electronic character must be verified independently. A basis shift alone is insufficient.',
                      'The supplied isotope-specific deltaGEV includes the ground vibronic contribution. No extra NEO shift is added.'])
    for isotope in ('H','D'):
        pair = spec[isotope]
        check(set(pair)=={'donor','acceptor','deltaGEV'}, 'Provide donor, acceptor and deltaGEV for each isotope')
        dg = numeric(pair['deltaGEV'],-20,20)
        left,lc,ls,lx = _site(pair['donor'],isotope)
        right,rc,rs,rx = _site(pair['acceptor'],isotope)
        if common is None:
            common = ls,lx,rc-lc
        check(ls==rs==common[0] and np.allclose(lx,rx,atol=1e-6,rtol=0)
              and np.allclose(lx,common[1],atol=1e-6,rtol=0),
              'Use identical clamped geometry, atom order, basis and charge in a common frame')
        sep = float(np.linalg.norm(rc-lc))
        check(sep>1e-5,'Identical donor and acceptor centroids. Supply independently localized states.')
        check((rc-lc)@common[2]>0,'Inconsistent H/D transfer directions')
        logS2 = _overlap_log_squared(left,right)
        check(logS2 < -1e-8,'Indistinguishable donor and acceptor orbitals')
        barrier = (lam+dg)**2/(4*lam)
        logk = pref+logS2-barrier/kt
        logs.append(logk)
        result[isotope] = dict(overlapSquared=_exp(logS2),log10OverlapSquared=logS2/math.log(10),
                               centroidSeparationA=sep,activationEV=barrier,deltaG00EV=dg,
                               ratePerSecond=_exp(logk),log10Rate=logk/math.log(10))
    result.update(kie=_exp(logs[0]-logs[1]),log10Kie=(logs[0]-logs[1])/math.log(10))
    if result['kie'] is None or any(result[x]['ratePerSecond'] is None for x in ('H','D')):
        result['warnings'].append('Values outside floating-point range are null. Use logarithms.')
    return result


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('input',nargs='?',type=Path,help='JSON manifest, defaults to stdin')
    args = cli.parse_args()
    try:
        data = json.loads(args.input.read_text(encoding='utf-8-sig')) if args.input else json.load(sys.stdin)
        for label in ('H','D'):
            for role in ('donor','acceptor'):
                source = data[label][role]
                if isinstance(source,str):
                    base = args.input.parent if args.input else Path.cwd()
                    data[label][role] = json.loads((base/source).read_text(encoding='utf-8-sig'))
        print(json.dumps(calculate(data),allow_nan=False,indent=2))
    except (KeyError,TypeError,IndexError,ValueError,OverflowError,OSError) as err:
        cli.error(f'Invalid NEO-PCET input: {err}')
