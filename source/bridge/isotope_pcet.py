"""Aether paired isotope observables and a fixed-distance nonadiabatic PCET model.

Run with JSON stdin or a single input path.  Import calculate(spec) from Python.
The harmonic, fixed-centre NEO and diabatic rate models are kept separate.
"""
import argparse
import contextlib
from functools import lru_cache
from importlib import import_module
import json
import math
import os
from pathlib import Path
import runpy
import sys
import time

# Neutral-atom masses for Born–Oppenheimer nuclear motion (NIST, u).
# The NEO and PCET calculations use bare proton/deuteron masses instead.
ATOMIC_MASSES = {'H': 1.00782503223, 'D': 2.01410177812}
FMT = 'aether.isotope-pcet.v1'


def check(ok, message):
    if not ok:
        raise ValueError(message)


def number(value, low, high, key, integer=False):
    check(type(value) in ((int,) if integer else (int, float)) and low <= value <= high,
          f'Expected {key} in [{low}, {high}]')
    return value


@lru_cache(maxsize=16)
def _probability_logs(count, mass, donor, acceptor, distance):
    """Return log |<n_D|m_A>|² for displaced harmonic wells.

    donor/acceptor are angular frequencies (s⁻¹), mass in kg and distance in m.
    Equal frequencies use the displaced oscillator matrix elements directly.
    For concentric unequal wells expand the Gaussian generating function.
    For displaced unequal wells complete the square in the Gaussian envelope.
    The remaining degree is at most 2*(count-1), so count Hermite nodes suffice.
    """
    import numpy as np
    from scipy.constants import hbar
    from scipy.special import roots_hermite, eval_genlaguerre, gammaln
    a, b = mass*donor/hbar, mass*acceptor/hbar
    # Exchange the wells and reflect x. Squaring removes the parity signs.
    # Use the very same weak channels in the forward and reverse reactions.
    if donor < acceptor:
        return _probability_logs(count, mass, acceptor, donor, distance).T
    if donor == acceptor:
        if distance == 0:
            result = np.full((count, count), -np.inf)
            np.fill_diagonal(result, 0.)
        else:
            # S = m omega d^2 / (2 hbar). Quadrature loses small matrix
            # elements to cancellation long before their squares underflow.
            s = (.5*a*distance)*distance
            log_s = math.log(s) if s else math.log(.5*a)+2*math.log(distance)
            i, j = np.triu_indices(count)
            gap = j-i
            log_factorial = gammaln(np.arange(1,count+1))
            with np.errstate(divide='ignore'):
                upper = (-s + gap*log_s + (log_factorial[i]-log_factorial[j])
                         + 2*np.log(np.abs(eval_genlaguerre(i,gap,s))))
            result = np.empty((count,count))
            result[i,j] = result[j,i] = upper
            check(np.max(np.sum(np.exp(result),axis=1)) < 1+1.e-8,
                  'Numerical overlap check failed for these parameters')
        result.flags.writeable = False
        return result
    # Close frequencies and coincident centres make quadrature subtract
    # O(1) terms to recover exponentially small even transitions. Expand
    # exp(r(u²-v²)/2 + t*u*v) instead, with r²+t²=1. Factor out the
    # leading power of r in log space so tiny allowed channels survive.
    r = (donor-acceptor)/(donor+acceptor)
    if distance == 0:
        i,j = np.triu_indices(count)
        allowed = (j-i)%2 == 0
        i,j = i[allowed],j[allowed]
        gap = (j-i)//2
        log_t = .5*math.log1p(-r*r)
        lf = gammaln(np.arange(1,count+1))
        if r > .01:
            # Pfaff transformation of the terminating oscillator sum.
            # Avoid alternating terms growing with level or frequency ratio.
            from scipy.special import eval_jacobi
            n = i//2
            parity = i%2
            poly = eval_jacobi(n,gap,parity-.5,1-2*r*r)
            with np.errstate(divide='ignore'):
                log_weight = ((1+2*parity)*log_t + (lf[j]-lf[i])
                              + 2*(lf[n]-lf[n+gap]+gap*math.log(.5*r)
                                   + np.log(np.abs(poly))))
        else:
            log_weight = ((1+2*i)*log_t + (lf[j]-lf[i])-2*lf[gap]
                          + 2*gap*math.log(.5*r))
            term = np.ones(i.size)
            correction = np.zeros_like(term)
            ratio = -.25*r*r/(1-r*r)
            for d in range(1,(count-1)//2+1):
                p = i-2*(d-1)
                term *= ratio*p*(p-1)/(d*(gap+d))
                correction += term
            log_weight += 2*np.log1p(correction)
        result = np.full((count,count),-np.inf)
        result[i,j] = result[j,i] = log_weight
        check(np.max(np.sum(np.exp(result),axis=1)) < 1+1.e-8,
              'Numerical overlap check failed for these parameters')
        result.flags.writeable = False
        return result
    nodes, weights = roots_hermite(count + 4)
    axis = nodes*math.sqrt(2/(a+b))
    def polynomials(t):
        p = np.ones((count, len(t)))
        p[1] = math.sqrt(2)*t
        for k in range(2, count):
            p[k] = math.sqrt(2/k)*t*p[k-1] - math.sqrt((k-1)/k)*p[k-2]
        return p
    left = polynomials((axis + distance*b/(a+b))*math.sqrt(a))
    right = polynomials((axis - distance*a/(a+b))*math.sqrt(b))
    prefactor = math.log(2*math.sqrt(a*b)/(a+b)) - distance**2*a*b/(a+b)
    amplitude = (left*(weights/math.sqrt(math.pi))) @ right.T
    with np.errstate(divide='ignore'):
        result = prefactor + 2*np.log(np.abs(amplitude))
    check(np.isfinite(result[0, 0]) and np.max(np.sum(np.exp(result), axis=1)) < 1+1e-8,
          'Numerical overlap check failed for these parameters')
    # Temperature, driving force and solvent do not change the proton states.
    # The cache holds only the overlaps, never populations or rates.
    result.flags.writeable = False
    return result


def _finite_exp(x):
    if x == -math.inf:
        return 0.
    try:
        value = math.exp(x)
    except OverflowError:
        return None
    return value if value > 0 and math.isfinite(value) else None


def _logsum(values):
    """Log sum of positive weights, over all entries of a real log array."""
    import numpy as np
    peak = int(values.argmax())
    largest = float(values.flat[peak])
    if largest == -math.inf:
        return largest
    # Sum the remaining weights separately. This retains e.g. a 1e-25
    # correction to log(1) without dispatching a general signed reduction.
    rest = values-largest
    rest.flat[peak] = -math.inf
    with np.errstate(under='ignore'):
        np.exp(rest,out=rest)
    return largest + math.log1p(float(rest.sum()))


def _truncation(log_k, levels, total):
    """Missing fraction in the enlarged basis without subtracting close logs."""
    # Only the last eight rows and columns are outside the retained
    # square. Preserve the original row order and count each corner once.
    import numpy as np
    omitted = np.concatenate((log_k[:levels,levels:].ravel(),log_k[levels:].ravel()))
    excess = _logsum(omitted)-total
    if excess > 0:
        return 1/(1+math.exp(-excess))
    ratio = math.exp(excess)
    return ratio/(1+ratio)


@lru_cache(maxsize=16)
def _harmonic_tables(count, donor, acceptor, dg, lam):
    """Thermal sweeps reuse fixed level gaps and barrier numerators, never rates."""
    import numpy as np
    from scipy.constants import hbar, elementary_charge
    hbar_ev = hbar/elementary_charge
    n = np.arange(count)
    energies = n*donor*hbar_ev
    gaps = dg+hbar_ev*((n[None,:]+.5)*acceptor - (n[:,None]+.5)*donor)
    barrier = (gaps+lam)**2
    for a in (energies,gaps,barrier):
        a.flags.writeable = False
    return energies,gaps,barrier


def _validate_potential(spec, levels):
    check(type(spec) is dict and {'positionA','donorEV','acceptorEV'} <= spec.keys()
          <= {'positionA','donorEV','acceptorEV','intervals'},
          'Supply positionA, donorEV, acceptorEV and optionally intervals in protonPotential')
    x = spec['positionA']
    check(type(x) is list and len(x) >= 9, 'Supply at least nine sampled proton positions')
    for name in ('positionA','donorEV','acceptorEV'):
        v = spec[name]
        check(type(v) is list and len(v)==len(x) and
              all(type(y) in (float,int) and abs(y)<1e7 for y in v),
              'Expected one finite value per sampled position in '+name)
    check(all(b-a > 1.e-9 for a,b in zip(x,x[1:])) and .1 <= x[-1]-x[0] <= 50,
          'Use strictly increasing positions spanning 0.1–50 Å')
    for name in ('donorEV','acceptorEV'):
        v = spec[name]
        check(min(v[0],v[-1])>min(v),'Both potential minima must lie inside the grid')
    number(spec.get('intervals',256), max(64,2*(levels+9)), 1024, 'intervals', True)


@lru_cache(maxsize=4)
def _well_states(x, energies, intervals, count, mass):
    """Reuse one immutable well across partners, including reverse reactions."""
    import numpy as np
    from scipy.constants import hbar, elementary_charge
    from scipy.interpolate import CubicSpline
    from scipy.fft import dct
    from scipy.linalg import eigh
    curve = CubicSpline(x, np.subtract(energies,min(energies)), extrapolate=False)
    extrema = curve.derivative().roots(extrapolate=False)
    candidates = np.r_[x, extrema[np.isfinite(extrema)]]
    values = curve(candidates)
    index = int(np.argmin(values))
    center, shift = float(candidates[index]), float(values[index])

    def solve(n, crop):
        pad = (x[-1]-x[0])*crop
        width = x[-1]-x[0]-2*pad
        grid = np.linspace(x[0]+pad,x[-1]-pad,n+1)
        index = np.arange(1,n)
        kinetic = (hbar*np.pi/(width*1.e-10))**2/(2*mass*elementary_charge)*index**2
        # sin(i x) sin(j x) = [cos((i-j)x) - cos((i+j)x)]/2.
        # DCT-I endpoints cancel. The even extension makes H symmetric.
        coeff = dct(curve(grid)-shift,type=1)/(2*n)
        coeff = np.r_[coeff,coeff[-2:0:-1]]
        h = coeff[np.subtract.outer(index,index)] - coeff[np.add.outer(index,index)]
        h[np.diag_indices_from(h)] += kinetic
        e,u = eigh(h.T,subset_by_index=(0,count-1),overwrite_a=True)
        check(e[0]>0 and np.all(np.diff(e)>0),
              'Unresolved proton energies. Inspect the wells, level spacings and grid.')
        if u.base is not None:
            u = u.copy(order='F')
        e.flags.writeable = u.flags.writeable = False
        return e,u,n
    return (solve(intervals,0.),solve(intervals//2,0.),solve(intervals,.05)),center,shift


@lru_cache(maxsize=8)
def _proton_spectrum(x, donor, acceptor, intervals, count, mass):
    """Hard-wall sine DVR. Keep small spectra, never full Hamiltonians."""
    import numpy as np
    left,xa,va = _well_states(x,donor,intervals,count,mass)
    identical = donor == acceptor
    mirror = (not identical and donor == acceptor[::-1]
              and all(a == -b for a,b in zip(x,reversed(x))))
    # Reflection reverses a hard-wall sine mode by (-1)^(i+1).
    # Keep independent minimum selection when the lowest samples tie.
    if mirror and acceptor.count(min(acceptor))>1:
        mirror = False
    if mirror:
        right,xb,vb = left,-xa,va
    else:
        right,xb,vb = _well_states(x,acceptor,intervals,count,mass)
    spectra = []
    for (a,ua,n),(b,ub,_) in zip(left,right):
        if identical:
            overlap = np.eye(count)
        elif mirror:
            reflected = ua.copy()
            reflected[1::2] *= -1
            overlap = ua.T@reflected
        else:
            overlap = ua.T@ub
        check(np.max(np.sum(overlap**2,axis=1))<=1+1.e-10, 'Invalid DVR normalization')
        with np.errstate(divide='ignore'):
            spectra.append((a,b,2*np.log(np.abs(overlap)),n))
    return spectra,[xa,xb],[va,vb]


def _anharmonic(data, isotope, mass, kT, log_pref, detailed=True):
    import numpy as np
    from scipy.constants import h, c, elementary_charge
    p, levels = data['protonPotential'],data['levels']
    lam = data['lambdaEV']
    spectra,minima,shifts = _proton_spectrum(
        tuple(p['positionA']),tuple(p['donorEV']),tuple(p['acceptorEV']),
        p.get('intervals',256),levels+8,mass)
    def evaluate(spectrum, diagnostic=False):
        ea,eb,log_s2,n = spectrum
        population = -(ea-ea[0])/kT
        log_p = population-_logsum(population)
        if diagnostic:
            # Preserve all populations in the partition function. Grid and
            # box comparisons use only the retained channel square.
            ea, eb = ea[:levels], eb[:levels]
            log_p,log_s2 = log_p[:levels],log_s2[:levels,:levels]
        gaps = data['deltaGEV'] + eb[None,:] - ea[:,None]
        barrier = (gaps+lam)**2/(4*lam*kT)
        log_k = log_pref + log_p[:,None]+log_s2-barrier
        total = _logsum(log_k[:levels,:levels])
        check(math.isfinite(total),'No resolved vibronic overlap in the supplied box')
        return total,log_k,log_p,log_s2,gaps,barrier
    total,log_k,log_p,log_s2,gaps,barrier = evaluate(spectra[0])
    ea,eb,_,n = spectra[0]
    grid_change, box_change = [abs(total-evaluate(s,True)[0]) for s in spectra[1:]]
    # The uncomputed N-L-1 donor states of this finite DVR all have E >= E_L.
    # Bound missing population against the known partition sum.
    tail = min(1.,float((n-1-levels)*np.exp(log_p[levels])))
    # For each retained donor, bound the missing acceptors' Marcus
    # factors by the maximum on [E_L,infinity), including resonance.
    residual = np.maximum(0.,1.-np.exp(log_s2[:levels,:levels]).sum(axis=1))
    first = gaps[:levels,levels]
    bound = -np.maximum(first+lam,0.)**2/(4*lam*kT)
    log_tail = _logsum(np.r_[np.log(n-1-levels)+log_p[levels],
        log_p[:levels]+np.log(residual+1.e-13)+bound])
    relative_tail = log_pref+log_tail-total
    change = _truncation(log_k,levels,total)
    check(math.isfinite(float(log_k[0,0])), 'Ground-state overlap unresolved')
    channels, factors = _terms(levels,log_k,total,log_p,log_s2,gaps,barrier,detailed)
    cm = elementary_charge/(h*c*100)
    data_out = dict(massKg=mass, donorCm=float((ea[1]-ea[0])*cm),
        acceptorCm=float((eb[1]-eb[0])*cm), donorZpeEV=float(ea[0]),acceptorZpeEV=float(eb[0]),
        donorLevelsEV=ea.tolist(),acceptorLevelsEV=eb.tolist(),deltaG00EV=float(gaps[0,0]),
        overlap00Squared=math.exp(float(log_s2[0,0])),ratePerSecond=_finite_exp(total),
        log10Rate=total/math.log(10),truncationChange=change,omittedPopulation=tail,
        missingOverlapWeight=min(1.,float(np.exp(log_p[:levels])@residual)+tail),
        log10RelativeRateTailBound=relative_tail/math.log(10),intervals=n,
        gridLogRateChange=grid_change,boxLogRateChange=box_change,
        minimaA=list(minima),interpolationMinShiftEV=list(shifts),
        channels=channels,listedFraction=math.fsum(t['fraction'] for t in channels))
    return data_out,factors


def _rate(data, isotope, detailed=True):
    from scipy.constants import c, hbar, elementary_charge, k, physical_constants
    mass = physical_constants['proton mass' if isotope == 'H' else 'deuteron mass'][0]
    if 'protonPotential' in data:
        kT = k*data['temperature']/elementary_charge
        pref = (math.log(2*math.pi*elementary_charge/hbar)+2*math.log(data['couplingEV'])
                -.5*math.log(4*math.pi*data['lambdaEV']*kT))
        return _anharmonic(data,isotope,mass,kT,pref,detailed)
    scale = math.sqrt(physical_constants['proton mass'][0]/mass)
    cm_to_omega = 2*math.pi*c*100*scale
    donor = data['donorCm']*cm_to_omega
    acceptor = data['acceptorCm']*cm_to_omega
    hbar_ev = hbar/elementary_charge
    kT = k*data['temperature']/elementary_charge
    lam, dg, levels = data['lambdaEV'], data['deltaGEV'], data['levels']
    # Use the exact thermal normalization, without re-normalizing finite levels.
    count = levels+8
    energies,gaps,barrier_sq = _harmonic_tables(count,donor,acceptor,dg,lam)
    spacing = donor*hbar_ev/kT
    log_ground = (math.log1p(-math.exp(-spacing)) if spacing>math.log(2)
                  else math.log(-math.expm1(-spacing)))
    log_p = log_ground - energies/kT
    log_s2 = _probability_logs(count, mass, donor, acceptor, data['displacementA']*1e-10)
    barrier = barrier_sq/(4*lam*kT)
    log_pref = (math.log(2*math.pi/hbar_ev)+2*math.log(data['couplingEV'])
                -.5*math.log(4*math.pi*lam*kT))
    log_k = log_pref + log_p[:, None] + log_s2 - barrier
    log_total = _logsum(log_k[:levels, :levels])
    check(math.isfinite(log_total), 'No finite PCET contribution')
    change = _truncation(log_k,levels,log_total)
    # An independent conservative bound: replace the missing states' Marcus
    # factors by their upper bound of 1. It may be very loose far from resonance.
    retained_weight = _logsum(log_p[:levels, None]+log_s2[:levels, :levels])
    tail = math.exp(-levels*donor*hbar_ev/kT)
    missing_weight = max(tail, -math.expm1(min(0., retained_weight)))
    terms, factors = _terms(levels,log_k,log_total,log_p,log_s2,gaps,barrier,detailed)
    return dict(massKg=mass, donorCm=data['donorCm']*scale, acceptorCm=data['acceptorCm']*scale,
                donorZpeEV=.5*hbar_ev*donor, acceptorZpeEV=.5*hbar_ev*acceptor,
                deltaG00EV=float(gaps[0, 0]), overlap00Squared=math.exp(float(log_s2[0, 0])),
                ratePerSecond=_finite_exp(log_total), log10Rate=log_total/math.log(10),
                truncationChange=change, omittedPopulation=tail, missingOverlapWeight=missing_weight,
                rateTailBoundPerSecond=min(1.,missing_weight+1e-12)*math.exp(log_pref),
                channels=terms, listedFraction=math.fsum(t['fraction'] for t in terms)), factors


def _terms(levels,log_k,log_total,log_p,log_s2,gaps,barrier,detailed=True):
    import numpy as np
    terms = []
    ranked = np.argsort(-log_k[:levels, :levels].ravel())[:32] if detailed else ()
    for index in ranked:
        i, j = divmod(int(index), levels)
        z = float(log_k[i, j])
        if z == -math.inf or z-log_total < -40:
            break
        terms.append(dict(fromLevel=i, toLevel=j, fraction=math.exp(z-log_total),
                          population=math.exp(float(log_p[i])),
                          overlapSquared=math.exp(float(log_s2[i, j])),
                          deltaGEV=float(gaps[i, j]), ratePerSecond=_finite_exp(z)))
    # Factor the closed expression for the ground-state contribution, then
    # report enhancement from all excited-state channels without double counting.
    ground = float(log_k[0, 0])
    enhancement = log_total-ground
    if enhancement < 1.e-6:
        # Subtracting the ground log-rate can erase a weak excited channel.
        excited = log_k[:levels,:levels].copy()
        excited[0,0] = -math.inf
        enhancement = math.log1p(math.exp(_logsum(excited)-ground))
    factors = dict(zeroPoint=float(-barrier[0, 0]), overlap=float(log_s2[0, 0]),
                   population=float(log_p[0]), excitedChannels=enhancement)
    return terms,factors


def _diabatic_inputs(options):
    """Optional two-state projected GMH and classical linear-response estimates."""
    options = dict(options)
    sources = {}
    if 'gmh' in options:
        g = options.pop('gmh')
        check(type(g) is dict and set(g)=={'gapEV','deltaDipoleD','transitionDipoleD'}
              and 'couplingEV' not in options,'Supply either couplingEV or a complete gmh object')
        gap = number(g['gapEV'],1e-12,1e4,'gapEV')
        delta = number(g['deltaDipoleD'],-1.e6,1.e6,'deltaDipoleD')
        off = number(g['transitionDipoleD'],-1.e6,1.e6,'transitionDipoleD')
        check(off!=0.,'GMH transition dipole must be nonzero')
        options['couplingEV'] = gap*abs(off)/math.hypot(delta,2*off)
        sources['gmh'] = dict(input=g,couplingEV=options['couplingEV'])
    if 'verticalGapsEV' in options:
        gaps = options.pop('verticalGapsEV')
        check(type(gaps) is dict and set(gaps)=={'donor','acceptor'} and
              not {'lambdaEV','deltaGEV'}.intersection(options),
              'Supply either lambdaEV and deltaGEV or donor and acceptor verticalGapsEV samples')
        moments = {}
        for name,values in gaps.items():
            check(type(values) is list and len(values)>=2 and all(
                type(v) in (int,float) and abs(v)<1.e5 for v in values),
                'Expected at least two vertical E_acceptor − E_donor gaps in eV per ensemble')
            avg = math.fsum(values)/len(values)
            var = math.fsum((v-avg)**2 for v in values)/(len(values)-1)
            moments[name] = dict(meanEV=avg,varianceEV2=var,count=len(values))
        a,b = [moments[key]['meanEV'] for key in ('donor','acceptor')]
        options['lambdaEV'] = (a-b)/2
        options['deltaGEV'] = (a+b)/2
        sources['verticalGapsEV'] = dict(input=gaps,moments=moments)
    return options,sources


def pcet_rate(options, *, summary_only=False):
    """Golden-rule fixed-distance rate with thermal proton states and classical solvent."""
    import numpy as np
    from scipy import __version__
    check(isinstance(options, dict), 'Supply a pcet object')
    options, sources = _diabatic_inputs(options)
    data = dict(temperature=298.15, levels=24)
    ranges = {'couplingEV': (1e-12, 1), 'lambdaEV': (.001, 20), 'deltaGEV': (-20, 20),
              'donorCm': (100, 5000), 'acceptorCm': (100, 5000),
              'displacementA': (0, 2), 'temperature': (10, 2000), 'levels': (2, 64)}
    tabulated = 'protonPotential' in options
    if tabulated:
        for key in ('donorCm','acceptorCm','displacementA'):
            del ranges[key]
    check(options.keys() <= ranges.keys() | {'protonPotential'}, 'Unexpected PCET setting')
    data.update(options)
    for key, (lo, hi) in ranges.items():
        number(data.get(key), lo, hi, key, integer=key == 'levels')
    # Restrict extreme frequency ratios where cancellation between high Hermite
    # polynomials loses precision. The separate sine DVR uses no Hermite expansion.
    if tabulated:
        _validate_potential(data['protonPotential'],data['levels'])
    else:
        check(.25 <= data['donorCm']/data['acceptorCm'] <= 4,
              'Use comparable harmonic wells with frequency ratio between 0.25 and 4')
    h, fh = _rate(data, 'H', not summary_only)
    d, fd = _rate(data, 'D', not summary_only)
    if summary_only:
        # A temperature series needs the full sum and all diagnostics,
        # but only a single-point report consumes the ranked channel list.
        for row in (h,d):
            del row['channels'],row['listedFraction']
    log_kie = h['log10Rate']-d['log10Rate']
    logs = {key: (value-fd[key])/math.log(10) for key, value in fh.items()}
    check(abs(math.fsum(logs.values())-log_kie) < 1e-6, 'KIE factor accounting failed')
    warnings = ['Fixed harmonic proton wells, weak electronic coupling, classical solvent and constant donor–acceptor geometry.',
                'This separate model uses supplied diabatic parameters. No NEO or molecular ZPE is added to deltaGEV.']
    kie = _finite_exp(log_kie*math.log(10))
    if not all(r['ratePerSecond'] is not None for r in (h, d)) or kie is None:
        warnings.append('A rate or KIE is outside floating-point range. Use logarithms.')
    converged = all(r['truncationChange'] < 1e-4 and r['omittedPopulation'] < 1e-6 for r in (h,d))
    if tabulated:
        warnings[0] = ('Tabulated one-dimensional proton wells, weak coupling, classical solvent and fixed geometry. '
                       'Check the original sampling and diabatic states independently.')
        if any(r['log10RelativeRateTailBound'] >= -4 for r in (h,d)):
            converged = False
            warnings.append('The rate tail bound on the finite DVR grid exceeds tolerance.')
    if not converged:
        warnings.append('Level convergence failed. Increase levels and check both rate constants before using this KIE.')
    if tabulated and any(max(r['gridLogRateChange'],r['boxLogRateChange'])>=1.e-4 for r in (h,d)):
        converged = False
        warnings.append('Grid or wall sensitivity exceeds tolerance. Refine the grid or extend the sampled domain.')
    if any(r['missingOverlapWeight'] > .001 for r in (h, d)):
        warnings.append('The retained states omit significant overlap weight. Test a larger level count.')
    if 'gmh' in sources:
        warnings.append('Two-state GMH requires real dipoles projected on a common transfer axis and isolated states.')
    if 'verticalGapsEV' in sources:
        from scipy.constants import k, elementary_charge
        sources['verticalGapsEV']['expectedVarianceEV2'] = 2*data['lambdaEV']*k*data['temperature']/elementary_charge
        warnings.append('Linear response assumes equilibrated Gaussian gap samples with common variance. '
                        'Inspect both sample variances, autocorrelation and statistical uncertainty separately.')
    return dict(parameters=data, **({'derivedParameters':sources} if sources else {}),
                H=h, D=d, kie=kie, log10Kie=log_kie,
                kieFactors={k:_finite_exp(v*math.log(10)) for k,v in logs.items()},
                log10KieFactors=logs, converged=converged, warnings=warnings,
                numpy=np.__version__, scipy=__version__)


def _harmonic(mol, mf, solve, sites, warnings):
    """Use one electronic Hessian and one Cartesian dipole Jacobian for both masses."""
    import numpy as np
    from pyscf.hessian.thermo import harmonic_analysis
    from scipy.constants import Avogadro, atomic_mass, c, elementary_charge, epsilon_0, h, pi, physical_constants
    from scipy.optimize import linear_sum_assignment
    hess, jac = _engine('jobs')['dipole_hessian'](mf)
    check(np.isfinite(hess).all(), 'Non-finite Cartesian Hessian')
    # Cartesian dipole derivatives in e. Normal-coordinate derivatives in e/sqrt(u).
    factor = Avogadro*elementary_charge**2/(12*c**2*epsilon_0*atomic_mass*1000)
    step = None
    if jac is None:
        step = .002
        xyz, dm = mol.atom_coords(), mf.make_rdm1()
        def dip(displacement):
            displaced = mol.set_geom_(xyz+displacement, unit='Bohr', inplace=False)
            return np.asarray(solve(displaced, dm)[0].dip_moment(unit='AU', verbose=0))
        jac = np.empty((xyz.size, 3))
        for k in range(xyz.size):
            dx = np.zeros_like(xyz)
            dx.flat[k] = step
            jac[k] = (dip(dx)-dip(-dx))/(2*step)
    check(np.isfinite(jac).all(), 'Non-finite Cartesian dipole derivatives')
    ha_per_cm = h*c*100/physical_constants['Hartree energy'][0]
    out = dict(dipoleStepBohr=step, intensityFactor=factor,
               dipoleDerivative='analytic-CPHF' if step is None else 'central-cartesian')
    vectors = {}
    for isotope in ('H', 'D'):
        masses = np.asarray(mol.atom_mass_list(isotope_avg=True), dtype=float)
        # Keep every other hydrogen as ¹H in both runs.
        masses[mol.atom_charges() == 1] = ATOMIC_MASSES['H']
        masses[np.array(sites)-1] = ATOMIC_MASSES[isotope]
        vib = harmonic_analysis(mol, hess, imaginary_freq=False, mass=masses)
        modes = []
        for freq, vector, reduced in zip(vib['freq_wavenumber'], vib['norm_mode'], vib['reduced_mass']):
            v = vector.ravel()
            derivative = v @ jac
            modes.append(dict(frequency=float(freq), intensity=float(factor*(derivative@derivative)),
                              reducedMass=float(reduced), displacements=(v/np.linalg.norm(v)).tolist()))
        check(modes and len(modes) >= 3*mol.natm-6, 'Missing vibrational modes')
        vectors[isotope] = np.array([m['displacements'] for m in modes])
        zpe = .5*ha_per_cm*math.fsum(max(m['frequency'], 0) for m in modes)
        out[isotope] = dict(masses=masses.tolist(), modes=modes, zpeHa=zpe,
                            electronicPlusZpeHa=float(mf.e_tot)+zpe,
                            imaginaryCount=sum(m['frequency']<0 for m in modes))
        if out[isotope]['imaginaryCount']:
            warnings.append(isotope+' has imaginary modes. ZPE sums real positive frequencies only.')
    out['deltaZpeHa'] = out['D']['zpeHa']-out['H']['zpeHa']
    # Maximize total absolute Cartesian overlap so crossed frequencies can swap order.
    overlap = np.abs(vectors['H'] @ vectors['D'].T)
    rows, cols = linear_sum_assignment(-overlap)
    out['pairs'] = []
    for i, j in zip(rows, cols):
        alternatives = np.delete(overlap[i], j)
        alt = float(np.max(alternatives)) if alternatives.size else 0.
        score = float(min(1, overlap[i,j]))
        out['pairs'].append(dict(hIndex=int(i+1), dIndex=int(j+1), overlap=score,
            deltaCm=out['D']['modes'][j]['frequency']-out['H']['modes'][i]['frequency'],
            ambiguous=score<.7 or score-alt<.1))
    if any(p['ambiguous'] for p in out['pairs']):
        warnings.append('Mode assignment is ambiguous. Inspect mixed and degenerate displacements.')
    return out


@lru_cache(maxsize=2)
def _engine(name):
    if __package__:
        return vars(import_module('.'+name,__package__))
    return runpy.run_path(str(Path(__file__).with_name(name+'.py')))


def _neo(mol, mf, sites, cycles, warnings, deadline):
    engine = _engine('multicomponent')
    # The lifetime is one immutable geometry, reference and ordered site list.
    # D has different nuclear exponents. Rebuild all mixed and nuclear data.
    shared = {}
    out = {}
    for iso in ('H', 'D'):
        check(time.perf_counter()<deadline, 'Time budget exhausted before NEO-HF')
        spec = dict(kind='NEO-HF', nuclei=[dict(atom=i, isotope=iso) for i in sites], maxCycle=cycles)
        engine['preflight'](mol, spec, len(sites), mol.max_memory)
        result = engine['mean_field'](mol, mf, spec, _pair=shared)
        check(result['converged'] and abs(sum(result['components'].values())-result['energyHa'])<1e-8,
              'NEO component accounting failed')
        result['correctionHa'] = result['energyHa']-float(mf.e_tot)
        result['nuclearKineticHa'] = sum(p['kineticHa'] for p in result['nuclei'])
        out[iso] = result
    out['deltaComponents'] = {k:out['D']['components'][k]-v for k,v in out['H']['components'].items()}
    out['deltaEnergyHa'] = out['D']['energyHa']-out['H']['energyHa']
    out['deltaKineticHa'] = out['D']['nuclearKineticHa']-out['H']['nuclearKineticHa']
    warnings.append('NEO-HF includes kinetic energy of selected nuclei in nuclearOneBodyHa. Never add harmonic ZPE to the NEO isotope shift.')
    return out


def _memory_check(mol,q,memory,scanning):
    import numpy as np
    n = mol.nao
    pairs = n*(n+1)//2
    # A scan uses two s8 arrays and temporary shell blocks, not two dense
    # four-index tensors. Include verification, DIIS and the fallback solve.
    electron_words = (pairs*(pairs+1) + 128*n*n + max(1024**2, int(np.diff(mol.ao_loc_nr()).max())*n*pairs)
                      if scanning else 2*n**4)
    check(8*(electron_words+2*q*n*n*23**2+q*(q-1)//2*23**4)<.8*memory*1024**2,'Insufficient selected memory')


def _molecular_inputs(spec,atoms,sites,basis):
    from pyscf import gto
    import re
    check(isinstance(basis,str) and re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9+*,()_-]{0,62}',basis)
          and re.sub('[-_]', '',basis.lower()) in gto.basis.ALIAS,
          'Use an installed PySCF molecular basis name')
    check(spec.get('method','rhf') in ('rhf','RHF'), 'Use RHF for a paired isotope calculation')
    charge = number(spec.get('charge',0), -5, 5,'charge',True)
    number(spec.get('multiplicity',1),1,1,'multiplicity',True)
    cycles = number(spec.get('maxCycle',100),2,200,'maxCycle',True)
    neorun, optimize = spec.get('neo',True), spec.get('optimize',True)
    check(type(neorun) is bool and type(optimize) is bool, 'neo and optimize must be Boolean')
    check(isinstance(atoms,list) and 2<=len(atoms)<=24 and all(
        isinstance(a,dict) and set(a)=={'el','x','y','z'} and
        a['el'] in 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split() and
        all(type(a[k]) in (float,int) and abs(a[k])<10000 for k in 'xyz') for a in atoms),
        'Use 2–24 atoms from H to Ar with explicit Cartesian coordinates in Å')
    check(isinstance(sites,list) and 1<=len(sites)<=len(atoms) and
          all(type(i) is int and 1<=i<=len(atoms) and atoms[i-1]['el']=='H' for i in sites)
          and len(set(sites))==len(sites), 'sites must list distinct one-based H atom numbers')
    check(not neorun or len(sites)<=min(8,len(atoms)-1),
          'NEO-HF permits up to eight selected sites. Leave a clamped anchor or disable neo.')
    memory = number(spec.get('memoryMB',1024),256,65536,'memoryMB',True)
    return charge, cycles, neorun, optimize, memory


def _molecular(spec, warnings, deadline, scan=None):
    import numpy as np
    from pyscf import __version__, gto, scf
    from scipy.constants import Avogadro, physical_constants
    atoms, sites = spec.get('atoms'), spec.get('sites')
    basis = spec.get('basis','sto-3g')
    charge, cycles, neorun, optimize, memory = _molecular_inputs(spec,atoms,sites,basis)
    order = scan.get('order') if scan is not None else None
    if order:
        atoms = [atoms[k] for k in order]
        sites = [order.index(i-1)+1 for i in sites]
    mol = gto.M(atom=[(a['el'], [a[k] for k in 'xyz']) for a in atoms],
                charge=charge,spin=0,basis=basis.lower(),unit='Angstrom',verbose=0,max_memory=memory)
    check(0<mol.nelectron<2*mol.nao and (scan is not None or mol.nao<=80),
          'Use a closed shell with virtual orbitals. Use neo_scan for larger fixed geometries.')
    check(np.min(gto.inter_distance(mol)+np.eye(mol.natm)*100)>.45,'Check overlapping atoms')
    q = len(sites) if neorun else 0
    n = mol.nao
    _memory_check(mol,q,memory,scan is not None)
    integrals = None
    if order:
        fixed = scan['fixed']
        nf = int(mol.aoslice_by_atom()[fixed,2])
        if n >= 14 and nf >= .70*n:
            if 'integrals' not in scan:
                scan['integrals'] = _engine('multicomponent')['ScanIntegrals'](mol,fixed,scan.get('shared'))
            integrals = scan['integrals']
            scan['counts'] = integrals.update(mol)
    if scan is not None and spec.get('energy_only'):
        symbols = spec.get('isotopes', ('H', 'D'))
        engine = _engine('multicomponent')
        try:
            mode = spec.get('predictor', 'auto')
            # Private to this scan chunk. Only geometry-independent, one-centre
            # basis data and exact fixed-centre integral blocks cross points.
            relax = mode=='relaxed' or (mode=='auto' and integrals is not None and n>=36)
            templates = (scan.setdefault('_site_templates', {})
                         if spec.get('integral_reuse') and (len(sites)>1 or relax) else None)
            trial = engine['energy_path'](mol, sites, symbols, cycles, scan.get('product'), deadline,
                      integrals=integrals, relax=relax,
                      _site_templates=templates, _fixed_count=scan.get('fixed',0),
                      **spec.get('energy_options', {}))
        except (np.linalg.LinAlgError, FloatingPointError):
            trial = None
        if trial is None:
            scan.pop('_site_templates', None)
            scan.pop('product', None)
            warnings.append('Energy-only predictor was rejected. Recomputed with the full reference.')
            check(time.perf_counter() < deadline, 'Time budget exhausted before clamped restart')
            reference = scf.RHF(mol)
            reference.chkfile = None
            reference.conv_tol = 1.e-11
            reference.max_cycle = cycles
            reference.kernel()
            check(reference.converged, 'Reference did not converge after energy-only rejection')
            neo = {}
            for symbol in symbols:
                check(time.perf_counter() < deadline, 'Time budget exhausted before NEO-HF restart')
                job = dict(kind='NEO-HF', maxCycle=cycles,
                           nuclei=[dict(atom=i, isotope=symbol) for i in sites])
                value = engine['mean_field'](mol, reference, job)
                neo[symbol] = dict(energyHa=value['energyHa'], converged=value['converged'],
                                   trace=value['trace'])
            warm = False
        else:
            neo, carry, warm = trial
            if scan['reuse']:
                scan['product'] = carry
        if len(symbols)==2:
            neo['deltaEnergyHa'] = neo['D']['energyHa']-neo['H']['energyHa']
        return dict(neo=neo, atoms=atoms, sites=sites, basis=basis, charge=charge,
                    method='NEO-HF', nuclearBasis='PB4-D', engine='PySCF '+__version__,
                    projectedInitialGuess=warm, energyOnly=True,
                    solver='joint-verified' if trial is not None else 'full-restart')
    def solve(m, dm0=None):
        check(time.perf_counter()<deadline, 'Time budget exhausted before electronic SCF')
        solver = scf.RHF(m)
        # Relaxation and the 6N dipole displacements pass densities in memory.
        solver.chkfile = None
        solver.conv_tol = 1e-11
        solver.max_cycle = cycles
        if scan is not None:
            if integrals is None:
                _engine('multicomponent')['prepare_packed'](solver,dict(kind='NEO-HF',nuclei=sites))
            else:
                solver._eri = integrals.eri
                solver._aether_packed = solver.get_veff = integrals.operator
        solver.kernel(dm0=dm0)
        check(solver.converged,'SCF failed to converge')
        return solver, solver.e_tot
    jobs = _engine('jobs')
    reused=False
    if optimize:
        mf, _, gradient, _ = jobs['optimize'](mol, solve, 60)
        mol = mf.mol
    else:
        guess=None
        if scan is not None and scan.get('previous') is not None:
            last,occupied=scan['previous']
            if (last.nao==mol.nao and last.nelectron==mol.nelectron
                    and np.array_equal(last.atom_charges(),mol.atom_charges())
                    and np.linalg.norm(mol.atom_coords()-last.atom_coords(),axis=1).max()<.5):
                # Project the previous occupied space into the displaced AO basis.
                u=scf.addons.project_mo_nr2nr(last,occupied,mol)
                gram=u.T@mol.intor_symmetric('int1e_ovlp')@u
                if np.linalg.eigvalsh(gram).min()>.90:
                    guess=2*u@np.linalg.solve(gram,u.T)
        try:
            mf, _ = solve(mol,guess)
            reused=guess is not None
        except (ValueError,np.linalg.LinAlgError):
            if guess is None:raise
            mf,_=solve(mol)
        if scan is not None:
            gradient=None
            if scan.get('reuse'):
                scan['previous']=(mol,mf.mo_coeff[:,mf.mo_occ>0].copy())
        else:
            gradient = float(np.max(np.abs(mf.nuc_grad_method().kernel())))
    if gradient is not None and gradient>3e-5:
        warnings.append('Geometry is not stationary. Inspect the gradient or turn on optimization.')
    harmonic = _harmonic(mol, mf, solve, sites, warnings) if spec.get('harmonic',True) else None
    out = dict(atoms=jobs['geometry'](mol), sites=sites, name=spec.get('name',''),
               charge=charge, multiplicity=1, method='RHF', basis=basis.lower(), optimized=optimize,
               energyHa=float(mf.e_tot), maxGradientHaBohr=gradient,
               engine='PySCF '+__version__,
               hartreeKJMol=physical_constants['Hartree energy'][0]*Avogadro/1000)
    if harmonic is not None:
        out['harmonic'] = harmonic
    if neorun:
        out['neo'] = _neo(mol, mf, sites, cycles, warnings, deadline)
    if scan is not None:
        out['projectedInitialGuess']=reused
    return out


def _scan_chunk(chunk, stage=None):
    """Keep the geometry, operator and predictors private to one worker."""
    from pyscf import lib
    indices,settings,geometries,reuse=chunk[:4]
    block=chunk[4] if len(chunk)>4 else None
    cache={'reuse':reuse}
    if block is not None:
        # The driver fixed the atom order for every worker and prepared the invariant block once.
        import numpy as np
        order,count,names,size=block
        cache.update(order=list(order), fixed=count)
        if names is None:
            cache['shared']=_FORKED
        elif names:
            # Copy into worker-owned arrays on first use. No borrowed views
            # may survive the lifetime of a segment, including on exceptions.
            from multiprocessing import shared_memory
            with contextlib.ExitStack() as stack:
                arrays=[]
                for name in names:
                    h=shared_memory.SharedMemory(name=name)
                    stack.callback(h.close)
                    arr=np.ndarray((size,),dtype=np.float64,buffer=h.buf)
                    arr.flags.writeable=False
                    arrays.append(arr)
                cache['shared']=tuple(arrays)
                try:
                    return _solve_chunk(indices,settings,geometries,cache,stage)
                finally:
                    cache.clear()
                    arrays.clear()
                    del arr
    elif settings.get('integral_reuse',False) and len(geometries)>1:
        plan=_fixed_order(geometries)
        if plan: cache.update(order=plan[0],fixed=plan[1])
    return _solve_chunk(indices,settings,geometries,cache,stage)


def _solve_chunk(indices,settings,geometries,cache,stage):
    from pyscf import lib
    pairs=[]
    with lib.with_omp_threads(settings['cores']):
        for index,atoms in zip(indices,geometries):
            warnings=[]
            start=time.perf_counter()
            if stage: stage(f"frame {index}")
            result=_molecular(dict(settings,atoms=atoms),warnings,start+settings['maxSeconds'],cache)
            if 'order' in cache:
                # Expose only the input numbering, including the nuclear profiles.
                order = cache['order']
                result['atoms'] = [result['atoms'][order.index(i)] for i in range(len(order))]
                result['sites'] = settings['sites']
                for sym in ('H','D'):
                    for p in result['neo'][sym].get('nuclei',()):
                        p['atom'] = order[p['atom']-1]+1
            if 'counts' in cache:
                result['integrals'] = cache['counts']
            result.update(index=index,warnings=warnings,elapsedSeconds=time.perf_counter()-start)
            pairs.append(result)
    return pairs


_FORKED=None


def _fixed_order(frames):
    fixed, moving = [], []
    for i, atom in enumerate(frames[0]):
        (fixed if all(f[i] == atom for f in frames[1:]) else moving).append(i)
    if fixed and moving:
        return fixed + moving, len(fixed)


def _share_capacity(nbytes, method, memory_mb):
    # The driver temporarily holds the source and the shared copy during spawn.
    if nbytes * (1 if method == 'fork' else 2) > memory_mb * 1024**2 * .8:
        return False
    if method == 'spawn' and sys.platform.startswith('linux'):
        try:
            fs = os.statvfs('/dev/shm')
            if fs.f_bavail * fs.f_frsize < nbytes + 2 * 1024**2:
                return False
        except OSError:
            return False
    if sys.platform == 'win32':
        import ctypes
        # MEMORYSTATUSEX has two DWORDs followed by seven DWORDLONGs.
        status = (ctypes.c_uint64 * 8)()
        status[0] = ctypes.sizeof(status)
        if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
            return False
        if status[4] < 2 * nbytes + 128 * 1024**2:
            return False
    return True


def _share_plan(frames, chunks, settings, method, requested):
    if requested is False:
        return None, 'disabled'
    if len(chunks) < 2 or not settings['integral_reuse'] or not settings['energy_only']:
        return None, 'requires parallel energy scans with integral reuse'
    plan = _fixed_order(frames)
    if not plan:
        return None, 'no common fixed and moving atoms'
    # Never let automatic sharing reorder centres or switch the predictor
    # compared with the unshared run, including one-point chunks.
    if requested is None and any(_fixed_order(c[2]) != plan for c in chunks):
        return None, 'worker atom orders differ'
    order, fixed = plan
    from pyscf import gto
    atoms = [frames[0][k] for k in order]
    mol = gto.M(atom=[(a['el'],[a[k] for k in 'xyz']) for a in atoms], charge=settings['charge'],
                spin=0, basis=settings['basis'].lower(), unit='Angstrom', verbose=0)
    n = mol.nao
    nf = int(mol.aoslice_by_atom()[fixed,2])
    if n < 14 or nf < .70*n:
        return None, 'insufficient fixed orbitals'
    pairs = nf*(nf+1)//2
    size = pairs*(pairs+1)//2
    _memory_check(mol, len(settings['sites']), settings['memoryMB'], True)
    if not _share_capacity(16*size, method, settings['memoryMB']):
        return None, 'insufficient shared memory'
    return (order, fixed, mol, size), 'fixed-centre integrals shared'


def _fork_init(block):
    global _FORKED
    _FORKED = block


def _can_fork(cores):
    if cores != 1 or not sys.platform.startswith('linux'):
        return False
    import threading
    if threading.current_thread() is not threading.main_thread():
        return False
    try:
        # Python's active_count() cannot see BLAS or OpenMP threads.
        return len(os.listdir('/proc/self/task')) == 1
    except OSError:
        return False


def _dispose_segment(segment):
    try:
        segment.close()
    finally:
        try:
            segment.unlink()
        except FileNotFoundError:
            pass


def _shared_arrays(stack, plan, method):
    from multiprocessing import shared_memory
    import numpy as np
    order, fixed, mol, size = plan
    # Do not start an OpenMP team in the process that will fork.
    if method == 'fork':
        raw, packed = _engine('multicomponent')['fixed_block'](mol, fixed, 1)
        return (order, fixed, None, size), (raw, packed)
    names = []
    arrays = []
    for _ in range(2):
        segment = shared_memory.SharedMemory(create=True, size=size*8)
        stack.callback(_dispose_segment, segment)
        if sys.platform.startswith('linux') and hasattr(os,'posix_fallocate'):
            # Reserve the pages before the first write. tmpfs can accept
            # ftruncate even when writing the mapped block would SIGBUS.
            fd = os.open('/dev/shm/'+segment.name, os.O_RDWR | os.O_NOFOLLOW)
            try:
                os.posix_fallocate(fd, 0, size*8)
            finally:
                os.close(fd)
        names.append(segment.name)
        arrays.append(np.ndarray((size,), dtype=np.float64, buffer=segment.buf))
    raw, packed = _engine('multicomponent')['fixed_block'](mol, fixed, 1)
    arrays[0][:] = raw
    arrays[1][:] = packed
    return (order, fixed, names, size), None


class _ScanExit(RuntimeError):
    def __init__(self, code, stage):
        self.code = code
        self.stage = stage
        super().__init__(f'NEO worker exited at {stage} with status {code}')


def _win_entry():
    """One chunk per fresh interpreter. Never re-execute a GUI or notebook."""
    def stage(name):
        print('neo-stage '+name, file=sys.stderr, flush=True)
    stage('input')
    try:
        chunk = json.load(sys.stdin.buffer)
        with contextlib.redirect_stdout(sys.stderr):
            stage('preparation')
            result = _scan_chunk(chunk, stage)
        stage('return')
        reply = dict(rows=result)
    except Exception as exc:
        reply = dict(error=str(exc), kind=type(exc).__name__)
    sys.stdout.buffer.write(json.dumps(reply, allow_nan=False, separators=(',',':')).encode())


def _win_chunk(chunk, retry=False):
    import subprocess
    # The original pool inherited __main__ and every native thread setting,
    # and discarded the first failed worker's exit code. Use the installed
    # module directly with a private JSON pipe and a per-process environment.
    command = ('import sys; sys.path.insert(0,sys.argv[1]); '
               'from isotope_pcet import _win_entry; _win_entry()')
    args = [sys.executable,'-I','-B','-X','faulthandler','-c',command,str(Path(__file__).resolve().parent)]
    env = os.environ.copy()
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','OMP_NUM_THREADS'):
        env[key] = str(chunk[1]['cores'])
    if retry:
        env['AETHER_RUST'] = 'off'
    payload = json.dumps([list(chunk[0]), *chunk[1:]], allow_nan=False).encode()
    worker = subprocess.run(args, input=payload, capture_output=True, env=env,
                            creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    if worker.returncode:
        stages = [s[10:80].decode('ascii','replace') for s in worker.stderr.splitlines()
                  if s.startswith(b'neo-stage ')]
        raise _ScanExit(worker.returncode, stages[-1] if stages else 'startup')
    reply = json.loads(worker.stdout)
    if 'error' in reply:
        # Input, SCF and time-budget errors must not become successful retries.
        cls = {'ValueError': ValueError, 'TimeoutError': TimeoutError,
               'MemoryError': MemoryError}.get(reply['kind'], RuntimeError)
        raise cls(reply['error'])
    return reply['rows']


def _windows_scan(chunks):
    from concurrent.futures import ThreadPoolExecutor
    # Supervisor threads only wait on private pipes. All numerical work is
    # isolated in children. Preserve the exact index boundaries on recovery.
    groups, failures = {}, {}
    with ThreadPoolExecutor(max_workers=len(chunks)) as pool:
        jobs = [pool.submit(_win_chunk, c) for c in chunks]
        for i, job in enumerate(jobs):
            try:
                groups[i] = job.result()
            except _ScanExit as exc:
                failures[i] = exc
    recovery = None
    if failures:
        recovery = dict(reason='worker exit', method='isolated retry',
                        exitCodes=[e.code for e in failures.values()],
                        stages=[e.stage for e in failures.values()],
                        chunks=list(failures))
        for i, failure in failures.items():
            # One retry, in a new child with private integrals. No output from
            # the failed chunk is used, and acceptance thresholds are unchanged.
            c = chunks[i]
            fallback = (c[0],dict(c[1],cores=1),c[2],c[3])
            if len(c)>4:
                fallback += ((c[4][0],c[4][1],[],0),)
            try:
                groups[i] = _win_chunk(fallback, retry=True)
            except _ScanExit as exc:
                raise RuntimeError(f'{failure}. Isolated retry failed: {exc}') from exc
    return [r for i in range(len(chunks)) for r in groups[i]], recovery


def neo_scan(geometries, sites, *, basis='6-31g', charge=0, workers=1, cores=1,
             memoryMB=1024, maxCycle=100, maxSeconds=600, reuse=True, energy_only=False,
             integral_reuse=None, predictor='auto', energy_options=None, share_fixed=None, start_method=None):
    """NEO-HF H/D pairs. Memory and cores are per worker. Integral reuse
    defaults to reuse. 'relaxed' minimizes one nucleus at every electronic step.

    share_fixed=None automatically shares compatible blocks. True (energy-only scans with several workers) computes the integrals among the atoms
    that never move once in the driver, raw and packed, and hands them to every worker read-only.
    start_method='fork' starts the workers by forking on POSIX with cores=1 instead of spawning.
    energy_options=dict(accept='energy') selects the energy-only acceptance of energy_path.
    """
    from concurrent.futures import ProcessPoolExecutor
    import multiprocessing as mp
    frames=list(geometries)
    check(frames and type(reuse) is bool,'Provide geometries and a boolean reuse flag')
    check(type(energy_only) is bool, 'energy_only must be boolean')
    if integral_reuse is None:
        integral_reuse = reuse
    check(type(integral_reuse) is bool, 'integral_reuse must be boolean')
    check(predictor in ('auto','joint','relaxed'), 'Unknown scan predictor')
    sites = list(sites)
    check(predictor=='auto' or energy_only, 'Explicit predictors require energy_only=True')
    check(predictor!='relaxed' or len(sites)==1, 'Relaxed prediction requires a single quantum site')
    check(type(workers) is int and workers>=1,'workers must be a positive integer')
    check(all(isinstance(f,list) and all(isinstance(a,dict) for a in f) for f in frames),
          'Each frame must contain Cartesian atom records')
    elements=[a.get('el') for a in frames[0]]
    check(all([a.get('el') for a in f]==elements for f in frames),'Keep atom identities and order fixed')
    settings=dict(sites=sites,basis=basis,charge=charge,neo=True,optimize=False,harmonic=False,energy_only=energy_only,
                  integral_reuse=integral_reuse,predictor=predictor,energy_options=dict(energy_options or {}),
                  maxCycle=maxCycle,memoryMB=memoryMB,cores=number(cores,1,64,'cores',True),
                  maxSeconds=number(maxSeconds,1,2**53-1,'maxSeconds',True))
    for frame in frames:
        _molecular_inputs(settings,frame,sites,basis)
    count=min(len(frames),workers)
    chunks=[]
    for k in range(count):
        i,j=k*len(frames)//count,(k+1)*len(frames)//count
        chunks.append((range(i,j),settings,frames[i:j],reuse))
    start = time.perf_counter()
    check(start_method in (None,'spawn','fork'), 'start_method must be spawn or fork')
    check(share_fixed is None or type(share_fixed) is bool, 'share_fixed must be boolean or None')
    check(isinstance(energy_options, (dict, type(None))) and
          set(settings['energy_options']) <= {'accept'} and
          settings['energy_options'].get('accept','state') in ('energy','state'),
          'Select state or energy acceptance')
    check(energy_only or not energy_options, 'Explicit acceptance requires energy_only=True')
    if start_method == 'fork':
        check('fork' in mp.get_all_start_methods() and settings['cores']==1,
              'fork needs a POSIX system and cores=1 per worker')
    method = start_method or 'spawn'
    if count > 1 and start_method is None and energy_only and _can_fork(settings['cores']):
        method = 'fork'
    shared, reason, recovery = False, 'serial', None
    if count == 1:
        method = 'serial'
        rows = _scan_chunk(chunks[0])
    else:
        plan, reason = _share_plan(frames,chunks,settings,method,share_fixed)
        if method=='fork' and not _can_fork(settings['cores']):
            if start_method=='fork':
                raise ValueError('Use spawn outside a single-threaded Linux process')
            method='spawn'
        inherited = None
        with contextlib.ExitStack() as stack:
            if plan is not None:
                try:
                    spec, inherited = _shared_arrays(stack,plan,method)
                except (OSError,MemoryError):
                    stack.close()
                    reason = 'shared memory unavailable'
                else:
                    shared = True
                    chunks = [c+(spec,) for c in chunks]
            if sys.platform=='win32':
                rows, recovery = _windows_scan(chunks)
            else:
                # A native library may have started threads during preparation.
                if method=='fork' and not _can_fork(settings['cores']):
                    if start_method=='fork':
                        raise ValueError('Native threads active. Use spawn')
                    method, shared, inherited = 'spawn', False, None
                    reason = 'native threads active'
                    chunks = [c[:4] for c in chunks]
                with ProcessPoolExecutor(max_workers=count,mp_context=mp.get_context(method),
                        initializer=_fork_init,initargs=(inherited,)) as pool:
                    rows = [r for group in pool.map(_scan_chunk,chunks) for r in group]
    check([r['index'] for r in rows]==list(range(len(frames))), 'Incomplete NEO scan')
    return dict(format='aether.neo-scan.v1',settings=settings,workers=count,requestedWorkers=workers,
                startMethod=method,sharedFixed=shared,shareReason=reason,recovery=recovery,
                reuse=reuse,points=rows,physicalConvergence='unresolved',elapsedSeconds=time.perf_counter()-start)


def neo_energy(atoms, sites, *, isotope='H', basis='6-31g', charge=0, cores=1,
               memoryMB=1024, maxCycle=100, maxSeconds=600, energy_options=None):
    """One verified molecular NEO-HF energy, without clamped observables."""
    check(isotope in ('H', 'D'), 'Select H or D')
    settings = dict(sites=list(sites), basis=basis, charge=charge, neo=True, optimize=False,
                    harmonic=False, energy_only=True, isotopes=(isotope,), maxCycle=maxCycle,
                    energy_options=dict(energy_options or {}),
                    memoryMB=memoryMB, cores=number(cores,1,64,'cores',True),
                    maxSeconds=number(maxSeconds,1,2**53-1,'maxSeconds',True))
    result = _scan_chunk(([0],settings,[atoms],False))[0]
    detail = result.pop('neo')[isotope]
    result.pop('index')
    return dict(result, **detail, isotope=isotope, physicalConvergence='unresolved')


def calculate(spec):
    """Return a JSON-compatible paired isotope study or an explicit PCET-only model."""
    start = time.perf_counter()
    check(isinstance(spec,dict) and spec.get('kind','ISOTOPE') in ('ISOTOPE','PCET'), 'Use ISOTOPE or PCET')
    kind = spec.get('kind','ISOTOPE')
    allowed = {'kind','pcet','cores','maxSeconds','memoryMB','name'}
    if kind=='ISOTOPE':
        allowed |= {'atoms','charge','multiplicity','basis','method','sites','neo','optimize','maxCycle','harmonic'}
        check(type(spec.get('harmonic',True)) is bool and (spec.get('harmonic',True) or spec.get('neo',True)),
              'Select a harmonic analysis or a paired NEO calculation')
    check(spec.keys()<=allowed,'Unexpected study option')
    check(isinstance(spec.get('name',''),str) and len(spec.get('name',''))<=160,'Invalid study name')
    check(kind=='ISOTOPE' or 'pcet' in spec,'Provide explicit PCET parameters')
    cores = number(spec.get('cores',1),1,64,'cores',True)
    seconds = number(spec.get('maxSeconds',600),1,2**53-1,'maxSeconds',True)
    warnings = []
    result = dict(format=FMT,kind=kind,warnings=warnings)
    if 'pcet' in spec:
        result['pcet'] = pcet_rate(spec['pcet'])
        if kind=='PCET':
            result.update(converged=result['pcet']['converged'],physicalConvergence='unresolved')
        warnings.extend(result['pcet']['warnings'])
    if kind=='ISOTOPE':
        from pyscf import lib
        with lib.with_omp_threads(cores):
            result.update(_molecular(spec,warnings,start+seconds))
    result['elapsedSeconds'] = time.perf_counter()-start
    if result['elapsedSeconds']>seconds:
        warnings.append('Elapsed time exceeded the requested wall time. Use the desktop supervisor for a hard limit.')
    json.dumps(result, allow_nan=False)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', nargs='?', help='Study JSON, default stdin')
    args = parser.parse_args()
    raw = Path(args.input).read_bytes() if args.input else sys.stdin.buffer.read(131073)
    check(len(raw)<=131072,'Use an input below 128 KiB')
    spec = json.loads(raw.decode('utf-8-sig'))
    check(isinstance(spec,dict),'Expected a study object')
    cores = number(spec.get('cores',1),1,64,'cores',True)
    for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key] = str(cores)
    with contextlib.redirect_stdout(sys.stderr):
        report = calculate(spec)
    print(json.dumps(report, allow_nan=False, separators=(',',':')))


if __name__=='__main__':
    try:
        main()
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)

