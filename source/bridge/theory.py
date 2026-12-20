"""Small closed-shell spectra for the local Aether bridge. JSON in/out."""
import contextlib
from functools import lru_cache
from importlib import import_module
import json
import math
import os
from pathlib import Path
import runpy
import sys


@lru_cache(maxsize=8)
def _engine(filename):
    """Load a trusted sibling once. No geometry, job or SCF data is cached."""
    if __package__:
        return vars(import_module('.'+Path(filename).stem,__package__))
    return runpy.run_path(str(Path(__file__).with_name(filename)))


# Keep the Study help and the input validator on the same method limits.
NEO_LIMITS = {kind: dict(maxNuclei=sites, maxAtoms=48 if large else 24, maxElectronicAO=320 if large else 80)
              for kind, sites, large in (
                  ('NEO-HF',8,True), ('NEO-DFT',4,True), ('NEO-TDDFT',4,True),
                  ('NEO-FCI',2,False), ('NEO-CASCI',2,False), ('NEO-CASSCF',1,False),
                  ('NEO-MP2',8,False), ('NEO-CCSD',8,False), ('NEO-CCSD(T)',8,False))}


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def calculate(s, advanced=False):
    common_neo={'gradientSymmetry','nuclearBasis','optimizeNuclearBasis','gradient','neoOptimize'}
    extra=common_neo|{'nuclearMixer','nuclei','maxCycle','occupied','virtual','roots','root','track','steps','epc','activeElectrons','activeOrbitals','ccVirtuals','responseSolver','neoDftSolver'} if advanced else set()
    check(isinstance(s, dict) and set(s) <= extra | {
        'atoms','kind','name','charge','multiplicity','method','basis','optimize',
        'maxSeconds','memoryMB','cores'}, 'Unknown spectrum option')
    kind, atoms = s.get('kind'), s.get('atoms')
    check(kind in ((*NEO_LIMITS,'DeltaSCF','TDA') if advanced else ('NMR','IR')), 'Unknown calculation type')
    if advanced:
        for k,default,lo,hi in [('maxCycle',80,2,200),('occupied',0,0,160),('virtual',0,0,160),
                                 ('roots',3,1,12),('root',1,1,12),('steps',15,1,60)]:
            if k in s:
                check(type(s[k]) is int and lo<=s[k]<=hi,'Invalid '+k)
        if kind.startswith('NEO'):
            for key in ('gradient','neoOptimize','gradientSymmetry','optimizeNuclearBasis'):
                check(type(s.get(key,False)) is bool,'Expected boolean '+key)
            if 'gradientSymmetry' in s:
                check(s.get('gradient') or s.get('neoOptimize'), 'gradientSymmetry requires a derivative request')
            check(not (s.get('optimizeNuclearBasis') and (s.get('gradient') or s.get('neoOptimize'))),
                  'Optimize the nuclear basis separately and use the resulting exponents for geometry calculations')
            check(not (kind=='NEO-TDDFT' and (s.get('gradient') or s.get('neoOptimize'))),
                  'NEO-TDDFT gradients are unavailable')
            check(s.get('responseSolver','auto') in ('auto','iterative','direct','mo'),'Invalid response solver')
            if 'ccVirtuals' in s:
                cap=s['ccVirtuals']
                check(isinstance(cap,dict) and 0<len(cap)<=2 and set(cap)<={'electronic','nuclear'} and
                      all(type(v) is int and v>0 for v in cap.values()),'Specify positive integer ccVirtuals.electronic or ccVirtuals.nuclear')
            max_sites=NEO_LIMITS[kind]['maxNuclei']
            check(isinstance(s.get('nuclei'),list) and 1<=len(s['nuclei'])<=max_sites,
                  f'{kind} requires at least one selected H/D and supports up to {max_sites}')
            if kind in ('NEO-CASCI','NEO-FCI','NEO-TDDFT'):s.setdefault('roots',3)
            if kind in ('NEO-CASCI','NEO-CASSCF'):
                check(all(type(s.get(key,2)) is int for key in ('activeElectrons','activeOrbitals')),
                      'Use integer activeElectrons and activeOrbitals')
            if kind in ('NEO-DFT','NEO-TDDFT'):
                check(s.get('neoDftSolver','standard') in ('standard','semi'),'Invalid neoDftSolver')
                functional=s.get('epc','epc17-2')
                check(functional in ('none','epc17-2','epc17-1','mass-epc17-2'),'Unsupported electron–proton correlation functional')
                check(len(s['nuclei'])<=4 and all(isinstance(q,dict) and
                      (functional in ('none','mass-epc17-2') or q.get('isotope')=='H') for q in s['nuclei']),
                      'Select epc=none or experimental mass-epc17-2 for D.')
        if 'track' in s:
            check(type(s['track']) is bool,'Use a boolean for track')
        check(s.get('nuclearMixer','projected') in ('projected','damped'),'Invalid nuclearMixer')
        extra_allowed={'NEO-HF':{'nuclei','maxCycle','nuclearMixer'},'NEO-DFT':{'nuclei','maxCycle','epc'},'NEO-FCI':{'nuclei','maxCycle','roots'},
            'NEO-MP2':{'nuclei','maxCycle'},'NEO-CCSD':{'nuclei','maxCycle'},'NEO-CCSD(T)':{'nuclei','maxCycle'},
            'NEO-CASCI':{'nuclei','maxCycle','activeElectrons','activeOrbitals','roots'},
            'NEO-CASSCF':{'nuclei','maxCycle','activeElectrons','activeOrbitals'},
            'NEO-TDDFT':{'nuclei','maxCycle','roots','epc'},'DeltaSCF':{'occupied','virtual','roots','maxCycle'},
            'TDA':{'root','roots','steps','track'}}[kind]
        if kind.startswith('NEO'):
            extra_allowed |= common_neo
            if kind in ('NEO-DFT','NEO-TDDFT'):extra_allowed.add('neoDftSolver')
            if kind=='NEO-TDDFT':extra_allowed.add('responseSolver')
            if kind.startswith('NEO-CC'):extra_allowed.add('ccVirtuals')
            if s.get('neoOptimize'):extra_allowed.add('steps')
        check(not (set(s)&extra-extra_allowed),'Option does not apply to this method')
    limits=NEO_LIMITS.get(kind,{})
    atom_limit=limits.get('maxAtoms',24)
    check(isinstance(atoms, list) and 2 <= len(atoms) <= atom_limit, f'Expected 2 to {atom_limit} atoms')
    check(isinstance(s.get('name',''), str) and len(s.get('name','')) < 200, 'Invalid name')
    check(type(s.get('optimize', False)) is bool, 'Use a boolean for optimize')
    for a in atoms:
        check(isinstance(a,dict) and a.get('el') in 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split()
              and all(type(a.get(k)) in (int,float) and abs(a[k]) < 10000 for k in 'xyz'),
              'Use elements H through Ar and finite Cartesian coordinates in angstrom')
    charge = s.get('charge', 0)
    check(type(charge) is int and abs(charge) <= 5 and s.get('multiplicity',1) == 1,
          'Only closed-shell singlets with charge -5 to +5 are supported')
    method, basis = s.get('method','pbe0' if kind in ('NEO-DFT','NEO-TDDFT') else 'rhf').lower(), s.get('basis','sto-3g').lower()
    allowed = {'NEO-DFT':('b3lyp','pbe0'),'NEO-TDDFT':('b3lyp','pbe0'),'IR':('rhf','b3lyp','pbe0'),'TDA':('rhf','b3lyp','pbe0')}
    choices=allowed.get(kind,('rhf',))
    check(method in choices,'Choose '+', '.join(choices)+' for '+kind)
    check((kind=='NEO-HF' and basis in ('cc-pvtz','cc-pvqz','cc-pv5z','aug-cc-pvtz','aug-cc-pvqz')) or basis in ('sto-3g','3-21g','6-31g','6-31g*','6-31g**','def2-svp','cc-pvdz','def2-tzvp'),
          'Unsupported orbital basis for spectra')
    cores, memory = s.get('cores',1), s.get('memoryMB',512)
    check(type(cores) is int and 1 <= cores <= 64 and type(memory) is int and 256 <= memory <= 65536,
          'Check CPU and memory limits')
    for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key] = str(cores)
    import numpy as np
    from pyscf import gto, scf, dft, lib, __version__
    from scipy.constants import Avogadro, c, epsilon_0, elementary_charge, atomic_mass, pi
    lib.num_threads(cores)
    mol = gto.M(atom=[(a['el'], tuple(a[k] for k in 'xyz')) for a in atoms],
                charge=charge, spin=0, basis=basis, unit='Angstrom', verbose=0, max_memory=memory)
    ao_limit=limits.get('maxElectronicAO',80 if advanced else 160)
    check(0 < mol.nelectron < 2*mol.nao and mol.nao <= ao_limit, f'Use virtual orbitals and up to {ao_limit} AOs')
    check(np.min(gto.inter_distance(mol) + np.eye(mol.natm)*100) > .45, 'Check overlapping atoms')
    jobs = _engine('jobs.py')

    if advanced:
        if kind.startswith('NEO'):
            q = len(s['nuclei'])
            specs=_engine('multicomponent.py')
            specs['preflight'](mol,s,q,memory)
    if method!='rhf':
        grid_kernel=_engine('aether_scf.py')['grid_kernel']
    def solve(m, dm0=None):
        mf = scf.RHF(m) if method=='rhf' else dft.RKS(m, xc=method)
        # Displaced solves receive the reference density directly in memory.
        mf.chkfile = None
        mf.conv_tol = 1e-11
        mf.max_cycle = 100
        if method=='rhf':
            if advanced and kind=='NEO-HF':
                specs['prepare_packed'](mf,s)
            mf.kernel(dm0=dm0)
        else:
            grid_kernel(mf,dm0=dm0)
        check(mf.converged, 'SCF failed to converge')
        return mf, mf.e_tot

    optimized = s.get('optimize',False)
    if optimized:
        mf, frames, maxgrad, _ = jobs['optimize'](mol, solve, 60)
        mol = mf.mol
    else:
        mf, _ = solve(mol)
        maxgrad = None if advanced else float(np.max(np.abs(mf.nuc_grad_method().kernel())))
    out = dict(format='aether.spectra.v1', kind=kind, name=s.get('name',''),
               atoms=jobs['geometry'](mol), method=method.upper()+'/'+basis,
               engine='PySCF '+__version__, charge=charge, multiplicity=1,
               optimized=optimized, maxGradientHaBohr=maxgrad, energyHa=float(mf.e_tot),
               modes=[], shieldings=[], warnings=[])
    if advanced:
        script = 'multicomponent.py' if kind.startswith('NEO') else {'DeltaSCF':'photophysics.py','TDA':'excited_path.py'}[kind]
        if s.get('gradient') or s.get('neoOptimize'):
            script='neo_geometry.py'
        result = _engine(script)['calculate'](mol,mf,s)
        out.update(result)
        out.update(format='aether.quantum-study.v1',basis=basis,referenceMethod=method.upper())
        return out
    if maxgrad > 3e-5 and kind=='IR':
        out['warnings'].append('Geometry is not stationary. Optimize before interpreting harmonic modes.')
    if kind=='NMR':
        nmr = _engine('prop_nmr_rhf.py')['NMR'](mf)
        nmr.gauge_orig = None
        nmr.cphf = True
        sigma = np.asarray(nmr.kernel())
        check(sigma.shape==(mol.natm,3,3) and np.isfinite(sigma).all(), 'Invalid GIAO shielding tensor')
        out.update(property='GIAO RHF isotropic shielding in ppm, no reference applied',
                   shieldings=[dict(atom=i+1, el=a['el'], sigma=float(t.trace()/3), tensor=t.tolist())
                               for i,(a,t) in enumerate(zip(atoms,sigma))])
    else:
        vib = jobs['vibration'](mf, dict(numericalHessian=False, masses=None, ri=False), solve)
        # Normal coordinate in bohr sqrt(u), dipoles in e bohr. Integrated intensity in km/mol.
        coeff = Avogadro*pi*elementary_charge**2/(3*c**2*4*pi*epsilon_0*atomic_mass*1000)
        step, xyz, dm = .002, mol.atom_coords(), mf.make_rdm1()
        def dip(delta):
            m = mol.set_geom_(xyz + delta, unit='Bohr', inplace=False)
            return np.asarray(solve(m, dm)[0].dip_moment(unit='AU',verbose=0))
        for mode in vib['modes']:
            v = np.asarray(mode['displacements']).reshape(-1,3)/math.sqrt(mode['reducedMass'])
            d = (dip(step*v)-dip(-step*v))/(2*step)
            mode.update(intensity=float(coeff*np.dot(d,d)))
        if any(m['frequency'] < 0 for m in vib['modes']):
            out['warnings'].append('Imaginary modes present. Verify the stationary point.')
        if method != 'rhf':
            out['warnings'].append('DFT Hessian uses the PySCF default XC grid response setting.')
        out.update(property='Harmonic cm^-1, integrated IR km/mol', modes=vib['modes'],
                   masses=vib['masses'], dipoleStep=step, intensityFactor=coeff)
    return out


if __name__ == '__main__':
    try:
        with contextlib.redirect_stdout(sys.stderr):
            result = calculate(json.load(sys.stdin), advanced=sys.argv[1:]==['--quantum'])
        print(json.dumps(result, allow_nan=False))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
