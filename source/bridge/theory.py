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


def validate_input(s, advanced=False):
    common_neo={'neoGradientTol','gradientSymmetry','nuclearBasis','optimizeNuclearBasis','gradient','neoOptimize'}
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
            if 'neoGradientTol' in s:
                tol = s['neoGradientTol']
                check(kind == 'NEO-HF' and s.get('neoOptimize')
                      and type(tol) in (int,float) and 3.e-7 <= tol <= 3.e-5,
                      'neoGradientTol requires a NEO-HF optimization and 3e-7 to 3e-5 Ha/bohr')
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
                check(s.get('neoDftSolver','auto') in ('auto','standard','semi'),'Invalid neoDftSolver')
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
    check(method in choices,'Choose '+', '.join(choices).upper()+' for '+kind)
    check((kind=='NEO-HF' and basis in ('cc-pvtz','cc-pvqz','cc-pv5z','aug-cc-pvtz','aug-cc-pvqz')) or basis in ('sto-3g','3-21g','6-31g','6-31g*','6-31g**','def2-svp','cc-pvdz','def2-tzvp'),
          'Unsupported orbital basis for spectra')
    cores, memory = s.get('cores',1), s.get('memoryMB',512)
    check(type(cores) is int and 1 <= cores <= 64 and type(memory) is int and 256 <= memory <= 65536,
          'Check CPU and memory limits')
    return kind,atoms,charge,method,basis,cores,memory,limits


def _ir_curvature(mf, response):
    """Jacobian of F_vo in the reference frame, used only as a preconditioner."""
    import numpy as np
    if 'orbitals' not in response:
        return None
    occ = mf.mo_occ > 0
    co, cv = mf.mo_coeff[:,occ], mf.mo_coeff[:,~occ]
    no, nv = co.shape[1], cv.shape[1]
    size = no*nv
    if (size>64 or mf.mol.nao>24 or mf.mo_coeff.shape[1]!=mf.mol.nao
            or len(mf.grids.weights)*8*(16+2*size)>.3*mf.max_memory*1.e6):
        return None
    # Orbital-major, then occupied index. Closed-shell spin factor 2.
    dm = 2*np.einsum('pa,qi->aipq',cv,co).reshape(size,mf.mol.nao,mf.mol.nao)
    dm = dm + dm.transpose(0,2,1)
    v = mf.gen_response(hermi=1)(dm)
    h = (cv.T @ v @ co).reshape(size,size).T
    gaps = mf.mo_energy[~occ,None]-mf.mo_energy[None,occ]
    h += np.diag(gaps.ravel())
    if (not np.isfinite(h).all() or abs(h-h.T).max()>1.e-9
            or np.linalg.eigvalsh(h)[0]<.05):
        return None
    return co, cv, h


def _ir_correct(mf, delta, first, curvature, numerical):
    """Solve each displaced closed-shell state with full new integrals and XC."""
    import numpy as np
    co, cv, h = curvature
    no = co.shape[1]
    correction = sum(np.einsum('x,xpi->pi', u, block)
                     for u,block in zip(delta,first))
    if np.linalg.norm(correction) >= .02*np.linalg.norm(co):
        return None
    s = mf.get_ovlp()
    core = mf.get_hcore()
    if not np.linalg.eigvalsh(s)[0]>1.e-6:
        return None
    def orthogonal(frame):
        return np.linalg.solve(np.linalg.cholesky(frame.T@s@frame),frame.T).T
    frame = orthogonal(np.column_stack((co+correction,cv)))
    initial = frame[:,:no]
    old, norm = None, np.inf
    cache = numerical['GridCache'](mf)
    original = mf._numint
    mf._numint = cache.ni
    try:
        for iteration in range(5):
            c, a = frame[:,:no], frame[:,no:]
            dm = 2*(c@c.T)
            v = mf.get_veff(mf.mol,dm)
            f = core+v
            energy = float(mf.energy_tot(dm,core,v))
            g = (a.T@f@c).ravel()
            residual = 2*np.linalg.norm(g)
            if not np.isfinite(energy) or not np.isfinite(residual):
                return None
            if old is not None and abs(energy-old)<mf.conv_tol and residual<1.e-11:
                # Require an isolated Aufbau solution and no change of branch.
                eps = np.linalg.eigvalsh(frame.T@f@frame)
                filled = np.linalg.eigvalsh(c.T@f@c)
                if (eps[no]-eps[no-1]<.05 or abs(eps[:no]-filled).max()>1.e-10
                        or np.linalg.svd(initial.T@s@c,compute_uv=False).min()<.999):
                    return None
                dipole = mf.dip_moment(dm=dm,unit='AU',verbose=0)
                if (not np.isfinite(dipole).all() or not np.isfinite(eps).all()
                        or abs(frame.T@s@frame-np.eye(frame.shape[1])).max()>1.e-10
                        or abs(np.einsum('ij,ji',dm,s)-mf.mol.nelectron)>1.e-9):
                    return None
                return dict(dipole=dipole,
                            cycles=iteration+1,energy=energy,residual=float(residual),
                            gap=float(eps[no]-eps[no-1]),grid=len(mf.grids.weights))
            if residual>norm and residual>1.e-11:
                return None
            step = np.linalg.solve(h,-g).reshape(a.shape[1],no)
            if np.linalg.norm(step)>.001:
                return None
            frame = orthogonal(np.column_stack((c+a@step,a-c@step.T)))
            old, norm = energy, residual
        return None
    finally:
        mf._numint = original
        cache.release()



def calculate(s, advanced=False, *, _paired=False):
    kind,atoms,charge,method,basis,cores,memory,limits=validate_input(s,advanced)
    if _paired:
        check(kind in ('NEO-HF','NEO-DFT') and not any(s.get(t) for t in
              ('gradient','optimize','neoOptimize','optimizeNuclearBasis'))
              and all(n['isotope']=='H' for n in s['nuclei'])
              and s.get('epc','none' if kind=='NEO-HF' else None) in ('none','mass-epc17-2'),
              'Expected a static H/D-compatible NEO reference')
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
    # Ground state, optical response and displacements share code only.
    # Reproject the atomic MINAO density for each fresh neutral geometry.
    numerical=jobs['_molecular_scf']()
    grid_kernel=numerical['grid_kernel']
    def solve(m, dm0=None):
        mf = scf.RHF(m) if method=='rhf' else dft.RKS(m, xc=method)
        # Displaced solves receive the reference density directly in memory.
        mf.chkfile = None
        mf.conv_tol = 1e-11
        mf.max_cycle = 100
        jobs['_declare_scf_defaults'](mf,True)
        if dm0 is None and not m.charge:
            dm0=numerical['_indexed_minao'](mf)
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
        if _paired:
            # Share the converged clamped reference and its mass-independent
            # core only within this call. Do not seed a different isotope
            # with a possibly different electronic state.
            shared={}
            pair={}
            for tag in ('H','D'):
                entry=dict(s,nuclei=[dict(site,isotope=tag) for site in s['nuclei']])
                shared.pop('lastElectronic',None)
                pair[tag]=specs['mean_field'](mol,mf,entry,_pair=shared)
            return pair
        script = 'multicomponent.py' if kind.startswith('NEO') else {'DeltaSCF':'photophysics.py','TDA':'excited_path.py'}[kind]
        if s.get('gradient') or s.get('neoOptimize'):
            script='neo_geometry.py'
        hooks = {'jobs':jobs} if kind in ('TDA','DeltaSCF') else {}
        result = _engine(script)['calculate'](mol,mf,s,**hooks)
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
        # For a single diatomic mode the response setup can outweigh
        # the savings. Retain the ordinary path unless explicitly enabled.
        policy = os.getenv('AETHER_IR_PREDICT','auto').lower()
        predict = (method != 'rhf' and mol.nao<=24 and mol.natm<=6
                   and (mol.natm>=3 or policy=='on') and policy not in ('off','false','0'))
        response = dict(predictRKS=predict)
        vib = jobs['vibration'](mf, dict(numericalHessian=False, masses=None, ri=False), solve,
                                dipole_response=response if (method=='rhf' or predict) else None)
        jac = response.get('jacobian')
        # Normal coordinate in bohr sqrt(u), dipoles in e bohr. Integrated intensity in km/mol.
        coeff = Avogadro*pi*elementary_charge**2/(3*c**2*4*pi*epsilon_0*atomic_mass*1000)
        step = None
        if jac is None:
            step, xyz, dm = .002, mol.atom_coords(), mf.make_rdm1()
        # The RKS Hessian omits moving-grid response. Its orbital
        # derivatives are useful seeds only. Rebuild the XC quadrature
        # and the entire Fock operator at each displaced geometry.
        failures = (np.linalg.LinAlgError, MemoryError, NotImplementedError, FloatingPointError)
        try:
            curvature = _ir_curvature(mf,response)
        except failures:
            curvature = None
        counts = dict(solvedPairs=0, fallbackPairs=0, maxResidualHa=0., acceptedFockBuilds=0)
        def dip(delta):
            m = mol.set_geom_(xyz + delta, unit='Bohr', inplace=False)
            return np.asarray(solve(m, dm)[0].dip_moment(unit='AU',verbose=0))
        def difference(delta):
            if curvature is not None:
                pair = []
                for shift in (delta,-delta):
                    m = mol.set_geom_(xyz+shift,unit='Bohr',inplace=False)
                    displaced = dft.RKS(m, xc=method)
                    displaced.chkfile = None
                    displaced.conv_tol = 1.e-11
                    jobs['_declare_scf_defaults'](displaced,True)
                    try:
                        value = _ir_correct(displaced,shift,response['orbitals'],curvature,numerical)
                    except failures:
                        value = None
                    if value is None:
                        break
                    pair.append(value)
                if len(pair)==2:
                    counts['solvedPairs'] += 1
                    counts['acceptedFockBuilds'] += sum(v['cycles'] for v in pair)
                    counts['maxResidualHa'] = max(counts['maxResidualHa'],*(v['residual'] for v in pair))
                    return (pair[0]['dipole']-pair[1]['dipole'])/(2*step)
                # Keep both signs on the same convergence policy.
                counts['fallbackPairs'] += 1
            return (dip(delta)-dip(-delta))/(2*step)
        for mode in vib['modes']:
            v = np.asarray(mode['displacements']).reshape(-1,3)/math.sqrt(mode['reducedMass'])
            d = v.ravel() @ jac if jac is not None else difference(step*v)
            mode.update(intensity=float(coeff*np.dot(d,d)))
        if curvature is not None:
            out['dipoleSCF'] = counts
        if any(m['frequency'] < 0 for m in vib['modes']):
            out['warnings'].append('Imaginary modes present. Verify the stationary point.')
        if method != 'rhf':
            out['warnings'].append('DFT Hessian uses the PySCF default XC grid response setting.')
        out.update(property='Harmonic cm^-1, integrated IR km/mol', modes=vib['modes'],
                   masses=vib['masses'], dipoleStep=step, intensityFactor=coeff,
                   dipoleDerivative='analytic-CPHF' if step is None else 'central-normal')
    return out


if __name__ == '__main__':
    try:
        with contextlib.redirect_stdout(sys.stderr):
            result = calculate(json.load(sys.stdin), advanced=sys.argv[1:]==['--quantum'])
        print(json.dumps(result, allow_nan=False))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
