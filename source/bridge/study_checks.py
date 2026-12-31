"""Study boundary checks. No engine launch, calibration or solver changes.

The input checks run before spawning a local worker. Output checks only
apply to newly computed records. Screening signals are advisory and are
never a reason to discard a trajectory or terminate an SCF iteration.
"""
import errno
import math
import runpy
import subprocess
from functools import lru_cache
from pathlib import Path


class PreflightError(ValueError):
    """An invalid specification that must change before another attempt."""


@lru_cache(maxsize=3)
def _library(name):
    # Cache validator code only. Never retain a calculation or its input.
    return runpy.run_path(str(Path(__file__).with_name(name + '.py')))


def molecular_spec(q):
    """Normalize Study defaults identically before launch and in the worker."""
    defaults = dict(format='aether.pyscf.v1', engine='pyscf', name='Study',
                    task='sp', method='rhf', basis='sto-3g', cores=1,
                    memoryMB=1024, charge=0, multiplicity=1, pyscf={})
    if set(q)-set(defaults)-{'atoms', 'kind', 'maxSeconds'} or q.get('engine', 'pyscf') != 'pyscf':
        raise ValueError('Unsupported PySCF field or engine')
    if 'atoms' not in q:
        raise ValueError('Missing atoms')
    return {**defaults, **{k:v for k,v in q.items() if k not in ('kind', 'maxSeconds')}}


def _smearing_error(q):
    width = q.get('smearingHa')
    if not _number(width) or width <= 0:
        return 'Specify a finite positive smearingHa for Fermi-Dirac occupations'
    if (q.get('gradient') or q.get('optimization') is not None or 'edgeMesh' in q
            or 'translationRepeat' in q or q.get('device','cpu') != 'cpu'
            or q.get('symmetry','time-reversal') != 'time-reversal'
            or q.get('electronicSolver','auto') not in ('auto','full')
            or q.get('gammaKernel','auto') not in ('auto','reference')
            or q.get('aoMode') == 'separable' or q.get('angular') is not None
            or q.get('localBatches') or q.get('strictPanels') or q.get('experimentalFFT')
            or q.get('gridReductions','separate') != 'separate'
            or q.get('bareHydrogen') or q.get('epc','none') != 'none'):
        return 'Use smearingHa for a radial CPU single point with time reversal and full diagonalization'
    return ''


def _periodic(q):
    neo = q['kind'] == 'periodicNEO'
    cell = q['bands'] if neo else q
    if neo and isinstance(q.get('optimization'),dict) and 'stressStep' in q['optimization']:
        step=q['optimization']['stressStep']
        if not _number(step) or not 1.e-5<=step<=1.e-2:
            raise ValueError('stressStep must be an engineering strain from 1e-5 to 1e-2')
    if not isinstance(cell, dict):
        raise ValueError('Expected a crystal cell')
    if neo and 'smearingHa' in cell:
        raise ValueError('Set smearingHa at the periodicNEO job level')
    if neo and 'smearingHa' in q:
        reason = _smearing_error(q)
        if reason:
            raise ValueError(reason)
    mesh = cell.get('mesh', [1, 1, 1])
    if type(mesh) is not list or len(mesh) != 3 or any(type(x) is not int or x < 1 for x in mesh):
        raise ValueError('Specify three positive SCF mesh sizes')
    # A repeat denotes sites in the *expanded* cell. Leave expansion and
    # their index validation to prepared() and the normal periodic solver.
    if 'repeat' in cell:
        return
    if neo:
        atoms = cell['atoms']
        sites = q.get('sites', [i+1 for i,a in enumerate(atoms) if a['el']=='H'])
        if (not isinstance(sites, list) or not sites or
                not all(type(i) is int and 1 <= i <= len(atoms) and atoms[i-1]['el']=='H' for i in sites)
                or len(set(sites)) != len(sites)):
            raise ValueError('Select distinct H atoms using one-based indices')
        cell = {**cell, 'mesh':[1,1,1], 'pdos':False}
    # Other basis sets, potentials and XC formulae require a check against
    # the installed solver. Never import PySCF into a controller process.
    if (cell.get('basis','gth-szv') in ('gth-szv','gth-dzvp','gth-tzvp','gth-tzv2p')
            and cell.get('pseudo','gth-pade') in ('gth-pade','gth-pbe')
            and cell.get('xc','lda,vwn') in ('lda,vwn','pbe','hse06')):
        _library('bands')['validate'](cell)


def _molecular_neo(q):
    atoms, sites = q['atoms'], q['nuclei']
    if not isinstance(sites,list) or not 1 <= len(sites) < len(atoms):
        raise ValueError('Select quantum H or D and leave a clamped anchor')
    seen = set()
    for site in sites:
        if (not isinstance(site,dict) or set(site) != {'atom','isotope'}
                or type(site['atom']) is not int or site['isotope'] not in ('H','D')):
            raise ValueError('Use one-based atom and isotope H or D')
        i = site['atom']
        if not 1 <= i <= len(atoms) or atoms[i-1]['el'] != 'H' or i in seen:
            raise ValueError('Select distinct hydrogen atoms')
        seen.add(i)
        if (site['isotope']=='D' and q['kind'] in ('NEO-DFT','NEO-TDDFT')
                and q.get('epc') not in ('none','mass-epc17-2')):
            raise ValueError('Select epc=none or experimental mass-epc17-2 for D')


def preflight(q):
    """Raise only for deterministic errors, not solver availability or cost."""
    try:
        if q['kind'] == 'pyscf':
            _library('jobs')['validate'](molecular_spec(q))
        elif q['kind'] in ('periodicNEO', 'bands'):
            _periodic(q)
        elif q['kind'] == 'neoPair':
            _library('study_isotopes')['controls'](q,_library('theory'))
        elif q['kind'].startswith('NEO-'):
            _molecular_neo(q)
    except (KeyError, TypeError, OverflowError, IndexError, ValueError) as exc:
        raise PreflightError('Input check: '+str(exc)) from exc


def classify(error):
    """Classify conservatively. Only an actual preflight error is permanent."""
    if isinstance(error, PreflightError):
        return 'input'
    if (isinstance(error, (TimeoutError, subprocess.TimeoutExpired, MemoryError))
            or isinstance(error, OSError) and error.errno == errno.ENOSPC):
        return 'budget'
    if isinstance(error, (ConnectionError, ChildProcessError)):
        return 'retryable'
    text = str(error).lower()
    if text.startswith('input check: '):
        return 'input'
    if any(x in text for x in ('timed out', 'deadline', 'memory budget', 'worker timeout', 'no space left')):
        return 'budget'
    if any(x in text for x in ('worker exited', 'broken pipe', 'connection reset')):
        return 'retryable'
    if any(x in text for x in ('nonfinite', 'not converge', 'failed to converge', 'unconverged',
                               'branch-change', 'positivity', 'probability balance', 'singular matrix',
                               'linear dependence', 'linear dependency')):
        return 'numerical'
    if any(x in text for x in ('missing ', 'incomplete ', 'empty result', 'invalid output')):
        return 'incomplete'
    return 'unknown'


def _number(x):
    return type(x) in (float,int) and -math.inf < x < math.inf


def _vector(x, n=None):
    return (isinstance(x,list) and bool(x) and (n is None or len(x)==n)
            and all(_number(v) for v in x))


def _mass_series_error(q, r):
    """Match every reported spectrum to the actual ordered mass requests."""
    options = q.get('pyscf',{})
    requested = options.get('massSets',[])
    if not requested:
        return 'Unexpected mass series' if 'massSeries' in r else ''
    series = r.get('massSeries')
    n = len(q['atoms'])
    ref = r.get('frequencies')
    if (not isinstance(series,dict) or not _vector(ref)
            or len(ref) not in (3*n-6,3*n-5)
            or not _vector(series.get('naturalMasses'),n)
            or not all(.5<=x<=350 for x in series['naturalMasses'])
            or not isinstance(series.get('variants'),list)
            or len(series['variants'])!=len(requested)):
        return 'Missing or malformed mass series'
    def resolve(values):
        return [x or m for x,m in zip(values,series['naturalMasses'])]
    base = resolve(options.get('masses') or [0]*n)
    if not _vector(r.get('masses'),n) or r['masses']!=base:
        return 'Incorrect reference masses'
    spectra = {tuple(base):ref}
    for values,row in zip(requested,series['variants']):
        masses = resolve(values)
        if (not isinstance(row,dict) or not _vector(row.get('masses'),n)
                or row['masses']!=masses or not _vector(row.get('frequencies'),len(ref))):
            return 'Invalid isotope masses or mode count'
        f = row['frequencies']
        if (spectra.setdefault(tuple(masses),f)!=f or type(row.get('imaginaryCount'))!=int
                or row['imaginaryCount']!=sum(x<0 for x in f)):
            return 'Inconsistent isotope spectrum'
        delta = row.get('deltaZpeCm')
        if q.get('task')=='optfreq' and min(ref)>0 and min(f)>0:
            if not _number(delta) or abs(delta-.5*(math.fsum(f)-math.fsum(ref)))>1.e-9:
                return 'Incorrect harmonic ZPE difference'
        elif delta is not None or 'deltaZpeCm' not in row:
            return 'ZPE difference requires an optimized positive spectrum'
    if type(series.get('uniqueSpectra'))!=int or series['uniqueSpectra']!=len(spectra):
        return 'Invalid isotope spectrum count'
    return ''


def _rotor_record(q,r,audit):
    """Verify a paired azimuth search without inferring positive curvature."""
    try:
        pair = audit["rotorSearch"]
        orient = pair["candidates"]
        i = pair["selected"]
        options = q.get("pyscf",{})
        budget = int(options.get("optSteps",60))
        if (not isinstance(orient,list) or len(orient)!=2 or type(i) is not int or i not in (0,1)
                or type(budget) is not int or budget<48 or audit["coordinates"]!="flexible-dimer"
                or audit["metric"]!="dimer" or q["method"].lower()!="rhf"
                or sorted(a["el"] for a in q["atoms"])!=["H"]*5+["N","O"]
                or float(options.get("optGradientTol"))!=1.e-7):
            return False
        for row in orient:
            if (not all(_number(row[k]) for k in ("energyHa","forceHaBohr","seedHa"))
                    or not 0.<=row["forceHaBohr"]<=1.e-7
                    or any(type(row[k]) is not int for k in ("steps","trials","scfEvaluations"))
                    or not 0<=row["steps"]<budget//2 or row["trials"]<row["steps"]
                    or row["scfEvaluations"]-row["trials"] not in (0,1)):
                return False
        final = orient[i]
        gap = orient[1-i]["energyHa"]-final["energyHa"]
        skip = pair["discardedPrefix"]
        return (type(skip) is int and 0<=skip<=final["steps"]
                and type(pair["stepsUsed"]) is int
                and pair["stepsUsed"]==sum(c["steps"]+1 for c in orient)<=budget
                and final["steps"]+1-skip==audit["accepted"]
                and audit["evaluations"]==1+sum(c["scfEvaluations"] for c in orient)
                and audit["evaluations"]==r["execution"]["scfCalls"]
                and final["energyHa"]==r["energy"]==r["trajectory"][-1]["energy"]
                and final["forceHaBohr"]==r["maxGradientHaBohr"]
                and pair["splitHa"]==gap and gap>10*r["effectiveSCFTolerance"])
    except (TypeError,KeyError,ValueError,OverflowError,IndexError,AttributeError):
        return False


def _molecular_result(q, r):
    task = q.get('task','sp')
    if r.get('task',task) != task:
        return 'Unexpected molecular task'
    if 'energy' in r:
        if r.get('energyUnit') != 'Ha' or not _number(r['energy']):
            return 'Missing finite molecular energy in Ha'
    elif not _number(r.get('energyHa')):
        return 'Missing finite molecular energy in Ha'
    if 'energyUnit' in r and r['energyUnit'] != 'Ha':
        return 'Invalid output energy unit'
    if 'electronicSettings' in r:
        s = r['electronicSettings']
        if not isinstance(s,dict) or s.get('basis') != q.get('basis','sto-3g'):
            return 'Invalid output basis'
        if s.get('reference') != 'GHF':
            a,b = s.get('alpha'),s.get('beta')
            if (type(a) != int or type(b) != int or min(a,b)<0 or
                    a-b != q.get('multiplicity',1)-1 or a+b != r.get('electrons')):
                return 'Invalid output electron count or multiplicity'
    if 'spinSquare' in r and not _number(r['spinSquare']):
        return 'Nonfinite spin expectation'
    if 'energies' in r and not _vector(r['energies']):
        return 'Missing or nonfinite energy history'
    if 'effectiveSCFTolerance' in r:
        tol = r['effectiveSCFTolerance']
        if not _number(tol) or not 0 < tol <= q.get('pyscf',{}).get('convTol',1e-9):
            return 'Invalid output SCF tolerance'
    if task in ('opt','optfreq'):
        if r.get('optimizationConverged') is not True:
            return 'Missing optimization convergence'
        g = r.get('maxGradientHaBohr')
        if not _number(g) or not 0 <= g <= min(3e-5,q.get('pyscf',{}).get('optGradientTol',3e-5)):
            return 'Missing or unconverged optimization gradient in Ha/bohr'
        history = r.get('trajectory')
        if not isinstance(history,list) or not history or not all(
                isinstance(row,dict) and _number(row.get('energy')) and row.get('atoms') for row in history):
            return 'Incomplete optimization trajectory'
        execution = r.get('execution')
        audit = execution.get('optimization') if isinstance(execution,dict) else None
        if isinstance(audit,dict) and 'rejected' in audit:
            attempted, accepted, rejected = (audit.get(k) for k in ('evaluations','accepted','rejected'))
            if (any(type(n) != int or n < 0 for n in (attempted,accepted,rejected))
                    or accepted+1 != len(history) or attempted != len(history)+rejected):
                return 'Inconsistent optimization evaluation counts'
            if 'rotorSearch' in audit and not _rotor_record(q,r,audit):
                return 'Inconsistent paired torsion search'
    if task in ('freq','optfreq') and not _vector(r.get('frequencies')):
        return 'Missing frequencies'
    if task == 'optfreq':
        if 'modeReview' in r:
            review = r['modeReview']
            negative = [f for f in r['frequencies'] if f < 0]
            if (not negative or not isinstance(review,dict)
                    or review.get('reason') != 'imaginary-mode-review'
                    or type(review.get('imaginaryCount')) is not int
                    or review['imaginaryCount'] != len(negative)
                    or not _number(review.get('lowestCm1')) or review['lowestCm1'] != min(negative)):
                return 'Inconsistent imaginary mode record'
        branch = execution.get('uhfBranch') if isinstance(execution,dict) else None
        if isinstance(branch,dict) and 'threeCoordinate' in branch:
            # Validate the solver's continuity certificate on accepted
            # geometries only. Preserve the ordinary path for old records.
            residual = branch.get('spectrumResidual')
            gap = branch.get('minGapHa')
            excess = branch.get('maxSpinExcess')
            overlap = branch.get('minOccupiedOverlap')
            if (branch['threeCoordinate'] is not True or branch.get('analyticSpectrum') is not True
                    or branch.get('spectrumStationary') is not True
                    or not _number(residual) or not 0 <= residual <= 1.e-9
                    or type(branch.get('checked')) is not int or branch['checked'] != len(history)
                    or not _number(branch.get('acceptedForceMaxHaBohr')) or branch['acceptedForceMaxHaBohr'] != g
                    or not _number(gap) or gap < 1.e-5 or not _number(excess) or not 0 <= excess <= .1
                    or branch.get('reviewSpin') or branch.get('reviewOverlap')
                    or (len(history)>1 and (not _number(overlap) or overlap < .92))):
                return 'Inconsistent three-coordinate UHF spectrum record'
    options = q.get('pyscf',{})
    requested = options.get('hessianSCFGradTol',0)
    engine = r.get('execution')
    strict = engine.get('hessianSCF') if isinstance(engine,dict) else None
    if requested or strict is not None:
        if (not _number(requested) or not 1.e-10 <= requested <= 1.e-6
                or not isinstance(strict,dict) or 'numericalHessianAudit' not in r
                or strict.get('gradientTolerance') != requested
                or strict.get('energyTolerance') != options.get('convTol',1.e-9)
                or type(strict.get('verifiedSolves')) is not int
                or strict['verifiedSolves'] != engine.get('scfCalls')
                or not _number(strict.get('maxOrbitalGradient'))
                or not 0 <= strict['maxOrbitalGradient'] < requested
                or not _number(strict.get('maxAbsDeltaHa'))
                or not 0 <= strict['maxAbsDeltaHa'] < strict['energyTolerance']):
            return 'Missing or inconsistent final Hessian SCF checks'
        if 'internalUHF' in strict:
            stability = strict['internalUHF']
            if (not isinstance(stability,dict) or q.get('method') != 'uhf' or q.get('multiplicity') != 2
                    or type(stability.get('checked')) is not int or stability['checked'] != strict['verifiedSolves']
                    or type(stability.get('restarts')) is not int or stability['restarts'] not in (0,1)
                    or not _number(stability.get('minCurvature')) or stability['minCurvature'] < -1e-5
                    or (stability['restarts'] and (
                        not _number(stability.get('initialCurvature')) or stability['initialCurvature'] >= -1e-5
                        or not _number(stability.get('energyLoweringHa')) or stability['energyLoweringHa'] <= 0))
                    or (not stability['restarts'] and ('initialCurvature' in stability or 'energyLoweringHa' in stability))):
                return 'Invalid internal UHF Hessian stability checks'
    if 'numericalHessianAudit' in r:
        fd = r['numericalHessianAudit']
        if (task not in ('freq','optfreq') or not q.get('pyscf',{}).get('numericalHessian')
                or r.get('numericalHessian') is not True or not isinstance(fd,dict)
                or not _number(fd.get('stepBohr')) or fd['stepBohr'] <= 0
                or any(not _number(fd.get(k)) or fd[k] < 0 for k in
                       ('maxAsymmetryHaBohr2','maxTranslationDefectHaBohr2'))):
            return 'Invalid numerical Hessian diagnostic'
        evaluated, saved = fd.get('gradientEvaluations'), fd.get('symmetrySavings')
        if (type(evaluated) is not int or type(saved) is not int or evaluated < 1 or saved < 0
                or evaluated+saved != 6*len(q['atoms'])):
            return 'Inconsistent Hessian displacement counts'
        if strict:
            predicted,resets = strict.get('predicted'),strict.get('resets')
            if (type(predicted) is not int or type(resets) is not int
                    or not 0 <= resets <= predicted <= evaluated//2
                    or (predicted and not options.get('hessianPredict'))):
                return 'Inconsistent Hessian prediction counts'
            branch = strict.get('internalUHF',{})
            if any(k in branch for k in ('relativeCDIIS','displacements','minDisplacedOverlap')):
                if (branch.get('relativeCDIIS') is not True or branch['restarts']
                        or branch['minCurvature'] <= 1.e-5
                        or type(branch.get('displacements')) is not int or branch['displacements'] != evaluated
                        or not _number(branch.get('maxSpinExcess')) or not 0 <= branch['maxSpinExcess'] < .1
                        or not _number(branch.get('minDisplacedOverlap'))
                        or not .92 <= branch['minDisplacedOverlap'] <= 1.):
                    return 'Invalid UHF displacement continuity checks'
        run = r.get('execution')
        if isinstance(run,dict) and 'scfCalls' in run:
            opt = run.get('optimization')
            preceding = 1 if task == 'freq' else opt.get('evaluations') if isinstance(opt,dict) else None
            if (type(preceding) is not int or type(run['scfCalls']) is not int
                    or run['scfCalls'] != preceding+evaluated):
                return 'Inconsistent Hessian SCF count'
    series_error = _mass_series_error(q,r)
    if series_error:
        return series_error
    if task in ('tda','tddft'):
        roots = r.get('excitations')
        if not isinstance(roots,list) or not roots or not all(isinstance(row,dict) and
                _number(row.get('energyEV')) and _number(row.get('oscillatorStrength')) for row in roots):
            return 'Incomplete electronic excitations'
    if q.get('pyscf',{}).get('analyticGradient'):
        grad = r.get('gradientHaBohr')
        if not isinstance(grad,list) or len(grad)!=len(q['atoms']) or not all(_vector(row,3) for row in grad):
            return 'Missing analytical gradient in Ha/bohr'
    return ''


def _observation(q,r):
    engine = q.get('engine','reduced')
    if r.get('observationEngine') != engine:
        return 'Missing or inconsistent observation engine'
    if engine not in ('open','wave'):
        return ''
    if ((engine=='open' and q.get('refineTime')) or (engine=='wave' and 'refined' in q)):
        if r.get('converged') is not True:
            return 'Missing or failed refinement convergence'
    meta = r.get('metadata')
    if not isinstance(meta,dict):
        return 'Missing propagation metadata'
    if engine=='open':
        if not all(_number(meta.get(k)) for k in ('maxTraceError','maxHermiticityError','minEigenvalue')):
            return 'Missing density diagnostics'
        if not (0 <= meta['maxTraceError'] < 1e-8 and 0 <= meta['maxHermiticityError'] < 1e-8
                and meta['minEigenvalue'] > -1e-8):
            return 'Density matrix lost normalization or positivity'
        pop = r.get('populations')
        if not _vector(pop) or min(pop) <= -1e-8 or abs(sum(pop)-1) >= 1e-8:
            return 'Invalid output density diagonal'
    else:
        p,s = r.get('products'),r.get('survival')
        if (not isinstance(p,dict) or not all(_number(v) for v in p.values()) or not _number(s)
                or not _number(r.get('balanceError')) or not _number(meta.get('maxBalanceError'))):
            return 'Missing wavepacket probability budget'
        if (abs(s+sum(p.values())-1) >= 1e-7 or abs(r['balanceError']) >= 1e-7
                or not 0 <= meta['maxBalanceError'] < 1e-7):
            return 'Wavepacket probability balance lost'
    return ''


def _stress_proof(q,r,s):
    """Verify the axis witness against the input cell and final physical geometry."""
    maps=s.get('axisReuse',{})
    mirrors=s.get('mirrorReuse',{})
    labels=('xx','yy','zz','yz','xz','xy')
    if (not isinstance(maps,dict) or not isinstance(mirrors,dict)
            or ('axisReuse' in s and not maps) or ('mirrorReuse' in s and not mirrors)
            or set(maps).intersection(mirrors) or not (maps or mirrors)
            or set(maps)-set(labels) or set(mirrors)-{'xy','yz','xz'}
            or s['geometrySolves']!=4*(len(labels)-len(maps))-2*len(mirrors)
            or len(s['fftMesh'])!=3 or not isinstance(q,dict)):
        return False
    b=q['bands']
    atoms=r['geometry']['evaluations'][-1]['atoms']
    lattice=b['cell']
    gamma=s['mesh']==[1,1,1]
    # Reconstruct this domain independently. A reflected source may
    # feed a permutation, never count a copied shear as a second saving.
    # Reconstruct the primitive cell independently from its six nonzero
    # entries. Coordinate, grid, permutation and sign checks still follow.
    primitive=(gamma and bool(maps) and not mirrors and (q.get('optimization') or {}).get('stressStep',0)>=.0005
               and sorted(a['el'] for a in atoms)==['H','Li']
               and all(lattice[i][i]==0. for i in range(3))
               and lattice[1][0]>0. and all(lattice[i][j]==lattice[1][0]
                    for i,j in ((0,1),(0,2),(1,2),(2,0),(2,1))))
    overlap=(gamma and q.get('kineticLattice')=='overlap'
             and r['settings'].get('kineticLattice')=='overlap'
             and sorted(a['el'] for a in atoms) in (['H','H'],['H','Li'])
             and q.get('cores',2)==r['settings']['cores']==1
             and q.get('symmetry','time-reversal')==r['settings']['symmetry']=='time-reversal'
             and q.get('aoMode','auto') in ('auto','reciprocal')
             and r['settings']['bands']['mesh']==s['mesh']
             and r['settings']['toleranceHa']<=1.e-9 and q['optimization']['stressStep']<=.002
             and all(type(n) is int and n>0 and n%2==1 for n in s['fftMesh'])
             and (primitive or all(lattice[i][j]==0. for i in range(3) for j in range(3) if i!=j)))
    if (maps and mirrors and not overlap) or (gamma and
            ('kineticLattice' in q or 'kineticLattice' in r['settings']) and not overlap):
        return False
    if sorted(s['mesh'])==[1,1,2]:
        # Replay the actual sampled Gamma and face point. The single
        # coordinate transposition must fix each of them separately.
        k=s['mesh'].index(2)
        if (mirrors or len(maps)!=2 or r.get('inequivalentK')!=2
                or q.get('fftMesh')!=s['fftMesh'] or r.get('aoEvaluation')!='reciprocal'
                or not all(type(n) is int and n>0 and n%2==1 for n in s['fftMesh'])
                or q.get('toleranceHa',1.e-8)!=r['settings']['toleranceHa']
                or r['settings']['toleranceHa']>1.e-9
                or not .0005<=q['optimization']['stressStep']<=.002):
            return False
        for name in ('clamped','H','D'):
            pts=r[name]['points']
            if (len(pts)!=2 or not all(_vector(pt['k'],3) for pt in pts)
                    or any(x!=0. for x in pts[0]['k'])
                    or not math.isclose(abs(pts[1]['k'][k]),.5,rel_tol=1.e-12)
                    or any(pts[1]['k'][j]!=0. for j in range(3) if j!=k)):
                return False
    if not gamma and (sorted(s['mesh']) not in ([1,1,2],[1,1,3]) or q.get('kineticLattice')!='overlap'
            or q.get('symmetry','time-reversal')!='time-reversal' or q.get('cores',2)!=1
            or [a['el'] for a in atoms]!=['Li','H'] or q.get('sites')!=[2]
            or q.get('aoMode','auto') not in ('auto','reciprocal')
            or r['settings']['cores']!=1 or r['settings']['kineticLattice']!='overlap' or r['settings']['symmetry']!='time-reversal' or r['settings']['bands']['mesh']!=s['mesh']):
        return False
    if (len(atoms)!=2 or atoms!=r['settings']['bands']['atoms']
            or r['settings']['bands']['cell']!=lattice or b.get('mesh')!=s['mesh']
            or q.get('angular') is not None or q.get('epc','none')!='none'
            or q.get('bareHydrogen') or b.get('basis','gth-szv').strip().lower()!='gth-szv'
            or any(atom['el'] not in ('Li','H') for atom in atoms)
            or q.get('device','cpu')!='cpu' or q.get('gammaKernel','auto')!='auto'
            or q.get('electronicSolver','auto') not in ('auto','full')
            or q.get('radialMode','auto')!='auto' or q.get('pairMode','auto')!='auto'
            or any(k in q for k in ('edgeMesh','experimentalFFT','translationRepeat'))
            or b.get('pseudo','gth-pade').strip().lower()!='gth-pade'
            or b.get('xc','lda,vwn').strip().lower()!='lda,vwn'
            or not all(_number(r[k]['gapEV']) and r[k]['gapEV']>2. for k in ('clamped','H','D'))):
        return False
    # Reconstruct the reflection from the final, unrounded coordinates.
    # A sign flip changes exactly one index of each witnessed shear.
    if mirrors:
        if (not gamma or sorted(a['el'] for a in atoms) not in (['H','H'],['H','Li'])
                or q.get('cores',2)!=1 or q.get('symmetry','time-reversal')!='time-reversal'
                or q.get('aoMode','auto') not in ('auto','reciprocal')
                or r['settings']['cores']!=1 or r['settings']['symmetry']!='time-reversal'
                or r['settings']['bands']['mesh']!=s['mesh']
                or r['settings']['toleranceHa']>1.e-9 or q['optimization']['stressStep']>.002
                or any(lattice[i][j]!=0. for i in range(3) for j in range(3) if i!=j)):
            return False
        for label,c in mirrors.items():
            if c not in tuple(label) or any(a[c]!=0. for a in atoms):
                return False
            for sample in s['estimates']:
                pair=sample['energiesHa'][label]
                if pair['minus']!=pair['plus']:
                    return False
    axes='xyz'
    for dest,witness in maps.items():
        src,order=witness['source'],witness['axes']
        if (src not in labels or src in maps or labels.index(src)>=labels.index(dest)
                or not isinstance(order,str) or sorted(order)!=list(axes)):
            return False
        if ''.join(sorted(order[axes.index(c)] for c in src))!=dest:
            return False
        for i,c in enumerate(order):
            if s['fftMesh'][i]!=s['fftMesh'][axes.index(c)] or s['mesh'][i]!=s['mesh'][axes.index(c)]:
                return False
            if any(atom[c]!=atom[axes[i]] for atom in atoms):
                return False
            for j,e in enumerate(order):
                if lattice[i][j]!=lattice[axes.index(c)][axes.index(e)]:
                    return False
        for sample in s['estimates']:
            pairs=sample['energiesHa']
            if pairs[dest]!=pairs[src]:
                return False
    return True


def _gamma_bond_record(q,r):
    """Replay the initial force secant. The final position can differ."""
    import numpy as np
    try:
        g=r['geometry']
        opt=q['optimization']
        ids=opt['atoms']
        state=r[opt['isotope']]
        atoms=q['bands']['atoms']
        path=g['evaluations']
        start=g['gammaBondGradientHaBohr']
        counts=(g['steps'],g['rejectedTrials'],g['geometrySolves'])
        if (not isinstance(ids,list) or len(ids) not in (1,2) or len(ids)!=len(set(ids))
                or not all(type(i) is int and i in (1,2) for i in ids)
                or ids!=g['movableAtoms'] or g['isotope']!=opt['isotope']
                or opt.get('initialMetric')=='identity' or opt.get('trialIsotopeOnly')
                or g['initialMetric']!='inversion' or r['mesh']!=[1,1,1] or q['sites']!=[2]
                or [a['el'] for a in atoms]!=['Li','H'] or g['initial']!=atoms
                or g['initialScaleSubspace']!=('bond-secant' if len(ids)==1 else 'relative-bond-secant')
                or any(type(n) is not int or n<0 for n in counts)
                or counts[0]+counts[1]+1!=counts[2] or counts[0]>opt.get('maxSteps',15)
                or not isinstance(path,list) or len(path)!=counts[2]
                or not isinstance(start,list) or len(start)!=len(ids) or any(not _vector(v,3) for v in start)
                or path[0]['maxGradientHaBohr']!=max(abs(t) for v in start for t in v)):
            return False
        bohr=_library('bands')['BOHR_A']
        pos=np.array([[a[k] for k in 'xyz'] for a in atoms])/bohr
        lattice=np.asarray(q['bands']['cell'])/bohr
        if pos.shape!=(2,3) or lattice.shape!=(3,3):
            return False
        scale,_=_library('periodic_gradient')['_inversion_metric'](
            pos,lattice,np.asarray(ids)-1,np.asarray(start).ravel(),bond=True,rocksalt=True)
        forces=[state['gradientHaBohr'][i-1] for i in ids]
        return (scale is not None and _number(g['initialInverseScale'])
                and math.isclose(g['initialInverseScale'],scale,rel_tol=1.e-12)
                and state['gradientType']=='analytic' and all(_vector(f,3) for f in forces)
                and g['targetHaBohr']==opt['tolerance']
                and max(abs(v) for f in forces for v in f)==path[-1]['maxGradientHaBohr']<=opt['tolerance']
                and path[-1]['energyHa']==state['energyHa']
                and path[-1]['atoms']==r['settings']['bands']['atoms'])
    except (KeyError,IndexError,TypeError,AttributeError,OverflowError,ValueError,np.linalg.LinAlgError):
        return False


def _pair_axis_record(q,r):
    """Match optimized coordinates, pair metrics and final analytic forces."""
    try:
        g,opt=r['geometry'],q['optimization']
        sites=opt['atoms']
        iso=opt['isotope']
        along=g['initialInverseScale']
        frame=g['evaluations'][-1]
        state=r[iso]
        if not isinstance(sites,list) or not _number(along) or not .5<along<=1./.45:
            return False
        shared = g['initialMetric']=='mobile-pair'
        if shared != ('initialCentreScale' in g):
            return False
        if len(sites)==1:
            partners=[g['initialBondPartner']]
            scales=[g['initialTransverseScale']]
            if (g['initialMetric']!='pair-axis' or 'initialBondPartners' in g
                    or 'initialTransverseScales' in g):
                return False
        elif len(sites)==2:
            partners=g['initialBondPartners']
            if ('initialBondPartner' in g or not isinstance(partners,list) or len(partners)!=2
                    or g['initial']!=q['bands']['atoms']):
                return False
            if shared:
                scales=[g['initialTransverseScale']]*2
                centre=g['initialCentreScale']
                if (partners!=sites[::-1] or sites[0]==sites[1] or 'initialTransverseScales' in g
                        or not _number(centre) or not _number(scales[0])
                        or centre!=2*scales[0] or along>.5/.45):
                    return False
            else:
                scales=g['initialTransverseScales']
                if (g['initialMetric']!='pair-axes' or 'initialTransverseScale' in g
                        or not _vector(scales,2) or sorted(sites+partners)!=[1,2,3,4]):
                    return False
            counts=(g['steps'],g['rejectedTrials'],g['geometrySolves'])
            if (any(type(n) is not int or n<0 for n in counts)
                    or counts[0]+counts[1]+1!=counts[2]):
                return False
            # Check assignments and transverse/radial curvature ratios against
            # the original periodic positions, even across cell boundaries.
            import numpy as np
            bohr=_library('bands')['BOHR_A']
            pos=np.array([[a[k] for k in 'xyz'] for a in q['bands']['atoms']])/bohr
            lattice=np.asarray(q['bands']['cell'])/bohr
            if lattice.shape!=(3,3) or pos.shape!=(4,3):
                return False
            axis=_library('periodic_gradient')['_hydrogen_axis']
            for site,j,bend in zip(sites,partners,scales):
                bond=axis(pos,lattice,site-1)
                if (bond is None or bond[0]+1!=j or not math.isclose(
                        bend,6*along*float(bond[1]@bond[1]),rel_tol=1.e-12)):
                    return False
        else:
            return False
        forces=[state['gradientHaBohr'][i-1] for i in sites]
        return ('initialMetric' not in opt and not opt.get('trialIsotopeOnly') and r['mesh']==[1,1,1]
                and len(q['bands']['atoms'])==4 and all(a['el']=='H' for a in q['bands']['atoms'])
                and sorted(q['sites'])==[1,2,3,4] and iso==g['isotope'] and sites==g['movableAtoms']
                and all(type(i) is int and 1<=i<=4 for i in sites+partners)
                and (shared or not set(sites).intersection(partners))
                and all(_number(a) and along<a and 1.25**2-1.e-10<=a/(6*along)<=1.9**2+1.e-10
                        for a in scales)
                and g['geometrySolves']==len(g['evaluations']) and 0<=g['steps']<=opt.get('maxSteps',15)
                and g['targetHaBohr']==opt['tolerance'] and state['gradientType']=='analytic'
                and all(_vector(f,3) for f in forces)
                and max(abs(v) for f in forces for v in f)==frame['maxGradientHaBohr']<=opt['tolerance']
                and frame['energyHa']==state['energyHa']
                and frame['atoms']==r['settings']['bands']['atoms'])
    except (AttributeError, IndexError, KeyError, TypeError, ValueError, OverflowError):
        return False


def _face_search_history(q,r):
    g,opt,b=r['geometry'],q['optimization'],q['bands']
    rows,history=g['faceSearch'],g['evaluations']
    cell=b['cell']
    if (not isinstance(rows,list) or not 0<len(rows)<=len(history)
            or 'initialMetric' in opt or opt.get('trialIsotopeOnly')
            or g['initialMetric'] not in ('identity','inversion') or opt['atoms']!=[2] or g['movableAtoms']!=[2]
            or opt['isotope']!=g['isotope'] or g['targetHaBohr']!=opt.get('tolerance',1.e-4)
            or r['fftMesh']!=q['fftMesh'] or len(set(r['fftMesh']))!=1
            or min(r['fftMesh'])<51 or r['fftMesh'][0]%2!=1
            or q.get('kineticLattice')!='overlap' or r['settings'].get('kineticLattice')!='overlap'
            or r['settings']['toleranceHa']!=q.get('toleranceHa') or q['toleranceHa']!=1.e-10
            or r['mesh']!=b['mesh'] or sorted(r['mesh'])!=[1,1,2] or r['inequivalentK']!=2
            or cell!=r['settings']['bands']['cell'] or cell[0][1]<=0.
            or any(cell[i][j]!=(cell[0][1] if i!=j else 0.) for i in range(3) for j in range(3))
            or g['geometrySolves']!=len(history) or history[-1]['atoms']!=r['settings']['bands']['atoms']):
        return False
    pair=''.join(c for c,n in zip('xyz',r['mesh']) if n==1)
    i,j=map('xyz'.index,pair)
    if (g['initial']!=b['atoms'] or [a['el'] for a in b['atoms']]!=['Li','H']
            or any(a[pair[0]]!=a[pair[1]] for a in b['atoms'])):
        return False
    for n,row in enumerate(rows,1):
        frame=history[n-1]
        if (type(row['evaluation']) is not int or row['evaluation']!=n or row['axes']!=pair
                or [a['el'] for a in frame['atoms']]!=['Li','H']
                or any(a[pair[0]]!=a[pair[1]] for a in frame['atoms'])):
            return False
        for k in ('clamped','H','D'):
            forces=row['gradientHaBohr'][k]
            if (len(forces)!=2 or any(not _vector(v,3) or abs(v[i]-v[j])>1.e-12 for v in forces)
                    or (k==g['isotope'] and max(map(abs,forces[1]))!=frame['maxGradientHaBohr'])
                    or (n==len(history) and forces!=r[k]['gradientHaBohr'])):
                return False
    if g['initialMetric']=='inversion':
        # Reconstruct the initial metric from the unmodified paired forces
        # and exact input, never from a fitted endpoint or a saved scale.
        import numpy as np
        if (g.get('initialScaleSubspace')!='bond-secant' or 'measuredInverseScale' in g
                or opt.get('maxSteps',15)<6 or g['targetHaBohr']>1.e-6
                or not _number(g['initialInverseScale']) or len(history)<2
                or not all(type(g[key]) is int and g[key]>=0 for key in ('steps','rejectedTrials','geometrySolves'))
                or g['steps']>opt.get('maxSteps',15)
                or g['steps']+g['rejectedTrials']+1!=len(history)):
            return False
        bohr=_library('bands')['BOHR_A']
        xyz=np.asarray([[a[c] for c in 'xyz'] for a in b['atoms']],dtype=float)/bohr
        grad=np.array(rows[0]['gradientHaBohr'][g['isotope']][1],dtype=float)
        grad[i]=grad[j]=grad[i] if abs(grad[i])>=abs(grad[j]) else grad[j]
        if not 1.e-4<np.linalg.norm(grad)<=.05:
            return False
        try:
            scale,metric=_library('periodic_gradient')['_bond_metric'](
                xyz,np.asarray(cell)/bohr,np.array([1]),grad,rocksalt=True)
            if scale is None or not math.isclose(scale,g['initialInverseScale'],rel_tol=1.e-12):
                return False
            eig=np.linalg.eigvalsh(metric)
        except np.linalg.LinAlgError:
            return False
        if not (eig[0]>=.1 and eig[-1]<=300. and np.linalg.norm(metric@grad)<=.1):
            return False
        if (history[-1]['energyHa']!=r[g['isotope']]['energyHa']
                or history[0]['atoms']!=[dict(el=a['el'],**dict(zip('xyz',v.tolist())))
                                         for a,v in zip(b['atoms'],xyz*bohr)]):
            return False
    elif 'initialScaleSubspace' in g or g['initialInverseScale']!=1.:
        return False
    final=max(map(abs,r[g['isotope']]['gradientHaBohr'][1]))
    return final==history[-1]['maxGradientHaBohr'] and final<=g['targetHaBohr']


def _axis_search_history(q,r):
    """Require exact axes and only roundoff-sized derivative spread."""
    g, opt=r['geometry'], q['optimization']
    rows, history=g['axisSearch'], g['evaluations']
    cell=q['bands']['cell']
    if (not isinstance(rows,list) or not rows or 'initialMetric' in opt
            or opt.get('trialIsotopeOnly') or g['initialMetric']!='identity'
            or len(opt['atoms'])!=1 or opt['atoms']!=g['movableAtoms']
            or opt['isotope']!=g['isotope'] or g['targetHaBohr']!=opt.get('tolerance',1.e-4)
            or r['fftMesh']!=q['fftMesh'] or len(set(r['fftMesh']))!=1
            or q.get('kineticLattice')!='overlap' or r['settings'].get('kineticLattice')!='overlap'
            or r['settings']['toleranceHa']!=q.get('toleranceHa')
            or not (q['toleranceHa']==1.e-9 or
                    (q['toleranceHa']==1.e-10 and max(q['fftMesh'])<55))
            or r['mesh']!=[1,1,1]
            or cell!=r['settings']['bands']['cell'] or cell[0][1]<=0.
            or any(cell[i][j]!=(cell[0][1] if i!=j else 0.) for i in range(3) for j in range(3))
            or g['geometrySolves']!=len(history) or history[-1]['atoms']!=r['settings']['bands']['atoms']):
        return False
    last=0
    for row in rows:
        i,force=row['evaluation'],row['gradientHaBohr']
        if (type(i) is not int or not last<i<=len(history) or not _vector(force,3)
                or max(map(abs,force))!=history[i-1]['maxGradientHaBohr']
                or history[i-1]['maxGradientHaBohr']<=g['targetHaBohr']):
            return False
        sites=history[i-1]['atoms']
        if 'axes' in row:
            pair=row['axes']
            if (pair not in ('xy','xz','yz') or q['toleranceHa']!=1.e-10
                    or max(force)-min(force)<=1.e-12 or not sites):
                return False
            left,right=pair
            if (any(a[left]!=a[right] for a in sites)
                    or all(a['x']==a['y']==a['z'] for a in sites)
                    or not 0.<abs(force['xyz'.index(left)]-force['xyz'.index(right)])<=1.e-12):
                return False
        elif (not 0.<max(force)-min(force)<=1.e-12
              or any(not a['x']==a['y']==a['z'] for a in sites)):
            return False
        last=i
    final=max(abs(v) for i in opt['atoms'] for v in r[g['isotope']]['gradientHaBohr'][i-1])
    return final==history[-1]['maxGradientHaBohr'] and final<=g['targetHaBohr']


def _plane_history(q,r):
    """An exact plane at each recorded evaluation, with only roundoff removed."""
    g=r['geometry']
    opt=q['optimization']
    rows=g['planeSearch']
    history=g['evaluations']
    if (not isinstance(rows,list) or not rows or opt.get('trialIsotopeOnly')
            or 'initialMetric' in opt or g['initialMetric']!='identity'
            or len(opt['atoms'])!=1 or opt['atoms']!=g['movableAtoms']
            or opt['isotope']!=g['isotope'] or g['targetHaBohr']!=opt.get('tolerance',1.e-4)
            or r['fftMesh']!=q.get('fftMesh') or r['mesh']!=[1,1,1]
            or q.get('kineticLattice')!='overlap' or r['settings'].get('kineticLattice')!='overlap'
            or q['bands']['cell']!=r['settings']['bands']['cell']
            or any(q['bands']['cell'][i][j]!=0. for i in range(3) for j in range(3) if i!=j)
            or any(n%2!=1 for n in r['fftMesh'])
            or g['geometrySolves']!=len(history) or history[-1]['atoms']!=r['settings']['bands']['atoms']):
        return False
    seen=set()
    for row in rows:
        i,c,force=row['evaluation'],row['axis'],row['forceHaBohr']
        if (type(i) is not int or not 1<=i<=len(history) or c not in ('x','y','z')
                or (i,c) in seen or not _number(force) or not 0.<abs(force)<=1.e-12
                or history[i-1]['maxGradientHaBohr']<=g['targetHaBohr']
                or any(a[c]!=0. for a in history[i-1]['atoms'])):
            return False
        seen.add((i,c))
    final=max(abs(v) for i in opt['atoms'] for v in r[g['isotope']]['gradientHaBohr'][i-1])
    return final==history[-1]['maxGradientHaBohr'] and final<=g['targetHaBohr']


def _stress_error(step,r,q=None):
    """Reconstruct the two fixed-cell strain derivatives from all 24 energy records."""
    try:
        s=r['stress']
        g=r.get('geometry',{})
        if (('faceSearch' in g or (sorted(r['mesh'])==[1,1,2] and g.get('initialMetric')=='inversion'
                and 'initialMetric' not in q['optimization'])) and not _face_search_history(q,r)):
            return 'Invalid two-point search history'
        if 'axisSearch' in r.get('geometry',{}) and not _axis_search_history(q,r):
            return 'Invalid axis search history'
        if 'planeSearch' in r.get('geometry',{}) and not _plane_history(q,r):
            return 'Inconsistent periodic plane search'
        reused='axisReuse' in s or 'mirrorReuse' in s
        if reused and not _stress_proof(q,r,s):
            return 'Inconsistent stress axis reuse'
        if (type(s['geometrySolves']) is not int or (not reused and s['geometrySolves']!=24)
                or s['fixedFractionalPositions'] is not True
                or s['tensilePositive'] is not True or s['mesh']!=r['mesh'] or s['fftMesh']!=r['fftMesh']
                or len(s['estimates'])!=2 or not _number(s['volumeA3']) or s['volumeA3']<=0):
            return 'Inconsistent strain sampling'
        # A consistently rescaled volume, tensor and pressure can pass
        # every energy derivative check. Anchor the normalization to the
        # input lattice, which is fixed throughout this relaxation.
        if q is not None:
            import numpy as np
            lattice=q['bands']['cell']
            if (len(lattice)!=3 or not all(_vector(row,3) for row in lattice)
                    or not math.isclose(s['volumeA3'],abs(float(np.linalg.det(lattice))),rel_tol=1.e-12)):
                return 'Stress volume does not match the input cell in angstrom cubed'
        # Axis aliases copy energies without SCF work. Each independent
        # probe must supply at least one cycle per electronic state.
        for key in ('clamped','H','D'):
            cycles=s['scfCycles'][key]
            if type(cycles) is not int or cycles<s['geometrySolves']:
                return 'Inconsistent stress SCF cycle count'
        factor=27.211386245981*160.2176634/s['volumeA3']
        for key in ('clamped','H','D'):
            prior=None
            for sample,h in zip(s['estimates'],(step,step/2)):
                matrix=sample['tensorGPa'][key]
                if sample['step']!=h or len(matrix)!=3 or not all(_vector(row,3) for row in matrix):
                    return 'Missing finite stress tensor'
                for i in range(3):
                    for j in range(i,3):
                        pair=sample['energiesHa']['xyz'[i]+'xyz'[j]]
                        a,b=pair['plus'][key],pair['minus'][key]
                        if not _number(a) or not _number(b) or matrix[i][j]!=matrix[j][i] or not math.isclose(
                                matrix[i][j],(a-b)*factor/(2*h),abs_tol=1.e-10,rel_tol=1.e-12):
                            return 'Inconsistent energy derivative in stress tensor'
                if prior is not None:
                    delta=max(abs(v-w) for x,y in zip(prior,matrix) for v,w in zip(x,y))
                prior=matrix
            pressure=-sum(matrix[i][i] for i in range(3))/3
            if (s['tensorGPa'][key]!=matrix or not _number(s['pressureGPa'][key])
                    or not math.isclose(s['pressureGPa'][key],pressure,abs_tol=1.e-10,rel_tol=1.e-12)
                    or s['maxStepDifferenceGPa'][key]!=delta):
                return 'Inconsistent pressure or stress step difference'
    except (KeyError,IndexError,AttributeError,TypeError,ValueError,OverflowError,ZeroDivisionError):
        return 'Incomplete periodic stress output'
    return ''


def _metal_mesh(points, mesh, weights, state, width, count):
    """Reconstruct time-reversal weights and audit the *full* mesh independently."""
    nk = math.prod(mesh)
    if not isinstance(points,list) or len(points) != nk:
        return 'Missing full k mesh'
    ev = _library('bands')['HA_EV']
    mu = state['chemicalPotentialHa']
    seen, stars, representatives = set(), {}, {}
    total = entropy = 0.
    bands = None
    for point in points:
        if not isinstance(point,dict) or not _vector(point.get('k'),3):
            return 'Invalid k point'
        coords = [x*n for x,n in zip(point['k'],mesh)]
        if any(not math.isfinite(x) or abs(x-round(x)) > 1.e-8 for x in coords):
            return 'Point outside requested k mesh'
        key = tuple(round(x)%n for x,n in zip(coords,mesh))
        if key in seen:
            return 'Repeated k point'
        seen.add(key)
        star = min(key,tuple((-x)%n for x,n in zip(key,mesh)))
        eps, occ = point.get('energiesEV'), point.get('occupations')
        if not _vector(eps,bands) or not _vector(occ,len(eps)) or count >= 2*len(eps):
            return 'Invalid band or occupation array'
        bands = len(eps)
        if star in stars and stars[star] != (eps,occ):
            return 'Inconsistent time-reversed k points'
        index = representatives.setdefault(star, len(representatives))
        if type(point.get('representativeIndex')) is not int or point['representativeIndex'] != index:
            return 'Inconsistent representative index'
        stars[star] = (eps,occ)
        for value,f in zip(eps,occ):
            energy = value/ev
            x = (energy-mu)/width
            tail = math.exp(-abs(x))
            expected = 2*(tail if x > 0 else 1.)/(1.+tail)
            # The eigenvalues were converted to eV for storage. At a narrow
            # width, a single ULP in that conversion can affect occupations.
            tol = 1.e-9 + (2*math.ulp(energy)+math.ulp(mu))/width
            if not 0 <= f <= 2 or abs(f-expected) > tol:
                return 'Inconsistent Fermi-Dirac occupation or chemical potential'
            total += f
            for p in (f/2,1-f/2):
                if p:
                    entropy -= 2*p*math.log(p)
    # An orbit has size one iff every component is its own negative.
    if len(stars) != len(weights) or any(
            abs(w*nk - (1 if all(2*x%n == 0 for x,n in zip(k,mesh)) else 2)) > 1.e-10
            for w,k in zip(weights,stars)):
        return 'Inconsistent irreducible k weights'
    if abs(total/nk-state['occupationElectrons']) > 1.e-8:
        return 'Inconsistent k-averaged electron count'
    if not math.isclose(entropy/nk,state['entropyKb'],abs_tol=1.e-8,rel_tol=1.e-10):
        return 'Inconsistent occupation entropy'
    return ''


def _metal_result(q,r):
    reason = _smearing_error(q)
    if reason:
        return reason
    width = q['smearingHa']
    count, weights = r.get('electronCount'), r.get('kWeights')
    if not isinstance(q.get('bands'),dict):
        return 'Missing periodic input cell'
    mesh = q['bands'].get('mesh',[2,2,2])
    settings = r.get('settings')
    if (r.get('occupationModel') != 'fermi-dirac' or r.get('kind') != 'periodicNEO'
            or r.get('format') != 'aether.periodic-neo.v1'
            or not isinstance(settings,dict) or not _number(settings.get('smearingHa'))
            or settings['smearingHa'] != width or type(count) is not int or count <= 0
            or not _vector(mesh,3) or any(type(n) is not int or n < 1 for n in mesh)
            or r.get('physicalConvergence') != 'unresolved' or r.get('mesh') != mesh
            or not _vector(weights) or type(r.get('inequivalentK')) is not int or r['inequivalentK'] != len(weights)
            or any(key in r for key in ('gapEV','gapChangeMeV','deltaGapMeV','edgeCheck'))):
        return 'Invalid Fermi-Dirac model, mesh or gap metadata'
    fields = ('energyHa','freeEnergyHa','entropyKb','chemicalPotentialHa','occupationElectrons')
    for label in ('clamped','H','D'):
        state = r.get(label)
        if (not isinstance(state,dict) or 'gapEV' in state or 'gapChangeMeV' in state
                or not _number(state.get('electrons')) or abs(state['electrons']-count) >= .002
                or not isinstance(state.get('trace'),list) or not state['trace']):
            return 'Invalid Fermi-Dirac state or density integral for '+label
        sites = state.get('sites')
        expected = [] if label == 'clamped' else q.get('sites')
        if (not isinstance(sites,list) or not all(isinstance(site,dict) for site in sites)
                or [site.get('atom') for site in sites] != expected
                or any(not _number(site.get('normalization')) or abs(site['normalization']-1)>=1.e-8
                       or not _number(site.get('rmsA')) or site['rmsA']<=0 for site in sites)
                or not _number(state.get('nuclearResidualHa')) or not 0<=state['nuclearResidualHa']<1.e-8):
            return 'Inconsistent nuclear site or stationarity for '+label
        for step in state['trace']:
            if (not isinstance(step,dict) or not all(_number(step.get(k)) for k in fields)
                    or step['entropyKb'] < 0 or abs(step['occupationElectrons']-count) > 1.e-8
                    or not math.isclose(step['energyHa']-width*step['entropyKb'],step['freeEnergyHa'],
                                        rel_tol=1.e-12,abs_tol=1.e-11)):
                return 'Inconsistent SCF electron count or free energy for '+label
        if not all(_number(state.get(k)) and state[k] == state['trace'][-1][k] for k in fields):
            return 'Inconsistent final Fermi-Dirac SCF step for '+label
        tol = q.get('toleranceHa',1.e-8)
        trace = state['trace']
        if (not _number(tol) or not 1.e-11<=tol<=1.e-5 or len(trace)<2
                or not _number(trace[-1].get('residualHa')) or not 0<=trace[-1]['residualHa']<10*tol
                or any(abs(trace[-1][k]-trace[-2][k])>=tol for k in ('energyHa','freeEnergyHa'))):
            return 'Unresolved SCF or free energy for '+label
        reason = _metal_mesh(state.get('points'),mesh,weights,state,width,count)
        if reason:
            return label+': '+reason
    if (not _number(r.get('deltaFreeEnergyHa')) or not math.isclose(
            r['D']['freeEnergyHa']-r['H']['freeEnergyHa'],r['deltaFreeEnergyHa'],
            rel_tol=1.e-12,abs_tol=1.e-11)):
        return 'Inconsistent periodic D-H free energy difference'
    return ''


def rejection(q,r):
    """Validate the requested output shape, keeping existing exclusions intact."""
    if not isinstance(r,dict) or not r:
        return 'Empty result or invalid output type'
    kind = q['kind']
    if not r.keys() - {'kind','format','status','converged','engine','warnings','wallSeconds'}:
        return 'Missing calculation payload'
    if r.get('converged') is False or r.get('status') in ('failed','unconverged','unresolved','invalid'):
        return ''  # existing Study exclusion policy retains this evidence
    if kind in ('pyscf','orca','psi4','periodicNEO','bands') or kind.startswith('NEO-'):
        if r.get('converged') is not True:
            return 'Missing explicit solver convergence'
    if kind=='pyscf':
        return _molecular_result(q,r)
    if kind=='neoPair':
        try:_library('study_isotopes')['verify'](q,r)
        except (TypeError,KeyError,ValueError) as e:return 'Invalid paired NEO result: '+str(e)
    if kind in ('orca','psi4','bands','IR','NMR') or kind.startswith('NEO-'):
        if not _number(r.get('energyHa')):
            return 'Missing finite energyHa'
    if kind.startswith('NEO-') and (q.get('gradient') or q.get('neoOptimize')):
        grad = r.get('gradientHaBohr')
        if not isinstance(grad,list) or len(grad)!=len(q['atoms']) or not all(_vector(row,3) for row in grad):
            return 'Missing NEO gradient in Ha/bohr'
        if q.get('neoOptimize') and r.get('neoOptimized') is not True:
            return 'Missing NEO optimized geometry'
        largest = max(abs(x) for row in grad for x in row)
        tolerance = q.get('neoGradientTol',3.e-5)
        if 'neoGradientTol' in q:
            reported = r.get('neoGeometry')
            if (kind != 'NEO-HF' or not q.get('neoOptimize') or not _number(tolerance)
                    or not 3.e-7 <= tolerance <= 3.e-5 or not isinstance(reported,dict)
                    or reported.get('toleranceHaBohr') != tolerance):
                return 'Inconsistent NEO optimization gradient tolerance'
        if q.get('neoOptimize') and largest > tolerance:
            return 'NEO optimization exceeds the gradient tolerance'
        info = r.get('neoGeometry')
        if isinstance(info,dict) and ('displacedEvaluations' in info or 'rejectedEvaluations' in info):
            frames = info.get('frames')
            if (not isinstance(frames,list) or not frames or not isinstance(frames[-1],dict)
                    or frames[-1].get('energyHa') != r['energyHa']
                    or frames[-1].get('atoms') != r.get('atoms')
                    or frames[-1].get('maxGradientHaBohr') != largest
                    or r.get('maxGradientHaBohr') != largest):
                return 'Inconsistent final NEO geometry or gradient'
            keys = ('evaluations','displacedEvaluations','rejectedEvaluations','acceptedSteps')
            if (not all(type(info.get(k)) is int and info[k]>=0 for k in keys)
                    or info['acceptedSteps']+1 != len(frames)
                    or info['displacedEvaluations']%2
                    or (r.get('gradientType')=='analytic' and info['displacedEvaluations'])
                    or info['evaluations'] != len(frames)+info['displacedEvaluations']+info['rejectedEvaluations']):
                return 'Inconsistent NEO evaluation counts'
    if kind=='periodicNEO':
        if 'smearingHa' in q or r.get('occupationModel') == 'fermi-dirac':
            return _metal_result(q,r)
        for tag in ('H','D'):
            pair = r.get(tag)
            if not isinstance(pair,dict) or not all(_number(pair.get(k)) for k in ('gapEV','energyHa')):
                return 'Missing periodic isotope energies or gaps'
        if not _number(r.get('deltaGapMeV')):
            return 'Missing periodic isotope shift'
        if q.get('optimization') and (not isinstance(r.get('geometry'),dict)
                                      or r['geometry'].get('converged') is not True):
            return 'Missing or failed periodic geometry convergence'
        g=r.get('geometry')
        if (isinstance(g,dict) and (g.get('initialMetric') in ('pair-axis','pair-axes','mobile-pair')
                or 'initialCentreScale' in g
                or 'initialBondPartners' in g or 'initialTransverseScales' in g
                or 'initialTransverseScale' in g or 'initialBondPartner' in g)
                and not _pair_axis_record(q,r)):
            return 'Inconsistent periodic pair-axis relaxation'
        if (isinstance(g,dict) and ('gammaBondGradientHaBohr' in g
                or r.get('mesh')==[1,1,1] and g.get('initialScaleSubspace') in ('bond-secant','relative-bond-secant')
                and [a.get('el') for a in (q.get('bands') or {}).get('atoms',[]) if isinstance(a,dict)]==['Li','H'])
                and not _gamma_bond_record(q,r)):
            return 'Inconsistent Gamma relative force secant'
        if 'stressStep' in (q.get('optimization') or {}):
            return _stress_error(q['optimization']['stressStep'],r,q)
    if kind=='quantumObservation':
        return _observation(q,r)
    if kind in ('IR','NMR'):
        records,key = ('modes','frequency') if kind=='IR' else ('shieldings','sigma')
        rows = r.get(records)
        if not isinstance(rows,list) or not rows or not all(
                isinstance(row,dict) and _number(row.get(key)) for row in rows):
            return 'Incomplete '+kind+' output'
    return ''


def observe(q,r):
    """Record only. Physical convergence and root character need independent checks."""
    if not isinstance(r,dict):
        return []
    notes = []
    if q['kind']=='pyscf':
        s = (q.get('multiplicity',1)-1)/2
        value = r.get('spinSquare')
        if _number(value) and abs(value-s*(s+1)) > 0.1:
            notes.append('spin-expectation-review')
        variants = r.get('massSeries',{}).get('variants',[]) if isinstance(r.get('massSeries'),dict) else []
        if ((_vector(r.get('frequencies')) and min(r['frequencies'])<0)
                or isinstance(variants,list) and any(isinstance(row,dict) and
                    _vector(row.get('frequencies')) and min(row['frequencies'])<0 for row in variants)):
            notes.append('imaginary-mode-review')
        execution = r.get('execution')
        report = execution.get('aether') if isinstance(execution,dict) else None
        if not isinstance(report,dict):
            report = {}
        warnings = report.get('warnings')
        spin_mode = execution.get('rhfToUhf') if isinstance(execution,dict) else None
        if isinstance(spin_mode,dict) and spin_mode.get('review') is True:
            notes.append('rhf-spin-stability-review')
        branch = ((execution.get('formylBranch') or execution.get('vinylBranch')
                   or execution.get('diazenylBranch') or execution.get('uksBranch')
                   or execution.get('uhfBranch'))
                  if isinstance(execution,dict) else None)
        if (isinstance(branch,dict) and _number(branch.get('maxSpinExcess'))
                and branch['maxSpinExcess'] > .1 and 'spin-expectation-review' not in notes):
            notes.append('spin-expectation-review')
        if (isinstance(branch,dict) and _number(branch.get('minGapHa'))
                and branch['minGapHa'] < 1.e-5):
            notes.append('small-orbital-gap-review')
        if ((isinstance(warnings,list) and 'branch-change' in warnings)
                or (isinstance(branch,dict) and branch.get('reviewOverlap') is True)):
            notes.append('branch-change-review')
        trace = report.get('trace')
        for record in trace[-5:] if isinstance(trace,list) else ():
            if isinstance(record,dict) and record.get('phase') in ('diverging','oscillating','stalled'):
                notes.append('scf-'+record['phase'])
        if isinstance(r.get('stability'),dict) and r['stability'].get('internal') is False:
            notes.append('unstable-reference-review')
    elif q['kind']=='quantumObservation' and q.get('engine') in ('open','wave'):
        if r.get('converged') is None:
            notes.append('unverified-refinement')
        meta = r.get('metadata')
        if q.get('engine')=='wave' and isinstance(meta,dict):
            # A boundary population alone does not prove reflection.
            for key,code in [('maxEdgePopulation','domain'),('maxHighKPopulation','resolution')]:
                if _number(meta.get(key)) and meta[key] > .01:
                    notes.append('wave-'+code+'-review')
    elif q['kind']=='periodicNEO' and min(q['bands'].get('mesh',[1,1,1])) == 1:
        notes.append('check-kpoint-refinement')
    return list(dict.fromkeys(notes))
