"""Offline predicate and independent PySCF comparison for strict ORCA inputs.

No ORCA input is rewritten. Passing the predicate permits only a numerical
cross-check. It never certifies that the two programs implement the same model.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np


def _parse(text):
    if not isinstance(text,str) or not text.isascii() or len(text)>1048576:
        raise ValueError('Expected ASCII ORCA source of at most 1 MiB')
    here = Path(__file__).resolve()
    parser = here.with_name('orca-native.js')
    if not parser.is_file():
        parser = here.parents[1]/'src/orca-native.js'
    node = shutil.which('node')
    if not parser.is_file() or not node:
        raise RuntimeError('The local Aether ORCA parser and Node.js are required')
    # Fixed parser and arguments. No command, file name, option or module
    # path can be supplied by the deck. Only the input pipe carries source.
    script = """const parser = require(process.argv[1]);
    const text = require('node:fs').readFileSync(0,'ascii');
    const d = parser.parse(text);
    if (d.safe && parser.write(d)!==text) process.exit(1);
    delete d.source;
    process.stdout.write(JSON.stringify(d));"""
    env = {k:v for k,v in os.environ.items() if k.upper() in
           {'SYSTEMROOT','WINDIR','TEMP','TMP','PATH','LANG','LC_ALL'}}
    result = subprocess.run([node,'-e',script,str(parser)],input=text.encode('ascii'),
                            stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15,env=env,
                            cwd=parser.parent,shell=False)
    if result.returncode:
        raise RuntimeError('ORCA source could not be validated by the local parser')
    return json.loads(result.stdout)


def _sha(value):
    return hashlib.sha256(json.dumps(value,allow_nan=False,separators=(',',':'),
                                    sort_keys=True).encode()).hexdigest()


def _definition(entry):
    from pyscf import gto
    item = entry['orbital']
    if 'shells' in item:
        return [['SPDFGHI'.index(s['angular']),
                 *[[p['exponent'],p['coefficient']] for p in s['primitives']]]
                for s in item['shells']]
    # The generic PySCF loader can interpret basis names as file paths.
    # Restrict resolution to an installed, named library data file.
    tag = gto.basis._format_basis_name(item['name'])
    tag = {'631g(d)':'631g*','631g(d,p)':'631g**'}.get(tag,tag)
    alias = gto.basis.ALIAS.get(tag)
    if not isinstance(alias,str) or not alias.endswith('.dat'):
        raise ValueError('No built-in PySCF data file for this orbital basis')
    directory = Path(gto.basis.__file__).resolve().parent
    file = (directory/alias).resolve()
    if directory not in file.parents or not file.is_file():
        raise ValueError('Missing local PySCF basis data')
    return gto.basis.parse_nwchem.load(str(file), entry['el'], optimize=False)


def _orbital_basis(d, expected):
    from pyscf import gto
    if len(d['atoms'])>128:
        raise ValueError('Offline basis checks currently support up to 128 centres')
    atoms, basis, assignments = [],{},[]
    size = 0
    for entry in d['basis']['assignments']:
        i, el = entry['index'],entry['el']
        label = el+str(i)
        atom = d['atoms'][i]
        atoms.append((label, [atom[k] for k in ('x','y','z')]))
        shells = _definition(entry)
        if not shells:
            raise ValueError('Missing element in local basis table')
        count = sum((2*s[0]+1)*(len(s[-1])-1) for s in shells)
        size += count
        if size>2048:
            raise ValueError('Basis exceeds local overlap audit limit')
        assignments.append(dict(atom=i,element=el,nao=count,
                                name=entry['orbital'].get('name','explicit'),
                                shellSHA256=_sha(shells)))
        basis[label] = shells
    mol = gto.M(atom=atoms,unit='Angstrom',basis=basis,cart=False,charge=d['charge'],
                spin=d['multiplicity']-1,verbose=0,parse_arg=False)
    if size!=mol.nao_nr() or d['electrons']!=mol.nelectron:
        raise ValueError('Electron count or AO dimension changed during conversion')
    by_atom = np.diff(mol.aoslice_by_atom()[:,2:4],axis=1).ravel().tolist()
    if by_atom != [row['nao'] for row in assignments]:
        raise ValueError('AO assignment changed during conversion')
    shells = [[mol.bas_atom(i),mol.bas_angular(i),mol.bas_exp(i).tolist(),
               mol._libcint_ctr_coeff(i).tolist()] for i in range(mol.nbas)]
    overlap = mol.intor_symmetric('int1e_ovlp')
    if not np.isfinite(overlap).all():
        raise ValueError('Invalid basis normalization')
    spectrum = np.linalg.eigvalsh(overlap)
    basis_report = dict(nao=size, expected=expected,
                        countMatches=None if expected is None else expected==size,
                        spherical=True, assignments=assignments, normalizedShellSHA256=_sha(shells),
                        minOverlapEigenvalue=float(spectrum[0]),
                        normalization='PySCF normalized contractions in libcint AO order',
                        orcaNormalizationVerified=False,
                        auxiliaryRequested=bool(d['options'].get('autoAux')) or any(
                            e['jfit'] or e['cfit'] for e in d['basis']['assignments']))
    return mol,basis_report


def _xc(method):
    from pyscf.dft import libxc
    name = method.upper()
    result = dict(method=method,libxcVersion=libxc.__version__,libxcComponents=None,
                  hybridFraction=None,orcaDefinitionVerified=False)
    if name=='HF':
        result.update(hybridFraction=1.,libxcComponents=[])
    elif name in ('PBE0','HYB_GGA_XC_PBEH','HYB_GGA_XC_BHANDH','HYB_GGA_XC_BHANDHLYP'):
        _, components = libxc.parse_xc(name)
        result.update(hybridFraction=float(libxc.hybrid_coeff(name)),
                      libxcComponents=[[int(index),float(factor)] for index,factor in components])
    return result


def _review(text, expected_ao):
    if expected_ao is not None and (type(expected_ao) is not int or expected_ao<=0):
        raise ValueError('Expected a positive AO count')
    d = _parse(text)
    blocked = []
    result = dict(safeNative=d['safe'], allowed=False, blocked=blocked, basis=None, xc=None,
                  inputSHA256=hashlib.sha256(text.encode('ascii')).hexdigest(),
                  scope='Independent PySCF comparison only. ORCA equivalence unverified.')
    if not d['safe']:
        blocked.extend(d['issues'])
        return result,None
    import pyscf
    result.update(pyscfVersion=pyscf.__version__, xc=_xc(d['method']),
                  electrons=d['electrons'],reference=d['reference'],charge=d['charge'],
                  multiplicity=d['multiplicity'],task=d['task'],solvation=d['solvation'],
                  scf=d['blocks'].get('scf',{}))
    # Allowlist the *entire* input, even controls that might seem harmless.
    if d['method'].upper()!='HF' or d['reference'] not in (None,'RHF') or d['multiplicity']!=1:
        blocked.append('Only singlet restricted HF is implemented')
    if d['task'] not in ('sp','engrad'):
        blocked.append('Only SP or EnGrad is implemented')
    for key,val in d['options'].items():
        if key in ('reference','method','orbital','task','units'):
            continue
        if (key,val.lower() if isinstance(val,str) else val) in [('fit','nori'),('symmetry','nosym')]:
            continue
        blocked.append('Unsupported option '+key)
    blocked.extend('Unsupported block %'+k for k in d['blocks'] if k!='basis')
    if d['maxcore'] is not None or d['files']:
        blocked.append('Explicit memory or auxiliary input files require ORCA')
    mol = None
    try:
        mol, b = _orbital_basis(d,expected_ao)
        result['basis'] = b
        if b['countMatches'] is False:
            blocked.append('Reference AO dimension differs')
        if b['minOverlapEigenvalue'] <= 1e-8:
            blocked.append('Near linear dependence. No basis functions were removed')
        if b['auxiliaryRequested']:
            blocked.append('Auxiliary basis matching is unavailable')
        if d['electrons']>2*b['nao']:
            blocked.append('More electrons than orbital capacity')
        if b['nao']>128:
            blocked.append('Independent validation runs are limited to 128 AOs')
    except (RuntimeError,ValueError,KeyError,TypeError,IndexError,np.linalg.LinAlgError):
        blocked.append('Unable to validate the assigned local orbital basis')
    result['allowed'] = not blocked
    return result,mol


def audit(text, expected_ao=None):
    """Read-only JSON-compatible report. No SCF, output files, or network."""
    return _review(text,expected_ao)[0]


def calculate(text, expected_ao=None):
    """Perform an independent small RHF check. The caller selects this route explicitly."""
    report, mol = _review(text,expected_ao)
    if not report['allowed']:
        raise ValueError('Keep ORCA Native. '+'; '.join(report['blocked']))
    from pyscf import scf,lib
    with lib.with_omp_threads(1):
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1e-12
        mf.conv_tol_grad = 1e-9
        mf.max_cycle = 100
        mf.direct_scf_tol = 1e-14
        energy = float(mf.kernel())
        if not mf.converged or not np.isfinite(energy):
            raise RuntimeError('RHF did not converge')
        residual = float(np.linalg.norm(mf.get_grad(mf.mo_coeff,mf.mo_occ)))
        if not np.isfinite(residual) or residual > mf.conv_tol_grad:
            raise RuntimeError('RHF residual failed independent check')
        if mf.mo_coeff.shape[1] != report['basis']['nao']:
            raise RuntimeError('Unexpected orbital removal')
        report.update(energyHa=energy,scfConverged=True,orbitalGradientNorm=residual,
                      scfLimits=dict(energyHa=mf.conv_tol,gradient=mf.conv_tol_grad,
                                     maxIterations=mf.max_cycle,directSCF=mf.direct_scf_tol),
                      stabilityVerified=False,targetStateVerified=False,engine='PySCF/RHF')
        if report['task']=='engrad':
            g=mf.nuc_grad_method().kernel()
            if not np.isfinite(g).all():
                raise RuntimeError('Invalid gradient')
            report['gradientHaPerBohr']=g.tolist()
    return report
