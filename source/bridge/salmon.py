"""SALMON v2.3 namelists and text results. Only main() may launch a local binary."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


ELEMENTS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
            "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm "
            "Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No "
            "Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()
COMMON = {'kind', 'name', 'task', 'periodic', 'coordinates', 'atoms', 'cellA', 'grid', 'kgrid', 'dc',
          'pseudos', 'xc', 'nstates', 'nscf', 'threshold', 'temperatureK'}
RT = {'steps', 'dtFs', 'polarization'}
TASKS = {'dft': set(), 'tddft_response': RT | {'deEV', 'nenergy'},
         'tddft_pulse': RT | {'photonEV', 'durationFs', 'intensityWcm2'}}
NUM = r'([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eEdD][+-]?\d+)?)'


def check(ok, message):
    if not ok:
        raise ValueError(message)


def filename(value):
    check(isinstance(value, str) and re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9._-]{0,126}', value)
          and not value.endswith('.') and not re.match(r'(?i)^(con|nul|prn|aux|com\d|lpt\d)(\.|$)', value),
          'Use a plain file name without a path')
    return value


def finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def pos(x, label, integer=False):
    check(finite(x) and x > 0 and (not integer or type(x) is int and x < 2**31),
          'Check ' + label + (' (positive integer)' if integer else ' (positive)'))
    return x


def vec(x, label, integer=False):
    check(isinstance(x, list) and len(x) == 3, 'Provide three components for ' + label)
    return [pos(v, label, integer) for v in x]


def fmt(v):
    if isinstance(v, (list, tuple)):
        return ', '.join(map(fmt, v))
    if isinstance(v, str):
        return "'" + v + "'"
    if isinstance(v, int):
        return str(v)
    return repr(v).replace('e', 'd')


def block(name, fields):
    return '&' + name + '\n' + ''.join('  ' + k + ' = ' + fmt(v) + '\n' for k, v in fields.items()) + '/\n'


def divide_and_conquer(s, out, grid, cell, system, threshold):
    """SALMON v2.3.0, one rank per fragment. Keep total and fragment grids distinct."""
    dc = s['dc']
    check(isinstance(dc, dict), 'dc must contain the fragment and buffer settings')
    check(system['yn_periodic'] == 'y' and s.get('kgrid', [1]*3) == [1]*3,
          'DC-DFT requires an orthorhombic periodic Γ-point cell')
    allowed = {'fragments', 'buffer', 'fragmentStates', 'lcfo', 'refine', 'temperatureK', 'xi'}
    lcfo = dc.get('lcfo', True)
    refine = dc.get('refine', False)
    check(type(lcfo) is bool and type(refine) is bool and (lcfo or not refine), 'Refinement requires LCFO')
    check(s.get('task', 'dft') == 'dft' or refine, 'Use dc.refine=true for real-time calculations')
    fragments = vec(dc.get('fragments'), 'dc.fragments', True)
    ranks = math.prod(fragments)
    check(2 <= ranks <= 999999, 'Provide multiple fragments within SALMON’s six-digit directory indexing')
    check(all(n % f == 0 for n, f in zip(grid, fragments)), 'grid must be divisible by fragments along each axis')
    core = [n // f for n, f in zip(grid, fragments)]
    buf = dc.get('buffer')
    check(isinstance(buf, list) and len(buf) == 3 and
          all(type(b) is int and 0 <= b <= n for b, n in zip(buf, core)), 'Use buffer widths from zero to core size in grid points')
    local = [n + 2*b for n, b in zip(core, buf)]
    check(min(local) >= 8 and min(core) >= 4, 'Increase the grid for the finite-difference stencil')
    nf = pos(dc.get('fragmentStates'), 'dc.fragmentStates', True)
    check(nf <= math.prod(local), 'More fragment states than real-space points')
    # Each periodic image is included exactly when its coordinate lies in the
    # half-open extended fragment box used in init_fragment (dcdft.f90).
    counts = {}
    for _, *xyz in s['atoms']:
        if s.get('coordinates') != 'fractional':
            xyz = [x/a for x, a in zip(xyz, cell)]
        ranges = []
        for x, f, b, m in zip(xyz, fragments, buf, core):
            c = x*f
            ranges.append([j % f for j in range(math.floor(c)-1, math.floor(c)+2)
                           if j-b/m <= c < j+1+b/m])
        for point in itertools.product(*ranges):
            counts[point] = counts.get(point, 0) + 1
    check(len(counts) == ranks, 'Empty buffered fragment. Change buffer or decomposition.')
    min_states = (system['nelec'] * max(counts.values()) // system['natom'] + 1) // 2
    check(nf >= min_states, f'Increase dc.fragmentStates to at least {min_states} for initial populations')
    temperature = dc.get('temperatureK', 300)
    check(finite(temperature) and temperature >= 0, 'Check dc.temperatureK')
    system['temperature_k'] = temperature
    settings = {'num_fragment': fragments, 'num_rgrid_buffer': buf, 'nproc_rgrid_tot': fragments,
                'nstate_frag': nf, 'yn_dc_lcfo': 'y' if lcfo else 'n'}
    if 'xi' in dc:
        check(finite(dc['xi']), 'Invalid dc.xi')
        settings['xi_dc'] = dc['xi']
    if lcfo:
        check(ranks * nf >= system['nstate'], 'Insufficient fragment states for LCFO')
        solver = dc.get('solver', 'lapack')
        allowed.update({'solver', 'lambdaCut', 'energyCutEV'})
        check(solver in ('lapack', 'eigenexa', 'chefsi'), 'Unknown LCFO solver')
        lam = pos(dc.get('lambdaCut', 1e-3), 'dc.lambdaCut')
        cutoff = dc.get('energyCutEV', 0.)
        check(lam < 1 and finite(cutoff), 'Check LCFO cutoffs')
        settings.update(yn_dc_lcfo_diag='y', lcfo_eigensolver=solver, lambda_cut=lam, energy_cut=cutoff)
        if solver == 'chefsi':
            allowed.update({'degree', 'chunk', 'maxCycles', 'residualTolerance'})
            chunk = dc.get('chunk', 0)
            tol = pos(dc.get('residualTolerance', 1e-7), 'dc.residualTolerance')
            check(type(chunk) is int and 0 <= chunk < 2**31 and tol < 1, 'Check CheFSI chunk and tolerance')
            settings.update(lcfo_diag_chefsi_filter_degree=pos(dc.get('degree',60), 'dc.degree', True),
                            lcfo_diag_chefsi_filter_chunk_size=chunk,
                            lcfo_diag_chefsi_max_cycle=pos(dc.get('maxCycles',200), 'dc.maxCycles', True),
                            lcfo_diag_chefsi_residual_tolerance=tol)
            out['warnings'].append('CheFSI requires ScaLAPACK. Verify residuals and compare with LAPACK.')
        elif solver == 'eigenexa':
            out['warnings'].append('Requires SALMON compiled with EigenExa support.')
    check(set(dc) <= allowed, 'Unknown or inapplicable DC option: ' + ', '.join(sorted(set(dc)-allowed)))
    out['dc'] = dict(ranks=ranks, core=core, localGrid=local, fragmentAtomRange=[min(counts.values()), max(counts.values())],
                     threshold=threshold, solver=settings.get('lcfo_eigensolver'), refine=refine, states=system['nstate'])
    out['warnings'].append(f'Run dc.inp with {ranks} local MPI ranks. Check the last DC residual against {threshold:g}. '
                           'Converge fragment size, buffer and orbital count against ordinary DFT.')
    if refine:
        out['warnings'].append('Then run gs.inp with the same MPI ranks using data_dcdft. Keep the two energies separate.')
    return settings


def generate(s, out):
    task = s.get('task', 'dft')
    check(task in TASKS, 'Choose dft, tddft_response or tddft_pulse')
    extra = set(s) - COMMON - TASKS[task]
    check(not extra, 'Inapplicable or unknown fields: ' + ', '.join(sorted(extra)))
    name = s.get('name', 'Aether')
    check(isinstance(name, str) and re.fullmatch('[a-zA-Z][a-zA-Z0-9_-]{0,31}', name), 'Invalid SALMON sysname')
    periodic = s.get('periodic', False)
    check(type(periodic) is bool, 'periodic must be boolean')
    coord = s.get('coordinates', 'cartesian')
    check(coord == 'cartesian' or (coord == 'fractional' and periodic), 'Fractional coordinates require periodic=true')
    cell = vec(s.get('cellA'), 'cellA')
    grid = vec(s.get('grid'), 'grid', True)
    check(min(grid) >= 8, 'Real-space grid requires at least eight points per direction for the stencil')
    kgrid = vec(s.get('kgrid', [1, 1, 1]), 'kgrid', True)
    check(periodic or kgrid == [1, 1, 1], 'Only Γ is available for isolated systems')
    atoms, pp = s.get('atoms'), s.get('pseudos')
    check(isinstance(atoms, list) and atoms and isinstance(pp, dict), 'Provide atoms and pseudos')
    labels, lines, pseudo = [], [], {}
    nelec = 0
    for i, atom in enumerate(atoms, 1):
        check(isinstance(atom, list) and len(atom) == 4 and atom[0] in ELEMENTS[1:] and
              all(map(finite, atom[1:])), f'Invalid atom {i}. Use ["C",x,y,z]')
        el, *xyz = atom
        if periodic:
            if coord == 'cartesian':
                xyz = [x / a for x, a in zip(xyz, cell)]
            check(all(0 <= x < 1 for x in xyz), 'Place periodic sites inside the cell [0,1)')
            if 'dc' in s:
                xyz = [x*a for x, a in zip(xyz, cell)] if coord == 'fractional' else atom[1:]
        else:
            check(all(abs(x) < a / 2 for x, a in zip(xyz, cell)), 'Center isolated atoms in the box around zero')
        if el not in labels:
            labels.append(el)
            p = pp.get(el)
            check(isinstance(p, dict) and set(p) in ({'file', 'lloc', 'valence'}, {'file', 'lloc', 'valence', 'lmax'}),
                  'Specify file, valence and lloc for ' + el)
            f = filename(p['file'])
            check(f.endswith(('_rps.dat', '.pspnc', '.fhi', '.psp8', '.vps', '.cpi')) and
                  f.lower() not in [v.lower() for v in out['requiredFiles']], 'Check distinct pseudopotential names')
            out['requiredFiles'].append(f)
            z = ELEMENTS.index(el)
            check(pos(p['valence'], 'valence', True) <= z and type(p['lloc']) is int and 0 <= p['lloc'] <= 4,
                  'Check valence and local channel for ' + el)
            j = f'({len(labels)})'
            pseudo.update({'file_pseudo' + j: './' + f, 'izatom' + j: z, 'lloc_ps' + j: p['lloc']})
            if 'lmax' in p:
                check(type(p['lmax']) is int and p['lloc'] <= p['lmax'] <= 4, 'Check lmax')
                pseudo['lmax_ps' + j] = p['lmax']
        nelec += pp[el]['valence']
        lines.append('  ' + ' '.join(map(fmt, [el, *xyz, labels.index(el) + 1])))
    check(set(labels) == set(pp), 'Remove unused pseudopotentials')
    check(nelec % 2 == 0, 'Use expert SALMON input for a spin-polarized system')
    states = pos(s.get('nstates', nelec // 2 + 1), 'nstates', True)
    check(states >= nelec // 2 and states <= math.prod(grid), 'Check orbital count against occupied states and grid')
    xc = s.get('xc', 'PZ')
    check(isinstance(xc, str) and re.fullmatch(r'[a-zA-Z][a-zA-Z0-9_-]{0,30}', xc), 'Use a SALMON XC identifier')
    if xc != 'PZ':
        out['warnings'].append('Check XC availability for the selected SALMON build, system and task.')
    system = {'yn_periodic': 'y' if periodic else 'n', 'nelem': len(labels), 'natom': len(atoms),
              'nelec': nelec, 'nstate': states}
    dl = [a / n for a, n in zip(cell, grid)]
    real_grid = {'num_rgrid(1:3)': grid}
    if periodic:
        system['al(1:3)'] = cell
    else:
        real_grid['dl(1:3)'] = dl
    threshold = pos(s.get('threshold', 1e-9), 'threshold')
    if 'temperatureK' in s:
        check('dc' not in s and periodic and finite(s['temperatureK']) and s['temperatureK'] >= 0,
              'Set temperatureK for ordinary periodic jobs or dc.temperatureK for DC jobs')
        system['temperature_k'] = s['temperatureK']
    dc = divide_and_conquer(s, out, grid, cell, system, threshold) if 'dc' in s else None
    common = (block('units', {'unit_system': 'A_eV_fs'}) +
              block('system', system) + block('pseudo', pseudo) + block('functional', {'xc': xc}) +
              block('rgrid', real_grid) + (block('kgrid', {'num_kgrid(1:3)': kgrid}) if periodic else ''))
    sites = ('&atomic_red_coor\n' if periodic and not dc else '&atomic_coor\n') + '\n'.join(lines) + '\n/\n'
    scf = block('scf', {'nscf': pos(s.get('nscf', 300), 'nscf', True), 'threshold': threshold})
    gs_settings = {'theory':'dft'}
    if dc:
        out['files']['dc.inp'] = (block('calculation', {'theory':'dft','yn_dc':'y'}) + block('dc', dc) +
            block('parallel', {'nproc_k':1, 'nproc_ob':1, 'nproc_rgrid':[1]*3}) +
            block('control', {'sysname': name, 'write_gs_restart_data':'no'}) + common + scf + sites)
        gs_settings['yn_conventional_from_dcdft'] = 'y'
        common = block('parallel', {'nproc_k':1, 'nproc_ob':1, 'nproc_rgrid':dc['num_fragment']}) + common
    common = block('control', {'sysname':name}) + common
    if not dc or out['dc']['refine']:
        out['files']['gs.inp'] = (block('calculation', gs_settings) +
            (block('dc', {'num_fragment': dc['num_fragment']}) if dc else '') + common + scf + sites)
    out['input'] = next(iter(out['files'].values()))
    out['table'] = dict(columns=['Atoms', 'Valence electrons', 'States', 'Grid points', 'k points'],
                        rows=[[len(atoms), nelec, states, math.prod(grid), math.prod(kgrid)]])
    out.update(name=name, task=task, gridSpacingA=dl)
    out['warnings'].append('External SALMON 2.3 input only. Verify pseudopotential provenance, XC, valence, cell and grid convergence.')
    if task == 'dft':
        return
    nt = pos(s.get('steps', 5000), 'steps', True)
    dt = pos(s.get('dtFs', 0.00125), 'dtFs')
    pol = s.get('polarization', [0, 0, 1])
    check(isinstance(pol, list) and len(pol) == 3 and all(map(finite, pol)) and abs(math.hypot(*pol) - 1) < 1e-7,
          'polarization must be a unit vector')
    rt = block('calculation', {'theory': task}) + common + block('tgrid', {'dt': dt, 'nt': nt})
    if task == 'tddft_response':
        rt += block('emfield', {'ae_shape1': 'impulse', 'epdir_re1(1:3)': pol})
        rt += block('analysis', {'de': pos(s.get('deEV', .01), 'deEV'),
                                 'nenergy': pos(s.get('nenergy', 3000), 'nenergy', True)})
        out['fourierScaleEV'] = 4.135667696 / (nt * dt)
        out['warnings'].append('The Fourier scale h/T is %.5g eV. A finer output grid alone cannot resolve closer peaks.' % out['fourierScaleEV'])
    else:
        width = pos(s.get('durationFs', 6.), 'durationFs')
        check(width <= nt * dt, 'Pulse duration exceeds propagation time')
        rt += block('emfield', {'ae_shape1': 'Acos2', 'I_wcm2_1': pos(s.get('intensityWcm2', 5e13), 'intensityWcm2'),
                                'tw1': width, 'omega1': pos(s.get('photonEV', 3.1), 'photonEV'), 'epdir_re1(1:3)': pol})
    out['files']['rt.inp'] = out['input'] = rt + sites
    out['warnings'].append('Run gs.inp first. Check #GS converged, copy data_for_restart to restart, then run rt.inp in the same folder. Test dt and duration.')


def number(text):
    v = float(text.replace('D', 'E').replace('d', 'e'))
    check(math.isfinite(v), 'Non-finite SALMON value')
    return v


def table(name, data):
    columns, rows, spin = {}, [], None
    for i, line in enumerate(data.splitlines(), 1):
        line = line.strip()
        if not line:
            continue
        if line.startswith('#'):
            for idx, label in re.findall(r'(?<!\w)(\d+):\s*([^\s,]+)', line):
                columns[int(idx)] = label
            continue
        m = re.fullmatch(r'k=\s*(\d+),\s*spin=\s*(\d+)', line)
        if m and name.endswith('_eigen.data'):
            spin = list(map(int, m.groups()))
            continue
        try:
            row = [number(v) for v in line.split()]
        except ValueError as exc:
            raise ValueError(f'{name}:{i} invalid number, overflow or incomplete output') from exc
        check(len(row) == len(columns), f'{name}:{i} mismatch with numbered header, check for truncation')
        rows.append((spin or []) + row)
    check(rows and set(columns) == set(range(1, len(columns)+1)) and all(len(r) == len(rows[0]) for r in rows),
          'Check rows/numbered header of ' + name)
    names = (['k', 'spin'] if spin else []) + [columns[j+1] for j in range(len(columns))]
    if names[0].startswith(('Time[', 'Energy[')):
        check(all(a[0] < b[0] for a, b in zip(rows, rows[1:])), 'Non-increasing time or energy in ' + name)
    return dict(columns=names, rows=rows)


def charts(name, t):
    columns, rows = t['columns'], t['rows']
    if not columns[0].startswith(('Time[', 'Energy[')):
        return []
    plots = []
    for pattern in ('df_', 'Im(eps_', 'Re(eps_', 'Im(alpha_', 'Re(alpha_', 'Re(sigma_', 'Im(sigma_',
                    'ddm_e_', 'dm_', 'Jm_', 'Jm_e_', 'E_ext_', 'E_tot_', 'Eall-Eall0', 'Eall['):
        ids = [i for i, s in enumerate(columns) if s.startswith(pattern)]
        if ids:
            label = columns[ids[0]]
            quantity = re.sub(r'_[xyz](?=[)\[/])', '', label)
            plots.append(dict(title=name+' · '+quantity.split('[')[0], xLabel=columns[0],
                              yLabel=quantity,
                              x=[r[0] for r in rows],
                              series=[dict(label=columns[i], values=[r[i] for r in rows]) for i in ids]))
    return plots


def parse(outputs, out):
    check(isinstance(outputs, dict) and outputs, 'Supply SALMON text output as {filename: text}')
    results, warnings = out['results'], out['warnings']
    statuses, systems, errors, versions = set(), set(), [], set()
    history, cycles, basis_size = [], [], None
    for name, data in outputs.items():
        filename(name)
        check(isinstance(data, str) and data.strip() and '\x00' not in data, 'Expected text in ' + name)
        file_id = re.fullmatch(r'(.+)_(info|eigen|response|rt|rt_energy)\.data', name)
        if file_id:
            systems.add(file_id[1])
            if file_id[2] != 'info':
                t = table(name, data)
                results['tables'][name] = t
                out['plots'].extend(charts(name, t))
                continue
        for line in data.splitlines():
            if 'DC #SCF' in line:
                match = re.search(r'DC #SCF\s*=\s*(\d+)\s+Total Energy\s*=\s*'+NUM+r'\s+diff\s*=\s*'+NUM, line)
                check(match, 'Unrecognized DC iteration or invalid residual')
                history.append([int(match[1]), number(match[2]), number(match[3])])
            if 'CheFSI cycle:' in line:
                match = re.search(r'CheFSI cycle:\s*(\d+)\s+maximum residual:\s*'+NUM, line)
                check(match, 'Invalid CheFSI residual')
                cycles.append([int(match[1]), number(match[2])])
            dim = re.search(r'\bdiag,\s*#dim=\s*(\d+)', line)
            if dim:
                basis_size = int(dim[1])
            if re.search(r'(?i)#GS\s+converged at', line):
                statuses.add(True)
            elif re.search(r'(?i)(#GS.*not.*converg|SCF.*(?:fail|not.*converg))', line):
                statuses.add(False)
            m = re.search(r'(?i)^\s*#?\s*version\s+(\d+\.\d+[\d.]*)', line)
            if m:
                versions.add(m[1])
            if re.search(r'(?i)^\s*(?:\*+\s*)?(?:fatal|error\b|abort\b|mpi_abort|stop\s+|fortran runtime error)|(?:=|:)\s*[+-]?(?:NaN|Infinity)\b', line):
                errors.append(f'{name}: {line.strip()[:190]}')
            elif re.match(r'\s*warning\b', line, re.I) and len(warnings) < 20:
                warnings.append(f'{name}: {line.strip()[:190]}')
            for pattern, key in [(r'Total energy\s*\(eV\)\s*=', 'totalEnergyEV'),
                                 (r'(?:Fundamental|HOMO-LUMO) gap\[eV\]', 'gapEV'),
                                 (r'BG between same k-point\[eV\]', 'directGapEV')]:
                m = re.search(pattern + r'\s*' + NUM + r'\s*$', line, re.I)
                if m:
                    value = number(m[1])
                    check(results.get(key) in (None, value), 'Conflicting SALMON outputs for '+key)
                    results[key] = value
    check(len(systems) <= 1, 'Import a single SALMON system at a time')
    results.update(converged=False if False in statuses else True if statuses else None, versions=sorted(versions),
                   errors=errors[:12])
    if history:
        results['dc'] = dict(iterations=history[-1][0], totalEnergyEV=history[-1][1], residual=history[-1][2],
                             basisSize=basis_size, chefsiCycles=len(cycles), chefsiResidual=cycles[-1][1] if cycles else None)
        results['tables']['DC SCF'] = dict(columns=['Iteration','Total energy (eV)','Density residual'], rows=history)
        for label, data, i in [('DC density residual', history, 2), ('DC energy (eV)', history, 1),
                               ('CheFSI maximum residual', cycles, 1)]:
            if len(data) > 1:
                out['plots'].append(dict(title=label, xLabel='Iteration', yLabel=label,
                                         x=[v[0] for v in data], series=[dict(label=label, values=[v[i] for v in data])]))
    check(statuses or results['tables'] or errors or results['totalEnergyEV'] is not None or results['gapEV'] is not None,
          'No supported SALMON output found. Include stdout, *_info.data, *_response.data or *_rt.data')
    failed = bool(errors or False in statuses)
    out['status'] = 'failed' if failed else 'parsed'
    warnings.extend(errors[:12])
    if failed:
        warnings.insert(0, 'Failure or non-convergence detected. Values are diagnostic only.')
    elif not statuses:
        warnings.append('Verify the final DC residual against the requested threshold.' if history else
                        'GS convergence unknown. Supply the ground-state stdout containing #GS converged at.')
    if any(not v.startswith('2.3.') for v in versions):
        warnings.append('Output from a different SALMON version. Check units, column names and input compatibility.')
    out['plots'].sort(key=lambda p: not p['xLabel'].startswith('Energy['))
    tables = results['tables']
    if tables:
        first = next((f for f in tables if f.endswith('_response.data')), next(iter(tables)))
        out['table'] = tables[first]
    else:
        out['table'] = dict(columns=['GS converged', 'Total energy (eV)', 'Gap (eV)', 'Direct gap (eV)'],
                            rows=[[results[k] for k in ('converged','totalEnergyEV','gapEV','directGapEV')]])


def calculate(spec):
    """Pure conversion only, including for Desktop requests. Never accept executable or path options."""
    check(isinstance(spec, dict) and spec.get('kind') == 'salmon', 'Expected kind=salmon')
    out = dict(kind='salmon', format='aether.salmon.v1', engine='SALMON (external)', status='prepared',
               input='', files={}, requiredFiles=[], warnings=[], table=dict(columns=[], rows=[]), plots=[],
               results=dict(converged=None, totalEnergyEV=None, gapEV=None, directGapEV=None, tables={}))
    if 'input' in spec or 'outputs' in spec:
        check(set(spec) <= {'kind', 'input', 'outputs'}, 'Do not mix raw inputs or results with generator options')
        if 'input' in spec:
            raw = spec['input']
            check(isinstance(raw, str) and '\0' not in raw and re.search(r'(?im)^\s*&calculation\b', raw),
                  'Provide an original SALMON namelist including &calculation')
            out['files']['raw.inp'] = out['input'] = raw
            out['warnings'].append('Original external input preserved. Verify file references, restarts and all namelists before running.')
            out['requiredFiles'] = re.findall(r'''(?im)^\s*file_pseudo\s*\(\s*\d+\s*\)\s*=\s*['"]([^'"]+)['"]''', raw)
        if 'outputs' in spec:
            parse(spec['outputs'], out)
    else:
        generate(spec, out)
    return out


def verify_dc(out, outputs, location, spec):
    """DC mode suppresses the ordinary GS marker in SALMON 2.3. Guard each stage separately."""
    meta = out['dc']
    if meta['solver']:
        filename_dc = out['name'] + '_eigen.data'
        eigen = location / 'data_dcdft' / 'total' / filename_dc
        check(eigen.is_file() and not eigen.is_symlink(), 'Missing global LCFO eigenvalues')
        # A distinct key avoids collisions with a subsequent ordinary *_eigen.data.
        outputs[filename_dc] = eigen.read_text(encoding='utf-8')
    parsed = calculate(dict(kind='salmon', outputs=outputs))
    summary = parsed['results'].get('dc')
    check(summary and parsed['status'] != 'failed' and 'end SALMON' in outputs['dc.out'],
          'Incomplete DC stage. Inspect dc.out.')
    check(0 <= summary['residual'] < meta['threshold'],
          f"DC density residual {summary['residual']} did not meet {meta['threshold']}. Refinement stopped.")
    if meta['solver'] == 'chefsi':
        check(summary['chefsiResidual'] is not None and
              0 <= summary['chefsiResidual'] <= spec['dc'].get('residualTolerance', 1e-7),
              'CheFSI residual above tolerance')
    if meta['solver']:
        orbitals = parsed['results']['tables'][filename_dc]
        n = meta['states']
        rows = orbitals['rows']
        check(len(rows) == n and (summary['basisSize'] is None or summary['basisSize'] >= n)
              and all(i+1 == v[0] for i,v in enumerate(rows))
              and all(a[1] <= b[1] + 1e-9 for a,b in zip(rows, rows[1:])), 'Invalid or insufficient LCFO basis')
        summary['orbitals'] = orbitals
        del outputs[filename_dc]
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', nargs='?', help='job.json, original.inp or JSON from stdin')
    parser.add_argument('--read', nargs='+', type=Path, help='Explicit text output files')
    parser.add_argument('--write', type=Path, help='New working directory')
    parser.add_argument('--pseudo', type=Path, action='append', default=[])
    parser.add_argument('--run', type=Path, help='Trusted local SALMON executable')
    parser.add_argument('--mpiexec', type=Path, help='Trusted local MPI launcher for generated DC jobs only')
    parser.add_argument('--trust-raw', action='store_true', help='Allow a reviewed raw deck to access local files')
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--timeout', type=int, default=3600)
    a = parser.parse_args()
    if a.read:
        check(not a.source and not a.write and not a.run and not a.pseudo and len({f.name for f in a.read}) == len(a.read),
              'Use --read alone with unique filenames')
        out = calculate(dict(kind='salmon', outputs={f.name: f.read_bytes().decode('utf-8-sig', 'replace') for f in a.read}))
    else:
        source = Path(a.source).read_bytes() if a.source else sys.stdin.buffer.read()
        spec = (dict(kind='salmon', input=source.decode('utf-8')) if a.source and a.source.lower().endswith('.inp')
                else json.loads(source.decode('utf-8-sig')))
        out = calculate(spec)
    check(not (a.pseudo or a.run) or a.write, 'Specify --write NEWDIR for staging or execution')
    check(not a.mpiexec or (a.run and 'dc' in out), 'Use --mpiexec only with generated DC jobs and --run')
    if a.write:
        check(out['files'] and 'outputs' not in spec, 'Cannot run a parsed result')
        raw = 'raw.inp' in out['files']
        check(not a.run or not raw or a.trust_raw, 'Raw execution requires --trust-raw after manual review')
        required = {filename(re.sub(r'^\./', '', f)) for f in out['requiredFiles']}
        staged = {filename(f.name) for f in a.pseudo}
        check(staged <= required and len(staged) == len(a.pseudo) and (not a.run or staged == required),
              'Provide one --pseudo PATH per required file to run')
        check(0 < a.threads and 0 < a.timeout, 'Use positive --threads and --timeout')
        if a.run:
            executable = a.run.resolve(strict=True)
            check(executable.is_file() and os.access(executable, os.X_OK), 'Check SALMON executable')
            command = [str(executable)]
            if 'dc' in out:
                check(a.mpiexec and a.mpiexec.is_file() and os.access(a.mpiexec, os.X_OK),
                      'Specify a trusted --mpiexec executable for DC-DFT')
                ranks = str(out['dc']['ranks'])
                command = [str(a.mpiexec.absolute()), '-host', 'localhost:' + ranks, '-np', ranks] + command
        a.write.mkdir(exist_ok=False)
        for name, data in out['files'].items():
            (a.write / name).write_bytes(data.encode())
        hashes = {}
        for f in a.pseudo:
            target = a.write / f.name
            check(f.is_file() and not target.exists() and not f.name.endswith(('.log','.out','.inp')), 'Check pseudopotential path')
            shutil.copyfile(f, target)
            hashes[f.name] = hashlib.sha256(target.read_bytes()).hexdigest()
            if not raw and f.name.endswith('_rps.dat'):
                config = next(p for p in spec['pseudos'].values() if p['file'] == f.name)
                with target.open('rb') as handle:
                    first = handle.readline(1024).decode('ascii').split()
                check(len(first) >= 4 and number(first[3]) == config['valence'] and
                      int(first[2]) >= config.get('lmax', config['lloc']),
                      'Pseudopotential header and valence or local channel disagree for ' + f.name)
        out['pseudoSHA256'] = hashes
        if a.run:
            env = dict(os.environ, OMP_NUM_THREADS=str(a.threads), MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
            started = time.monotonic()
            outputs = {}
            def collect():
                for p in a.write.glob('*.data'):
                    if p.is_file() and not p.is_symlink() and re.search(r'_(info|eigen|response|rt|rt_energy)\.data$', p.name):
                        outputs[p.name] = p.read_bytes().decode('utf-8', 'replace')
                return calculate(dict(kind='salmon', outputs=outputs))
            for name in out['files']:
                remaining = a.timeout - (time.monotonic() - started)
                check(remaining > 0, 'Time budget exhausted')
                log = (a.write / name).with_suffix('.out')
                with (a.write / name).open('rb') as inp, log.open('xb') as stdout:
                    proc = subprocess.run(command, cwd=a.write, stdin=inp, stdout=stdout, stderr=subprocess.STDOUT,
                                          timeout=remaining, env=env, shell=False)
                check(proc.returncode == 0, f'SALMON failed, inspect {log}')
                outputs[log.name] = log.read_bytes().decode('utf-8', 'replace')
                if name == 'dc.inp':
                    dc_result = verify_dc(out, outputs, a.write, spec)
                if name == 'gs.inp':
                    if 'dc' in out:
                        check('end init_conventional_from_dcdft' in outputs[log.name], 'Unverified LCFO reconstruction')
                    parsed = collect()
                    check(parsed['status'] != 'failed' and parsed['results']['converged'] is True and
                          parsed['results']['totalEnergyEV'] is not None, f'GS not verified, inspect {log} and *_info.data')
                    if 'rt.inp' in out['files']:
                        shutil.copytree(a.write / 'data_for_restart', a.write / 'restart')
            parsed = collect()
            check(parsed['status'] != 'failed', 'SALMON reported errors. Inspect the work directory.')
            if 'dc' in out:
                results = parsed['results']
                results['dc'] = dc_result
                if 'gs.inp' in out['files']:
                    dc_result['refinementDeltaEV'] = results['totalEnergyEV'] - dc_result['totalEnergyEV']
                else:
                    results.update(converged=True, totalEnergyEV=dc_result['totalEnergyEV'])
                    parsed['warnings'] = [w for w in parsed['warnings'] if not w.startswith('Verify the final DC')]
                if 'orbitals' in dc_result:
                    results['tables']['LCFO eigenvalues'] = dc_result['orbitals']
                parsed['warnings'].append('Convergence verified for this DC setup only. Check buffer and state convergence independently.')
            if 'rt.inp' in out['files']:
                tables = parsed['results']['tables']
                rt = tables.get(out['name'] + '_rt.data')
                check(rt and len(rt['rows']) == spec.get('steps', 5000),
                      'Missing or incomplete SALMON time series')
                if out['task'] == 'tddft_response':
                    response = tables.get(out['name'] + '_response.data')
                    check(response and len(response['rows']) == spec.get('nenergy', 3000),
                          'Missing or incomplete SALMON response spectrum')
            out.update(status='parsed', warnings=parsed['warnings'], table=parsed['table'], plots=parsed['plots'],
                       results=parsed['results'], elapsedSeconds=time.monotonic()-started)
    print(json.dumps(out, allow_nan=False))


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError, OverflowError) as exc:
        sys.exit(str(exc))
