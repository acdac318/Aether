"""Verify the stored periodic H/D comparisons with Python 3.10+ and no dependencies."""
from hashlib import sha256
import json
from pathlib import Path
import math
import re

ROOT = Path(__file__).resolve().parent
HA_MEV = 27211.386245988


def check(ok, label):
    if not ok:
        raise ValueError(f'Check failed: {label}')


def close(x, y, label, tol=1e-8):
    check(math.isclose(x, y, rel_tol=0., abs_tol=tol), f'{label} ({x} vs {y})')


def read(name):
    return json.loads((ROOT / name).read_bytes())


def integrity():
    rows = (ROOT / 'SHA256SUMS').read_text(encoding='ascii').splitlines()
    for line in rows:
        digest, name = line.split('  ', 1)
        file = (ROOT / name).resolve()
        check(file.is_relative_to(ROOT), name)
        data = file.read_bytes()
        if sha256(data).hexdigest() != digest:  # Git may have converted LF to CRLF.
            check(sha256(data.replace(b'\r\n', b'\n')).hexdigest() == digest, name)
    print(f'Checked {len(rows)} stored files.')


def shift(pair, n, centre=False):
    check(pair['converged'] is True and pair['mesh'] == [n]*3, 'SCF / mesh')
    gaps = {}
    for iso in ('H', 'D'):
        pts = pair[iso]['points']
        check(len(pts) == n**3, 'Number of k points')
        pts = [p for p in pts if not centre or max(map(abs, p['k'])) < 1e-9]
        if centre:
            check(len(pts) == 1, 'Gamma')
        bands = [p['energiesEV'] for p in pts]
        gaps[iso] = min(r[2] for r in bands) - max(r[1] for r in bands)
        if not centre:
            close(gaps[iso], pair[iso]['gapEV'],f'{iso} gap')
    result = (gaps['D']-gaps['H'])*1000
    if not centre:
        close(result, pair['deltaGapMeV'], 'reconstructed gap shift')
    return result


def lih():
    print('LiD minus LiH, gap shift in meV')
    for n, expected in enumerate((-250.122, 74.597, 88.173, 106.399), 1):
        pair = read(f'data/LiH{n}-out.json')
        check(pair['physicalConvergence'] == 'unresolved', 'physical convergence field')
        d = shift(pair, n)
        close(d, expected, 'published mesh series', .0005)
        print(f'{n}^3  {d:+.3f}   physicalConvergence={pair["physicalConvergence"]}')
    centre = shift(pair, 4, centre=True)
    close(centre, -199.565, '4^3 zone centre', .0005)
    close(d-centre, 305.963, 'change from widening the search', .0005)
    print(f'4^3 restricted to Gamma  {centre:+.3f}')
    for n in (2, 4):
        s = read(f'angular/LiH{n}-s.json')
        spdf = read(f'angular/LiH{n}-spdf.json')
        check(s['settings']['angular'] is None, 'radial settings')
        check(spdf['settings']['angular'] == {'p':[10], 'd':[15], 'f':[20]}, 'angular settings')
        for field in ('exponents','epc','toleranceHa','sites'):
            check(s['settings'][field] == spdf['settings'][field], field)
        check(s['fftMesh'] == spdf['fftMesh'] == [53]*3, 'FFT grid')
        d = shift(s,n)
        close(d, shift(read(f'data/LiH{n}-out.json'),n), 'radial repeat', 1e-6)
        a = shift(spdf,n)
        close(a,d,'angular sensitivity',1e-6)
        print(f'{n}^3  s {d:+.9f}   spdf {a:+.9f}   |difference| {abs(a-d):.3g}')


def energy(record, sites):
    check(record['sites'] == sites, 'substitution count')
    e = record['energy']
    value = (e[2]-e[1])*HA_MEV/sites
    close(value,record['shiftMeV'],'isotope energy')
    return value


def cp2k(record, sites):
    check(len(record['info']) == 3, 'three CP2K logs')
    for i, log in enumerate(record['info']):
        text = '\n'.join(log)
        check('SCF run converged in' in text, 'CP2K SCF')
        check('SCF run NOT converged' not in text, 'CP2K nonconvergence')
        check(i == 0 or re.search(r'Density guess:\s*RESTART',text), 'CP2K restart')
        match = re.search(r'ENERGY\| Total FORCE_EVAL .*?hartree\]\s+([-\d.]+)',text)
        check(match,'CP2K energy missing')
        close(float(match[1]),record['energy'][i],'CP2K energy from log',1e-10)
    return energy(record,sites)


def comparison():
    print('D minus H, total-energy change in meV per substituted site')
    print('System   Run    Aether      CP2K    Absolute difference')
    rows = []
    wet = read('results/water-BCACABABC.json')['trials']
    check(''.join(v['method'] for v in wet)=='BCACABABC', 'water order')
    for i in range(3):
        block = {v['method']:v for v in wet[3*i:3*i+3]}
        trial = block['B']
        values = [trial['states'][k]['energyHa'] for k in ('clamped','H','D')]
        # Water's top-level shiftMeV is a band-gap shift. The energy comparison
        # uses the two SCF total energies, with both H sites substituted.
        a = (values[2]-values[1])*HA_MEV/2
        c = cp2k(block['C']['task'],2)
        rows.append(('water',i+1,a,c))
    for system,sites in [('LiH',1),('ice',128)]:
        for i,suffix in enumerate(('','2'),1):
            ae,cp,solve = [read(f'results/restart/{system}/{k}{suffix}.json') for k in ('A','C','solution')]
            check(ae['workers'] == cp['workers'] == 4,'worker count')
            check(solve['converged'] and solve['hydrogenPotential']=='bare Coulomb','matched Hamiltonian')
            check(ae['energy'] == [solve[k]['energyHa'] for k in ('clamped','H','D')], 'Aether record')
            rows.append((system,i,energy(ae,sites),cp2k(cp,sites)))
    for name,i,a,c in rows:
        print(f'{name:8} {i}  {a:10.4f}  {c:10.4f}   {abs(a-c):.6f}')
    worst=max(abs(a-c) for _,_,a,c in rows)
    check(worst < .635, 'reported CP2K comparison')
    print(f'Maximum absolute difference  {worst:.6f} meV/site')
    print('This comparison concerns total energies. It does not bound the gap error.')


if __name__ == '__main__':
    integrity()
    lih()
    comparison()
