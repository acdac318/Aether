// Shared by the browser, the standalone build and bridge/slurm.cjs.
(() => {
  'use strict';
  const FORMAT = 'aether.slurm.v1';
  const elements = 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const methods = ['RHF', 'PBE0'];
  const tasks = ['sp','opt','freq','optfreq'];
  // PySCF gto.M(...).nao_nr(), spherical AOs, first three periods.
  const dimensions = {'sto-3g':[1,5,9], '6-31g':[2,9,13], 'cc-pvdz':[5,14,18],
    '6-31g*':[2,14,18],'6-31g**':[5,14,18],'cc-pvtz':[14,30,34],'aug-cc-pvdz':[9,23,27],
    'def2-svp':[5,5,9,9,14,14,14,14,14,14,15,18,18,18,18,18,18,18],
    'def2-tzvp':[6,6,14,19,31,31,31,31,31,31,32,32,37,37,37,37,37,37],
    'def2-tzvpp':[14,14,19,19,31,31,31,31,31,31,32,32,42,42,42,42,42,42]};
  const bases = Object.keys(dimensions);
  const jobID = /^[1-9][0-9]{0,11}$/;

  function check(ok, message) {
    if (!ok) throw new Error(message);
  }

  function integer(value, min, max, name) {
    check(Number.isInteger(value) && value >= min && value <= max,
      `${name}は ${min}～${max} の整数で指定してください。`);
  }

  // Whitelist the fields and values before embedding them into any source.
  function geometry({atoms, charge = 0}) {
    check(Array.isArray(atoms) && atoms.length > 0 && atoms.length <= 256,
      '原子数は 1～256 の範囲で指定してください。');
    integer(charge, -512, 512, '電荷');
    let electrons = -charge;
    const clean = [];
    for (const atom of atoms) {
      check(atom && elements.includes(atom.el), 'スパコン計算は H～Ar に対応しています。');
      const {el, x, y, z} = atom;
      check([x, y, z].every(v => Number.isFinite(v) && Math.abs(v) <= 10000),
        '原子座標を Å 単位の数値で指定してください。');
      check(clean.every(a => Math.hypot(a.x-x, a.y-y, a.z-z) >= 0.1), '原子間距離が 0.1 Å 未満です。');
      clean.push({el, x, y, z});
      electrons += elements.indexOf(el) + 1;
    }
    check(electrons > 0 && electrons % 2 === 0, '閉殻一重項の計算には正の偶数個の電子が必要です。電荷を確認してください。');
    return {atoms: clean, charge, electrons};
  }

  function maxOrbitals(atoms, basis) {
    return atoms.reduce((n, {el}) => {
      const z = elements.indexOf(el) + 1;
      const d=dimensions[basis];
      return n+d[d.length===18?z-1:z<=2?0:z<=10?1:2];
    }, 0);
  }

  const optimize=`import numpy as np
from scipy.optimize import minimize
def gradient(mf):
    grad = mf.nuc_grad_method()
    if hasattr(grad, "grid_response"):
        grad.grid_response = True
    return grad.kernel().ravel()
def objective(x):
    trial = mol.set_geom_(x.reshape(-1, 3), unit="Bohr", inplace=False)
    solver = scf.RHF(trial) if job["method"] == "RHF" else dft.RKS(trial, xc="PBE0")
    solver.max_cycle, solver.conv_tol = 100, 1e-9
    e = float(solver.kernel())
    if not solver.converged or not np.isfinite(e):
        raise RuntimeError("Geometry step failed SCF")
    g = gradient(solver)
    if not np.isfinite(g).all():
        raise RuntimeError("Invalid gradient")
    return e, g
gtol = 3e-5
opt = minimize(objective, mol.atom_coords().ravel(), jac=True, method="BFGS",
               options=dict(gtol=gtol, maxiter=100))
if not opt.success or not np.max(np.abs(opt.jac)) <= gtol:
    raise RuntimeError("Optimization failed: " + str(opt.message))
mol = mol.set_geom_(opt.x.reshape(-1, 3), unit="Bohr", inplace=False)
`;
  const finalGeometry=`max_grad = float(np.max(np.abs(gradient(mf))))
if not max_grad <= gtol:
    raise RuntimeError("Final gradient check failed")
result.update(initialAtoms=job["atoms"], optimizationConverged=True,
              maxGradientHaBohr=max_grad, optimizationSteps=int(opt.nit),
              atoms=[dict(el=a["el"], x=float(c[0]), y=float(c[1]), z=float(c[2]))
                     for a, c in zip(job["atoms"], mol.atom_coords(unit="Angstrom"))])
`;
  const vibrational=`from pyscf.hessian.thermo import harmonic_analysis
hessian = mf.Hessian()
# CPU PySCF analytic RKS Hessians omit XC grid response.
if job["method"] == "PBE0":
    result["hessianGridResponse"] = False
freq = harmonic_analysis(mol, hessian.kernel(), imaginary_freq=False)
result["frequencies"] = [float(x) for x in freq["freq_wavenumber"]]
`;
  function script(molecule, {method = 'RHF', basis = 'sto-3g', cpus = 4, task='sp',
      minutes = 30, memory = 4, partition = ''} = {}) {
    const {atoms, charge, electrons} = geometry(molecule);
    check(tasks.includes(task)&&(task==='sp'||atoms.length>=2),'Choose SP or a molecular Opt, Freq or Opt Freq task.');
    check((molecule.multiplicity??1)===1,'Slurm requires a closed-shell singlet.');
    check(methods.includes(method) && bases.includes(basis), '指定した手法または基底関数には対応していません。');
    check(electrons <= 2 * maxOrbitals(atoms, basis), 'この基底で収容できる電子数を超えています。電荷を確認してください。');
    integer(cpus, 1, 64, 'CPU 数');
    integer(minutes, 1, 1440, '制限時間（分）');
    integer(memory, 1, 256, 'メモリ（GiB）');
    check(typeof partition === 'string' && (!partition || /^[A-Za-z0-9_][A-Za-z0-9_.-]{0,63}$/.test(partition)),
      'パーティション名を半角英数字と . _ - の組み合わせで指定してください。');
    const payload = JSON.stringify({atoms, charge, method, basis, cpus, minutes, memory, partition,...(task==='sp'?{}:{task})});
    return `#!/bin/sh
#SBATCH --job-name=aether
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${cpus}
#SBATCH --mem=${memory}G
#SBATCH --time=${minutes}
#SBATCH --output=aether-%j.log
${partition ? '#SBATCH --partition=' + partition + '\n' : ''}
set -eu
umask 077
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 - <<'AETHER_PY'
import json
import os
import tempfile
from pathlib import Path
import pyscf
from pyscf import gto, scf, dft

job = json.loads(r'${payload}')
jid = os.environ["SLURM_JOB_ID"]
if not jid.isdigit():
    raise ValueError("Expected a numeric Slurm job ID")
target = Path(f"aether-{jid}.json")
if target.exists():
    raise FileExistsError(target)
mol = gto.M(atom=[(a["el"], (a["x"], a["y"], a["z"])) for a in job["atoms"]],
            basis=job["basis"], unit="Angstrom", charge=job["charge"], spin=0,
            max_memory=768 * job["memory"], verbose=4)
${task.startsWith('opt')?optimize:''}if job["method"] == "RHF":
    mf = scf.RHF(mol)
else:
    mf = dft.RKS(mol)
    mf.xc = "PBE0"
history = []
mf.max_cycle = 100
mf.conv_tol = 1e-9
mf.callback = lambda env: history.append(float(env["e_tot"]))
energy = float(mf.kernel())
if not mf.converged:
    raise RuntimeError("SCF did not converge")
# Include the final convergence check even when it falls outside the callback.
if not history or history[-1] != energy:
    history.append(energy)
charges = mf.mulliken_pop(verbose=0)[1]
result = dict(
    format="${FORMAT}", jobId=jid, pyscf=pyscf.__version__,
    atoms=job["atoms"], charge=job["charge"], converged=True,
    method=job["method"] + " / " + job["basis"],
    energy=energy, energies=history, charges=[float(q) for q in charges],
    orbitals=[dict(energy=float(e), occupation=int(n))
              for e, n in zip(mf.mo_energy, mf.mo_occ)]
)
${task==='sp'?'':'result["task"] = job["task"]\n'}${task.startsWith('opt')?finalGeometry:''}${task.endsWith('freq')?vibrational:''}data = json.dumps(result, allow_nan=False, ensure_ascii=True)
with tempfile.NamedTemporaryFile(mode="w", dir=".", delete=False) as tmp:
    tmp.write(data + "\\n")
os.replace(tmp.name, target)
print("Saved", target)
AETHER_PY
`;
  }

  // A downloaded script is never executed by the bridge. Reconstruct it from
  // the constrained inputs and require the canonical version, modulo CRLF.
  function inspect(source) {
    const mismatch = 'この版の Aether で生成した未編集の .sh ファイルを選んでください。';
    check(typeof source === 'string' && source.length < 128 * 1024, mismatch);
    const normalized = source.replace(/\r\n/g, '\n');
    const line = /^job = json\.loads\(r'(.+)'\)$/m.exec(normalized);
    check(line, mismatch);
    const job = JSON.parse(line[1]);
    const regenerated = script(job, job);
    check(normalized === regenerated, mismatch);
    return {job, script: regenerated};
  }

  function readResult(input) {
    const invalid = 'Aether の Slurm 結果データが不正です。';
    if (typeof input === 'string') {
      check(input.length <= 2 * 1024 * 1024, '結果ファイルが 2 MiB を超えています。');
      try { input = JSON.parse(input); } catch { throw new Error(invalid); }
    }
    check(input && input.format === FORMAT && input.converged === true, '収束済みの Aether Slurm 結果 JSON を読み込んでください。');
    const {method, energy, energies, charges, orbitals, jobId, pyscf} = input;
    check(Number.isInteger(input.charge), invalid);
    const {atoms, charge, electrons} = geometry(input);
    check(methods.some(m => bases.some(b => method === m + ' / ' + b)), invalid);
    check(Number.isFinite(energy) && Array.isArray(energies) && energies.length >= 1 &&
      energies.length <= 101 && energies.every(Number.isFinite) &&
      energies[energies.length-1] === energy, 'SCF の収束履歴と最終エネルギーを確認してください。');
    check(Array.isArray(charges) && charges.length === atoms.length &&
      charges.every(Number.isFinite) && Math.abs(charges.reduce((a,b) => a+b, 0) - charge) <= 1e-4,
      '原子電荷の数または合計が一致しません。');
    const basis = method.split(' / ')[1];
    check(Array.isArray(orbitals) && orbitals.length >= 1 && orbitals.length <= maxOrbitals(atoms, basis), invalid);
    let count = 0;
    const levels = orbitals.map(o => {
      check(o && Number.isFinite(o.energy) && [0, 2].includes(o.occupation), invalid);
      count += o.occupation;
      return {energy: o.energy, occupation: o.occupation};
    });
    check(count === electrons, '軌道の占有数と分子の電子数が一致しません。');
    const clean = {format: FORMAT, atoms, charge, method, converged:true,
      energy, energies: [...energies], charges: [...charges], orbitals: levels};
    const {task='sp',initialAtoms,frequencies,maxGradientHaBohr,optimizationSteps}=input;
    check(tasks.includes(task)&&(task==='sp'||atoms.length>=2),invalid);
    if(task!=='sp')clean.task=task;
    if(task.startsWith('opt')){
      const before=geometry({atoms:initialAtoms,charge}).atoms;
      check(input.optimizationConverged===true&&before.length===atoms.length&&before.every((a,i)=>a.el===atoms[i].el)&&
        Number.isFinite(maxGradientHaBohr)&&maxGradientHaBohr>=0&&maxGradientHaBohr<=3e-5&&
        Number.isInteger(optimizationSteps)&&optimizationSteps>=0&&optimizationSteps<=100,invalid);
      Object.assign(clean,{initialAtoms:before,maxGradientHaBohr,optimizationSteps,optimizationConverged:true});
    }else check([initialAtoms,input.optimizationConverged,maxGradientHaBohr,optimizationSteps].every(v=>v===undefined),invalid);
    if(task.endsWith('freq')){
      check(Array.isArray(frequencies)&&frequencies.length>=Math.max(1,3*atoms.length-6)&&
        frequencies.length<=3*atoms.length-5&&frequencies.every(Number.isFinite),invalid);
      clean.frequencies=[...frequencies];
      if(method.startsWith('PBE0 / ')){
        check(input.hessianGridResponse===false,invalid);
        clean.hessianGridResponse=false;
      }
    }else check(frequencies===undefined,invalid);
    if (jobId !== undefined) {
      check(typeof jobId === 'string' && jobID.test(jobId), invalid);
      clean.jobId = jobId;
    }
    if (pyscf !== undefined) {
      check(typeof pyscf === 'string' && /^[A-Za-z0-9.+_-]{1,64}$/.test(pyscf), invalid);
      clean.pyscf = pyscf;
    }
    return clean;
  }
  globalThis.Cluster = Object.freeze({script, inspect, readResult});
})();
