"""Reproduce the local Web/PySCF comparison without Qiskit, hardware or network.

python tests/method_comparison_cross.py --output docs/method-comparison-check.json
"""
import argparse
import json
import os
from pathlib import Path
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pyscf
from pyscf import fci, gto, lib, mcscf, mp, scf

WEB = r"""
for (const file of ['model','chem','rust-ci','sqd','method-comparison']) require('./'+file+'.js');
const pair=(a,b,d)=>[{el:a,x:0,y:0,z:0},{el:b,x:0,y:0,z:d}];
const library=name=>Molecule.library.find(m=>m.name===name).atoms;
const cases=[
  ['H2',library('Hydrogen'),[[2,2]]],
  ['LiH',pair('Li','H',1.6),[[2,2],[4,4],[4,6]]],
  ['H2O',library('Water'),[[2,2],[4,4],[8,6]]],
  ['N2',library('Nitrogen'),[[2,2],[4,4],[6,6]]],
  ['HF',pair('H','F',.917),[[2,2]]],
  ['N2-stretched',pair('N','N',2.2),[[2,2],[6,6]]]
];
(async()=>{
  const results=[];
  for(const [name,atoms,spaces] of cases){
    const ref=Chem.run({atoms,method:'rhf',includeIntegrals:true,basisSet:'sto-3g'});
    const data={name,atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),
                coefficients:ref.orbitals.map(o=>Array.from(o.coefficients)),cases:[]};
    for(const [activeElectrons,activeOrbitals] of spaces){
      const job={kind:'methodComparison',atoms,activeElectrons,activeOrbitals,basis:'sto-3g',
                 charge:0,multiplicity:1,methods:['RHF','MP2','CASCI','VQE','SQD'],shots:4096,seed:27};
      const r=await AetherMethods.calculate(job);
      if(!r.converged) throw Error(name+' '+r.warnings.join(' '));
      data.cases.push({activeElectrons,activeOrbitals,rows:r.rows});
    }
    results.push(data);
  }
  console.log(JSON.stringify({node:process.version,results}));
})().catch(err=>{console.error(err);process.exitCode=1});
"""

TOL = 1.e-8


def verify(ok, reason):
    if not ok:
        raise ValueError(reason)


def replay_circuit(rows, cas, mo):
    """Rebuild the many-body matrix using PySCF. Never import Aether CI code."""
    m, ne = cas.ncas, cas.nelecas
    h, shift = cas.get_h1eff(mo)
    eri = cas.get_h2eff(mo)
    occ = fci.cistring.make_strings(range(m), ne[0])
    d = len(occ)
    addr, H = fci.direct_spin1.pspace(h, eri, m, ne, np=d*d)
    order = np.argsort(addr)
    H = H[np.ix_(order, order)] + np.eye(d*d)*shift

    # Construct the pair circuit in the alpha x beta basis. This checks
    # the energy of the returned circuit independently of its optimizer.
    coefficients = np.zeros((d, d))
    coefficients[0, 0] = 1
    for gate in rows["VQE"]["circuit"]["gates"]:
        i, a, angle = gate["i"], gate["a"], gate["angle"]
        c, s = np.cos(angle), np.sin(angle)
        for j, mask in enumerate(occ):
            if mask & (1 << i) and not mask & (1 << a):
                k = np.flatnonzero(occ == (mask ^ (1 << i) ^ (1 << a)))[0]
                u, v = coefficients[j, j], coefficients[k, k]
                coefficients[j, j], coefficients[k, k] = c*u-s*v, s*u+c*v
    verify(abs(np.linalg.norm(coefficients)-1) < 1.e-10, "VQE state norm")
    vqe = coefficients.ravel() @ H @ coefficients.ravel()

    # Reconstruct the measured spatial occupations, add the RHF reference,
    # and explicitly project using PySCF's S² instead of a spin penalty.
    counts = rows["SQD"]["counts"]
    verify(sum(counts.values()) == 4096, "Missing SQD shots")
    patterns = {(int(occ[0]), int(occ[0]))}
    for bits in counts:
        alpha, beta = int(bits[m:], 2), int(bits[:m], 2)
        verify(alpha in occ and beta in occ, "Wrong particle sector")
        patterns.add((alpha | beta, alpha & beta))
    keep = [j*d+k for j, a in enumerate(occ) for k, b in enumerate(occ)
            if (a | b, a & b) in patterns]
    verify(len(keep) == rows["SQD"]["selected"], "SQD space dimension")
    vectors = np.eye(d*d)
    spin = np.column_stack([fci.spin_op.contract_ss(vectors[j].reshape(d, d), m, ne).ravel()[keep]
                            for j in keep])
    values, U = np.linalg.eigh(spin)
    singlets = U[:, values < 1.e-8]
    sqd = np.linalg.eigvalsh(singlets.T @ H[np.ix_(keep, keep)] @ singlets)[0]
    return dict(VQE=float(vqe), SQD=float(sqd))


def check(system):
    atoms = [(a["el"], [a[k] for k in "xyz"]) for a in system["atoms"]]
    mol = gto.M(atom=atoms, unit="Angstrom", basis="sto-3g", charge=0, spin=0, verbose=0)
    mf = scf.RHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1.e-12
    mf.kernel()
    verify(mf.converged, "PySCF RHF failed")
    mp2 = mp.MP2(mf).kernel()[0] + mf.e_tot
    web_mo = np.asarray(system["coefficients"]).T.copy()
    overlap = web_mo.T @ mf.get_ovlp() @ web_mo
    orth_error = float(np.max(abs(overlap-np.eye(len(overlap)))))
    verify(orth_error < TOL, "Incompatible Web and PySCF AO bases")
    cases = []
    for case in system["cases"]:
        n, m = case["activeElectrons"], case["activeOrbitals"]
        rows = {r["method"]: r for r in case["rows"]}
        web = {k: r["energyHa"] for k, r in rows.items()}
        cas = mcscf.CASCI(mf, m, n)
        cas.fcisolver = fci.direct_spin0.FCI(mol)
        cas.fcisolver.conv_tol = 1.e-12
        canonical = float(cas.kernel()[0])
        verify(cas.converged, "Canonical CASCI failed")
        aligned = float(cas.kernel(web_mo)[0])
        verify(cas.converged, "Web orbital CASCI failed")
        replay = replay_circuit(rows, cas, web_mo)
        expected = dict(RHF=float(mf.e_tot), MP2=float(mp2), CASCI=aligned, **replay)
        errors = {k: web[k]-value for k, value in expected.items()}
        verify(max(map(abs, errors.values())) < TOL, f"{system['name']} {n},{m} mismatch {errors}")
        verify(min(web["VQE"], web["SQD"]) >= web["CASCI"]-TOL, "Variational bound failed")
        cuts = [i for i in (cas.ncore, cas.ncore+m) if 0 < i < len(mf.mo_energy)
                and abs(mf.mo_energy[i]-mf.mo_energy[i-1]) <= 1.e-6]
        # A partial degenerate shell need not span the same subspace across
        # eigensolvers. Retain the canonical difference even in that case.
        delta = web["CASCI"]-canonical
        verify(cuts or abs(delta) < TOL, "Canonical CASCI mismatch without degeneracy")
        cases.append(dict(activeElectrons=n, activeOrbitals=m, splitAfterOrbitals=cuts,
                          webHa=web, pyscfCanonicalCASCIHa=canonical, canonicalDeltaHa=delta,
                          pyscfMatchedHa=expected, matchedDeltaHa=errors,
                          activeSolverErrorMilliHa={k: 1000*(web[k]-web["CASCI"]) for k in replay}))
    return dict(name=system["name"], atomsAngstrom=system["atoms"],
                webOrbitalOrthogonalityMaxError=orth_error, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--src", type=Path, default=Path(__file__).resolve().parents[1]/"src")
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    lib.num_threads(1)
    run = subprocess.run(["node", "-"], cwd=options.src, input=WEB, stdout=subprocess.PIPE,
                         encoding="utf-8", check=True)
    source = json.loads(run.stdout)
    systems = [check(system) for system in source["results"]]
    cases = [case for system in systems for case in system["cases"]]
    maxima = {k: max(abs(case["matchedDeltaHa"][k]) for case in cases)
              for k in cases[0]["matchedDeltaHa"]}
    report = dict(format="aether.method-comparison.cross.v1",
                  versions=dict(node=source["node"], pyscf=pyscf.__version__, numpy=np.__version__),
                  settings=dict(basis="sto-3g", charge=0, multiplicity=1, shots=4096, seed=27,
                                toleranceHa=TOL, pyscfRHFConvTol=1.e-12, pyscfCIConvTol=1.e-12),
                  definitions=["Deltas are Web minus PySCF energies in Ha, including nuclear repulsion.",
                               "Canonical CASCI uses independent RHF orbitals. Degenerate shells can rotate.",
                               "Matched RHF and MP2 use independent PySCF orbitals and integrals.",
                               "Matched CASCI, VQE and SQD use Web orbitals and PySCF integrals.",
                               "VQE replays the reported gates. SQD reuses counts and projects onto singlets.",
                               "This checks solver arithmetic. It does not evaluate physical accuracy."],
                  cases=len(cases), maxAbsoluteMatchedDeltaHa=maxima, systems=systems)
    encoded = json.dumps(report, allow_nan=False, indent=2)
    if options.output:
        options.output.write_text(encoded+"\n", encoding="utf-8")
        print(len(cases), "cases", maxima)
    else:
        print(encoded)


if __name__ == "__main__":
    main()
