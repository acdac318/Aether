"""Matched closed-shell baselines, CASCI and local circuit comparisons.

PySCF performs one RHF and one active-space transformation per distinct CAS.
The variational optimizer receives integrals only. Neither CI amplitudes nor
eigenvalues enter state preparation. See docs/method-comparison.md.
"""
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import runpy
import time

import numpy as np
from scipy import linalg, optimize
from scipy.constants import physical_constants

_METHODS = ("RHF", "MP2", "CCSD", "CASCI", "VQE", "SQD")
_ACTIVE = _METHODS[3:]
_EV = physical_constants["Hartree energy in eV"][0]
_NEAR_DEGENERACY_HA = 1.e-6
_ESTIMATE = runpy.run_path(str(Path(__file__).with_name("cas_resources.py")))["estimate"]


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _fingerprint(meta, *arrays):
    h = hashlib.sha256(json.dumps(meta, sort_keys=True, allow_nan=False, separators=(",", ":")).encode())
    for item in arrays:
        a = np.ascontiguousarray(item, dtype="<f8")
        _check(np.isfinite(a).all(), "Nonfinite Hamiltonian element")
        h.update(str(a.shape).encode())
        h.update(a.data)
    return h.hexdigest()


def _input(job):
    _check(job.get("kind") == "methodComparison", "Expected kind methodComparison")
    options = dict(charge=0, multiplicity=1, basis="sto-3g", methods=list(_METHODS),
                   activeElectrons=2, activeOrbitals=2, orbitalIndices=None, activeSweep=[],
                   activeWindowEV=None, activeExpansionSteps=2,
                   maxIterations=100, shots=4096, seed=27, memoryMB=1024, cores=1,
                   maxSeconds=300, toleranceMilliHa=1., vqeLayers=1)
    _check(job.keys() <= options.keys() | {"kind", "atoms"}, "Unknown method comparison option")
    options.update(job)
    atoms = options.get("atoms")
    _check(isinstance(atoms, list) and atoms and all(
        isinstance(a, dict) and isinstance(a.get("el"), str) and re.fullmatch("[A-Z][a-z]?", a["el"])
        and all(type(a.get(k)) in (int, float) and math.isfinite(a[k]) for k in "xyz") for a in atoms),
        "Use element symbols and Cartesian coordinates in angstroms")
    _check(isinstance(options["basis"], str) and re.fullmatch(r"[a-zA-Z0-9+*,()_-]+", options["basis"]),
           "Specify a named PySCF basis")
    _check(type(options["charge"]) is int and type(options["multiplicity"]) is int
           and options["multiplicity"] == 1, "Use a closed-shell singlet")
    for key in ("shots", "cores", "memoryMB", "maxSeconds", "vqeLayers", "maxIterations"):
        _check(type(options[key]) is int and options[key] > 0, "Invalid " + key)
    _check(type(options["seed"]) is int and 0 <= options["seed"] < 2**31, "Invalid seed")
    t = options["toleranceMilliHa"]
    _check(type(t) in (float, int) and math.isfinite(t) and t > 0, "Invalid toleranceMilliHa")
    methods = options["methods"]
    _check(isinstance(methods, list) and methods and all(m in _METHODS for m in methods)
           and len(methods) == len(set(methods)), "Choose distinct supported methods")
    _check(isinstance(options["activeSweep"], list), "Use a list of active spaces")
    if options["activeWindowEV"] is not None:
        width = options["activeWindowEV"]
        _check(type(width) in (float, int) and math.isfinite(width) and width >= 0,
               "activeWindowEV must be a nonnegative finite energy in eV")
        _check(options["orbitalIndices"] is None and not options["activeSweep"],
               "Choose an energy window or explicit indices and sweep entries")
        _check(type(options["activeExpansionSteps"]) is int and options["activeExpansionSteps"] >= 1,
               "Use a positive number of expansion steps")
    return options


def _energy_window(mf, width, steps):
    """Include HOMO/LUMO manifolds, then add entire nearest energy shells."""
    energies = np.asarray(mf.mo_energy, dtype=float)
    occupied = mf.mol.nelectron//2
    _check(0 < occupied < len(energies) and np.isfinite(energies).all(),
           "Energy windows require a finite occupied and virtual RHF spectrum")
    homo, lumo = energies[occupied-1:occupied+1]
    distances = np.r_[homo-energies[:occupied], energies[occupied:]-lumo] * _EV
    tie = 1e-8
    _check(np.min(np.diff(energies))*_EV >= -tie, "Expected ordered canonical RHF energies")
    rows = [dict(index=i+1, energyHa=float(energy), offsetEV=float(gap),
                 sector="occupied" if i < occupied else "virtual")
            for i, (energy, gap) in enumerate(zip(energies, distances))]
    selected, excluded = [], []
    for row in rows:
        if row["offsetEV"] <= width+tie:
            selected.append(row)
        else:
            origin = "below HOMO" if row["sector"] == "occupied" else "above LUMO"
            excluded.append(dict(row, reason="Outside the window " + origin))
    specs = []
    edge = width
    for _ in range(steps+1):
        ids = (np.flatnonzero(distances <= edge+tie)+1).tolist()
        specs.append(dict(activeElectrons=2*sum(i <= occupied for i in ids),
                          activeOrbitals=len(ids), orbitalIndices=ids, windowEV=float(edge)))
        if len(ids) == len(rows):
            break
        edge = float(np.min(distances[distances > edge+tie]))
    summary = dict(mode="energy-window", windowEV=width, tieEV=tie,
                   gapEV=float((lumo-homo)*_EV), occupied=[v for v in selected if v["sector"]=="occupied"],
                   virtual=[v for v in selected if v["sector"]=="virtual"], excluded=excluded,
                   limitations=["RHF orbital energies need not rank static or dynamic correlation.",
                                "A small last increment does not bound errors from later shells or the basis.",
                                "The quantum solvers use the original window. Enlargements are CASCI checks only."])
    return specs[0], specs[1:], summary


def _space(mf, spec, memory, full_id):
    from pyscf import ao2mo, mcscf
    n, e = spec["activeOrbitals"], spec["activeElectrons"]
    occupied = mf.mol.nelectron//2
    total = mf.mo_coeff.shape[1]
    _check(type(n) is int and type(e) is int and 0 < e < 2*n and e % 2 == 0
           and e <= 2*occupied and occupied-e//2+n <= total, "Active space does not fit the RHF reference")
    info = _ESTIMATE(n, e, 0, memory, nao=total)
    p = e//2
    core = occupied-p
    ids = spec.get("orbitalIndices")
    if ids is None:
        ids = list(range(core+1, core+n+1))
        choice = "frontier"
    else:
        _check(isinstance(ids, list) and len(ids) == n and all(type(i) is int and 1 <= i <= total for i in ids)
               and len(set(ids)) == n and sum(i <= occupied for i in ids) == p,
               "Use distinct 1-based active MO indices including the requested occupied orbitals")
        ids = sorted(ids)
        choice = "manual"
    cas = mcscf.CASCI(mf, n, e)
    mo = cas.sort_mo(ids, base=1)
    h, shift = cas.get_h1eff(mo)
    eri = ao2mo.restore(1, cas.get_h2eff(mo), n)
    active_id = _fingerprint([full_id, ids, n, e], shift, h, eri)
    space = dict(activeElectrons=e, activeOrbitals=n, orbitalIndices=ids,
                 selection=choice, frozenCoreOrbitals=core, excludedVirtualOrbitals=total-core-n,
                 coreAndNuclearHa=float(shift), hamiltonianId=active_id, **info)
    chosen = set(ids)
    space["splitDegeneracies"] = [
        dict(orbitalIndices=[i, i+1], gapHa=abs(float(gap)))
        for i, gap in enumerate(np.diff(mf.mo_energy), 1)
        if abs(gap) <= _NEAR_DEGENERACY_HA and (i in chosen) != (i+1 in chosen)]
    if "windowEV" in spec:
        space.update(selection="energy-window", windowEV=spec["windowEV"])
    return dict(n=n, p=p, h=h, eri=eri, shift=float(shift), space=space, memory=memory)


def _spin(c, a):
    from pyscf.fci import spin_op
    n, p = a["n"], a["p"]
    return float(spin_op.spin_square0(c, n, (p, p))[0])


def _casci(mf, a, options):
    from pyscf import fci
    s = fci.direct_spin0.FCI(mf.mol)
    s.conv_tol = 1e-11
    s.max_cycle = options["maxIterations"]
    s.max_memory = a["memory"]
    n, p = a["n"], a["p"]
    energy, c = s.kernel(a["h"], a["eri"], n, (p, p), ecore=a["shift"])
    spin = _spin(c, a)
    _check(abs(spin) < 1e-7, "CASCI root is not a singlet")
    occupations = np.linalg.eigvalsh(s.make_rdm1(c, n, (p, p)))[::-1]
    return dict(energyHa=float(energy), spinSquared=spin, converged=bool(s.converged),
                naturalOccupations=occupations.tolist(), solver="PySCF spin-adapted CASCI",
                determinants=a["space"]["determinants"])


def _rotations(n, p, layers):
    """Return each shared angle in Qiskit ParameterVector order."""
    for _ in range(layers):
        for i in range(p):
            for j in range(p, n):
                yield True, i, j
    for stop in reversed(range(1, n)):
        for i in range(stop):
            yield False, i, i+1


def _circuit(n, p, layers):
    from qiskit import QuantumCircuit
    from qiskit.circuit import ParameterVector
    from qiskit.circuit.library import XXPlusYYGate
    # In the paired subspace beta is a copy of alpha. Uncompute the copy,
    # mix two pair occupations and restore it. Do this before breaking pairs.
    parameters = ParameterVector("theta", p*(n-p)*layers + n*(n-1)//2)
    angles = iter(parameters)
    q = QuantumCircuit(2*n)
    for i in range(p):
        q.x(i)
        q.x(n+i)
    for pair, i, j in _rotations(n, p, layers):
        theta = next(angles)
        if pair:
            q.cx(i, n+i)
            q.cx(j, n+j)
            q.append(XXPlusYYGate(2*theta, math.pi/2), [i, j])
            q.cx(j, n+j)
            q.cx(i, n+i)
        else:
            # Adjacent Givens rotations need no fermionic parity strings.
            # Apply identical rotations to both spins to preserve total spin.
            for spin in (0, n):
                q.append(XXPlusYYGate(2*theta, math.pi/2), [spin+i, spin+j])
    return q


def _sector(a):
    from pyscf.fci import cistring
    n, p = a["n"], a["p"]
    strings = cistring.make_strings(range(n), p)
    # PySCF CI rows are alpha strings and columns are beta. Qiskit qubit
    # zero is the least significant bit of the alpha occupation register.
    return strings[:, None] + (strings[None, :] << n)


def _action(a):
    from pyscf.fci import direct_spin1 as fci
    n, p = a["n"], a["p"]
    d = a["space"]["determinants"]
    if 8*d*d <= min(8*2**20, a["memory"]*1e6/10):
        ids, h = fci.pspace(a["h"], a["eri"], n, (p, p), np=d)
        _check(np.array_equal(ids, np.arange(d)), "Unexpected determinant ordering")
        return lambda c: h @ c
    h2 = fci.absorb_h1e(a["h"], a["eri"], n, (p, p), .5)
    return lambda c: fci.contract_2e(h2, c, n, (p, p)).ravel()


def _sector_objective(n, p, layers, sector, action, deadline):
    """Evaluate the same real circuit and its adjoint in fixed N_alpha, N_beta.

    The paired prefix acts on the CI diagonal. Orbital rotations then mix
    entire rows and columns. Inverting each orthogonal gate during the
    adjoint pass avoids storing an intermediate state for every parameter.
    """
    strings = sector[:, 0] & ((1 << n)-1)
    addresses, gates = {}, []
    for param, (pair, i, j) in enumerate(_rotations(n, p, layers)):
        if (i, j) not in addresses:
            left = np.flatnonzero(((strings >> i) & 1) & ~((strings >> j) & 1))
            right = np.searchsorted(strings, strings[left] ^ (1 << i) ^ (1 << j))
            addresses[i, j] = left, right
        left, right = addresses[i, j]
        for axis in ((0,) if pair else (1, 2)):
            gates.append((param, axis, left, right))

    def views(matrix):
        return matrix.ravel()[::len(strings)+1], matrix, matrix.T

    def rotate(block, left, right, c, s):
        u, v = block[left], block[right]
        block[left], block[right] = c*u-s*v, s*u+c*v
        return u, v

    def objective(x):
        deadline()
        state = np.zeros(sector.shape)
        state[0, 0] = 1.
        psi = views(state)
        cos, sin = np.cos(x), np.sin(x)
        for k, axis, left, right in gates:
            rotate(psi[axis], left, right, cos[k], sin[k])
        hc = np.ascontiguousarray(action(state.ravel()))
        energy = float(state.ravel() @ hc)
        adjoint = views((2*hc).reshape(sector.shape))
        gradient = np.zeros_like(x)
        for k, axis, left, right in reversed(gates):
            # dR/dtheta = J R, J(u,v) = (-v,u). Use the post-gate
            # amplitudes for both derivatives of a shared spin rotation.
            u, v = rotate(psi[axis], left, right, cos[k], -sin[k])
            du, dv = rotate(adjoint[axis], left, right, cos[k], -sin[k])
            gradient[k] += np.vdot(dv, u) - np.vdot(du, v)
        return energy, gradient
    return objective


def _optimize_vqe(q, a, options, sector, action, deadline):
    objective = _sector_objective(a["n"], a["p"], options["vqeLayers"], sector, action, deadline)
    return optimize.minimize(objective, np.zeros(q.num_parameters), method="BFGS", jac=True,
                             options=dict(maxiter=options["maxIterations"], gtol=1e-7))


def _vqe(a, options, deadline):
    n, p = a["n"], a["p"]
    layers = options["vqeLayers"]
    params = p*(n-p)*layers + n*(n-1)//2
    _check(16*4**n*8 + 8*params**2*5 <= a["memory"]*1e6, "VQE statevector or optimizer exceeds memoryMB")
    import qiskit
    from qiskit import transpile
    from qiskit.quantum_info import Statevector
    q = _circuit(n, p, layers)
    sector = _sector(a)
    action = _action(a)

    def coefficients(bound):
        vector = np.asarray(Statevector.from_instruction(bound))[sector]
        _check(np.max(abs(vector.imag)) < 1e-10 and abs(np.linalg.norm(vector)-1) < 1e-10,
               "Circuit left the real fixed particle/spin sector")
        return np.ascontiguousarray(vector.real.ravel())

    result = _optimize_vqe(q, a, options, sector, action, deadline)
    bound = q.assign_parameters(result.x)
    c = coefficients(bound)
    hc = action(c)
    expectation = float(c @ hc)
    _check(abs(expectation-result.fun) < 1e-10, "Optimized energy disagrees with Qiskit Statevector")
    spin = _spin(c.reshape(sector.shape), a)
    _check(abs(spin) < 1e-7, "VQE lost singlet symmetry")
    compiled = transpile(bound, basis_gates=["u", "cx"], optimization_level=1,
                         seed_transpiler=options["seed"], num_processes=1)
    state = np.asarray(Statevector.from_instruction(compiled))[sector].ravel()
    _check(abs(np.vdot(state, c)) > 1-1e-10, "Compiled circuit changed the prepared state")
    resources = dict(qubits=2*n, depth=compiled.depth(), parameters=len(result.x),
                     statevectorBytes=16*4**n,
                     anglesRad=result.x.tolist(), layers=layers, twoQubitGates=compiled.count_ops().get("cx", 0),
                     gates=compiled.size(), gateBasis=["u", "cx"], shots=0, qiskitVersion=qiskit.__version__,
                     ansatz="paired occupations and spin-restricted Givens rotations")
    row = dict(energyHa=float(expectation+a["shift"]), spinSquared=spin, converged=bool(result.success),
               solver="Qiskit Statevector, exact expectation, BFGS", circuit=resources,
               iterations=int(result.nit), evaluations=int(result.nfev),
               gradientMethod="fixed-particle circuit adjoint", gradientEvaluations=int(result.njev),
               gradientMax=float(np.max(abs(result.jac))), optimizerMessage=str(result.message),
               residualHa=float(np.linalg.norm(hc-expectation*c)))
    return row, compiled


def _spin_complete(samples, a):
    """Complete only the sampled spatial occupations and find ker(S+) for M_S=0."""
    n = a["n"]
    mask = (1 << n)-1
    patterns = set()
    for word in samples:
        alpha, beta = word & mask, word >> n
        _check(alpha.bit_count() == beta.bit_count() == a["p"], "Measurement outside the singlet sector")
        patterns.add((alpha & beta, alpha ^ beta))
    size = sum(math.comb(x.bit_count(), x.bit_count()//2) for _, x in patterns)
    _check(size*size*8*10 <= a["memory"]*1e6, "Spin-complete sampled Hamiltonian exceeds memoryMB")
    words = []
    for paired, singles in sorted(patterns):
        bits = [1 << i for i in range(n) if singles & (1 << i)]
        for occupied in itertools.combinations(bits, len(bits)//2):
            subset = sum(occupied)
            words.append((paired | subset) + ((paired | (singles ^ subset)) << n))
    sector = _sector(a)
    addr = {int(word): i for i, word in enumerate(sector.ravel())}
    ids = np.asarray([addr[word] for word in words], dtype=int)
    # S+ = sum_i a†_(i,alpha) a_(i,beta), with alpha orbitals ordered first.
    raised = {}
    b = np.zeros((size, size))
    for j, word in enumerate(words):
        for i in range(n):
            up, down = 1 << i, 1 << (i+n)
            if word & down and not word & up:
                new = word ^ down ^ up
                parity = (word & (down-1)).bit_count() + (word & (up-1)).bit_count()
                b[raised.setdefault(new, len(raised)), j] = (-1)**parity
    if raised:
        eigenvalues, vectors = linalg.eigh(b.T @ b)
        singlets = vectors[:, eigenvalues < 1e-8]
    else:
        singlets = np.eye(size)
    return ids, singlets


def _sqd(a, compiled, vqe, options, deadline):
    from pyscf.fci import direct_spin1 as fci
    from qiskit_aer import AerSimulator
    n, p, shots, seed = a["n"], a["p"], options["shots"], options["seed"]
    measured = compiled.copy()
    measured.measure_all()
    sampler = AerSimulator(method="statevector", max_parallel_threads=options["cores"])
    counts = sampler.run(measured, shots=shots, seed_simulator=seed).result().get_counts()
    _check(sum(counts.values()) == shots, "Incomplete Aer measurement record")
    deadline()
    ids, singlets = _spin_complete([int(w, 2) for w in counts], a)
    # Use PySCF's determinant block builder on exactly the measured spin
    # completion. Excluded diagonals are masked for address selection only.
    diag = fci.make_hdiag(a["h"], a["eri"], n, (p, p))
    masked = np.full_like(diag, np.inf)
    masked[ids] = diag[ids]
    order, block = fci.pspace(a["h"], a["eri"], n, (p, p), hdiag=masked, np=len(ids))
    _check(set(order) == set(ids), "Selected determinant addresses disagree")
    where = {k: i for i, k in enumerate(ids)}
    u = singlets[[where[k] for k in order]]
    eig, vec = linalg.eigh(u.T @ block @ u, subset_by_index=[0, 0])
    selected = u @ vec[:, 0]
    c = np.zeros_like(diag)
    c[order] = selected
    spin = _spin(c.reshape(_sector(a).shape), a)
    _check(abs(spin) < 1e-7, "SQD lost singlet symmetry")
    residual = float(np.linalg.norm(block @ selected-eig[0]*selected))
    action = _action(a)
    return dict(energyHa=float(eig[0]+a["shift"]), spinSquared=spin,
                converged=residual < 1e-9, residualHa=float(np.linalg.norm(action(c)-eig[0]*c)),
                selectedResidualHa=residual, solver="Qiskit Aer + singlet-projected sampled CI",
                circuit=dict(vqe["circuit"], shots=shots, seed=seed, measurementDepth=measured.depth()),
                measuredDeterminants=len(counts), selectedDeterminants=len(ids),
                selectedSinglets=u.shape[1], countDigest=_fingerprint(counts),
                preparationConverged=vqe["converged"], preparationEvaluations=vqe["evaluations"])


def _molecule(options):
    from pyscf import gto, scf
    atom = [(a["el"], [a[k] for k in "xyz"]) for a in options["atoms"]]
    mol = gto.M(atom=atom, basis=options["basis"], unit="Angstrom", spin=0,
                charge=options["charge"], max_memory=options["memoryMB"], verbose=0)
    n = mol.nao_nr()
    pairs = n*(n+1)//2
    _check(mol.nelectron > 0 and mol.nelectron % 2 == 0 and mol.nelectron <= 2*n, "Invalid closed-shell occupation")
    _check(8*(pairs*(pairs+1)//2+30*n*n) < options["memoryMB"]*1e6,
           "Shared AO integral storage exceeds memoryMB")
    mf = scf.RHF(mol)
    mf.chkfile = None
    mf.max_cycle = options["maxIterations"]
    mf.conv_tol = 1e-11
    mf.direct_scf = False
    mf._eri = mol.intor("int2e", aosym="s8")
    hcore, overlap = mf.get_hcore(), mf.get_ovlp()
    # Keep one immutable AO reference for this geometry only. SCF can also
    # query other molecules while constructing an initial guess.
    reference = mol
    mf.get_hcore = lambda mol=None: hcore.copy() if mol is None or mol is reference else scf.hf.get_hcore(mol)
    mf.get_ovlp = lambda mol=None: overlap.copy() if mol is None or mol is reference else scf.hf.get_ovlp(mol)
    full_id = _fingerprint([mol.atom_charges().tolist(), mol.nelectron], mol.atom_coords(), mol.energy_nuc(),
                           hcore, overlap, mf._eri)
    return mf, full_id


def _posthf(method, mf, options):
    if method == "MP2":
        from pyscf import mp
        solver = mp.MP2(mf)
        correlation, _ = solver.kernel(with_t2=False)
        converged = True  # canonical RMP2 is a direct summation
        name = "PySCF canonical RMP2"
    else:
        from pyscf import cc
        solver = cc.CCSD(mf)
        solver.conv_tol = 1e-10
        solver.conv_tol_normt = 1e-8
        solver.max_cycle = options["maxIterations"]
        correlation = solver.kernel()[0]
        converged = bool(solver.converged)
        name = "PySCF RCCSD"
    return dict(energyHa=float(mf.e_tot+correlation), correlationHa=float(correlation), spinSquared=0.,
                converged=converged, solver=name)


def calculate(job):
    """Run local comparisons in dependency order, returning requested rows in input order."""
    started = time.perf_counter()
    from pyscf import lib
    options = _input(job)
    with lib.with_omp_threads(options["cores"]):
        return _compare(options, started)


def _compare(o, started):
    import pyscf
    methods = o["methods"]
    requested = set(methods)
    active = bool(requested.intersection(_ACTIVE) or o["activeSweep"] or o["activeWindowEV"] is not None)
    selection = dict(mode="manual" if o["orbitalIndices"] is not None else "frontier")
    spec, sweep_specs = o, o["activeSweep"]
    timings, results, warnings = {}, {}, []
    full_id = active_id = a = compiled = None

    def deadline():
        if time.perf_counter() - started > o["maxSeconds"]:
            raise TimeoutError("methodComparison time budget reached")

    def timed(name, fn, *args):
        t = time.perf_counter()
        try:
            deadline()
            return fn(*args)
        finally:
            timings[name] = time.perf_counter()-t

    def record(name, row=None, reason=None, status="ok"):
        scope = "active" if name in _ACTIVE else "full"
        reference = "CASCI" if scope == "active" else "RHF"
        shared = timings.get("integrals", 0.)
        if name != "RHF":
            shared += timings.get("RHF", 0.)
        if scope == "active":
            shared += timings.get("activeIntegrals", 0.)
        if name == "SQD":
            shared += timings.get("VQE", 0.)
        seconds = timings.get(name, 0.)
        values = dict(energyHa=None, spinSquared=None, converged=False)
        if row:
            values.update(row)
            _check(math.isfinite(values["energyHa"]), "Nonfinite energy")
            if not values["converged"]:
                reason = "Solver stopping criterion not met"
                status = "unconverged"
        ref = results.get(reference) if name != reference else values
        delta = None
        if ref and ref["converged"] and values["energyHa"] is not None:
            delta = 1000*(values["energyHa"]-ref["energyHa"])
        if reason:
            warnings.append(name + " · " + reason)
        results[name] = dict(method=name, status=status, scope=scope, reason=reason,
                             referenceMethod=reference, deltaMilliHa=delta, seconds=seconds,
                             sharedSeconds=shared, standaloneSeconds=seconds+shared,
                             hamiltonianId=active_id if scope == "active" else full_id,
                             targetMultiplicity=1,
                             approximation={"RHF":"single determinant", "MP2":"second-order perturbation theory",
                                            "CCSD":"single and double excitations",
                                            "CASCI":"fixed active orbitals, complete singlet CI",
                                            "VQE":"restricted circuit manifold",
                                            "SQD":"sampled spin-complete determinant subspace"}[name],
                             **values)

    def attempt(name, fn, *args):
        try:
            record(name, timed(name, fn, *args))
        except Exception as exc:
            record(name, reason=str(exc) or type(exc).__name__, status="failed")

    try:
        mf, full_id = timed("integrals", _molecule, o)
        energy = timed("RHF", mf.kernel)
        record("RHF", dict(energyHa=float(energy), converged=bool(mf.converged),
                           spinSquared=0., solver="PySCF RHF"))
    except Exception as exc:
        record("RHF", reason=str(exc) or type(exc).__name__, status="failed")
    if results["RHF"]["converged"]:
        if active:
            try:
                if o["activeWindowEV"] is not None:
                    spec, sweep_specs, selection = _energy_window(mf, o["activeWindowEV"], o["activeExpansionSteps"])
                a = timed("activeIntegrals", _space, mf, spec, o["memoryMB"], full_id)
                active_id = a["space"]["hamiltonianId"]
            except Exception as exc:
                warnings.append("Active integrals · " + str(exc))
            if a is not None:
                attempt("CASCI", _casci, mf, a, o)
        for name in ("MP2", "CCSD"):
            if name in requested:
                attempt(name, _posthf, name, mf, o)
        if a is not None and requested.intersection(("VQE", "SQD")):
            try:
                variational, compiled = timed("VQE", _vqe, a, o, deadline)
                record("VQE", variational)
            except Exception as exc:
                record("VQE", reason=str(exc) or type(exc).__name__, status="failed")
            if compiled is not None and "SQD" in requested:
                attempt("SQD", _sqd, a, compiled, results["VQE"], o, deadline)

    for name in methods:
        if name not in results:
            reason = ("RHF reference unavailable" if not results["RHF"]["converged"]
                      else "Invalid or unavailable active integrals" if a is None
                      else "VQE preparation unavailable")
            record(name, reason=reason, status="skipped")
    reference = {}
    for key, name in (("full", "RHF"), ("active", "CASCI")):
        row = results.get(name)
        if row:
            reference[key] = dict(method=name, energyHa=row["energyHa"], converged=row["converged"],
                                  hamiltonianId=row["hamiltonianId"], seconds=row["seconds"])
    points, last, nested = [], None, True
    if a is not None:
        previous = a["space"]
        baseline = results["CASCI"]
        prior = baseline["energyHa"] if baseline["converged"] else None
        points.append(dict(previous, energyHa=prior, deltaMilliHa=None, converged=prior is not None))
        for i, spec in enumerate(sweep_specs):
            t = time.perf_counter()
            try:
                deadline()
                allowed = {"activeElectrons", "activeOrbitals", "orbitalIndices"}
                if o["activeWindowEV"] is not None:
                    allowed.add("windowEV")
                _check(isinstance(spec, dict) and spec.keys() <= allowed,
                       "Sweep entries specify activeElectrons, activeOrbitals and optional orbitalIndices")
                extra = _space(mf, spec, o["memoryMB"], full_id)
                space = extra["space"]
                subset = set(previous["orbitalIndices"]) < set(space["orbitalIndices"])
                nested &= subset
                answer = _casci(mf, extra, o)
                next_energy = answer["energyHa"] if answer["converged"] else None
                last = 1000*(next_energy-prior) if next_energy is not None and prior is not None else None
                points.append(dict(space, energyHa=next_energy, deltaMilliHa=last, nested=subset,
                                   seconds=time.perf_counter()-t, converged=answer["converged"]))
                prior, previous = next_energy, space
            except Exception as exc:
                prior, last, nested = None, None, False
                points.append(dict(reason=str(exc), converged=False, seconds=time.perf_counter()-t, requested=spec))
                warnings.append(f"CAS sweep {i+1} · {exc}")
                if o["activeWindowEV"] is not None:
                    break
    for i, point in enumerate(points):
        split = point.get("splitDegeneracies")
        if split:
            pairs = ", ".join("%d/%d" % tuple(p["orbitalIndices"]) for p in split)
            label = f"CAS sweep {i}" if i else "Initial CAS"
            warnings.append(f"{label} splits near-degenerate RHF orbitals {pairs} "
                            f"(gap <= {_NEAR_DEGENERACY_HA:g} Ha). Energy may depend on the "
                            "orbital orientation. Include the whole group to compare solvers.")
    comparable = nested and not any(p.get("splitDegeneracies") for p in points)
    sweep = dict(points=points, nested=nested if len(points)>1 else None, lastDeltaMilliHa=last,
                 withinTolerance=abs(last) <= o["toleranceMilliHa"] if last is not None and comparable else None,
                 toleranceMilliHa=o["toleranceMilliHa"])
    rows = [results[name] for name in methods]
    # Separate solver truncation from the restriction to a particular CAS.
    # Full CI is an internal finite-basis reference, never an experiment.
    exact = next((p for p in points if p["converged"] and not p["frozenCoreOrbitals"]
                  and not p["excludedVirtualOrbitals"]), None)
    sweep["fullBasisReached"] = exact is not None
    sweep["twoStepPlateau"] = (all(abs(p["deltaMilliHa"]) <= o["toleranceMilliHa"] for p in points[-2:])
                               if len(points) > 2 and comparable and all(p.get("deltaMilliHa") is not None for p in points[-2:])
                               else None)
    if exact:
        reference["fullCI"] = dict(energyHa=exact["energyHa"], hamiltonianId=exact["hamiltonianId"],
                                    fullHamiltonianId=full_id, method="FCI", converged=True)
    if a is not None:
        base = points[0]["energyHa"]
        a["space"]["truncationMilliHa"] = 1000*(base-exact["energyHa"]) if exact and base is not None else None
    for row in rows:
        delta = row["deltaMilliHa"]
        row["deltaFullCIMilliHa"] = (1000*(row["energyHa"]-exact["energyHa"])
                                      if exact and row["energyHa"] is not None else None)
        if row["method"] in ("VQE", "SQD"):
            row["withinActiveTolerance"] = abs(delta) <= o["toleranceMilliHa"] if delta is not None else None
            if delta is not None and delta < -1e-5:
                warnings.append(row["method"] + " is below the CASCI singlet energy. Verify the reference root.")
    return dict(format="aether.method-comparison.v1", kind="methodComparison", rows=rows,
                fullHamiltonianId=full_id, hamiltonianId=active_id if active else full_id,
                activeSpace=a["space"] if a else None,
                activeSweep=sweep, selection=selection if active else None, reference=reference, warnings=warnings,
                converged=all(r["converged"] for r in rows), physicalAccuracy="unverified",
                targetState="closed-shell singlet ground state", timings=timings,
                settings=o, versions=dict(numpy=np.__version__, pyscf=pyscf.__version__),
                seconds=time.perf_counter()-started, hardwareSubmission=False)
