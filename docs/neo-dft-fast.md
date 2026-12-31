# Verified molecular NEO-DFT and NEO-TDDFT starting states

The default `neoDftSolver="auto"` chooses a starting strategy for fixed-geometry
PB4-D jobs. The clamped solve, nuclear profiles, component energies and full
NEO-TDDFT response are retained. The predictor never changes the EPC functional.

| Setting | Starting strategy | Accepted result |
|---|---|---|
| auto, EPC enabled | Electronic DIIS and nuclear orbital minimization | `semi-verified` |
| auto, `epc="none"` | Simultaneous electronic and nuclear DIIS, full RKS XC at each step | `joint-verified` |
| semi | Explicit request for the EPC predictor | `semi-verified` |
| standard | Original nested solver | No predictor flag |

Automatic prediction is restricted to ordinary closed-shell PySCF 2.15.1
all-electron RKS references with in-core integrals, 2–32 spherical electronic
AOs, PBE0 or B3LYP on the default level-3 grid and a cycle budget of at least
24. Other jobs continue with the nested solver. Failed proposals restart with
the original density and mixed integrals and return `standard-fallback`.
Set `AETHER_NEO_AUTO_KS=0` to disable automatic prediction. Select
`neoDftSolver="standard"` to reproduce the earlier nested SCF history.
The two entries of a successful trace represent a prediction and verification.
Read `electronicSteps` or `jointSteps` for the predictor iteration count.

In the desktop **Quantum nuclei & excited states** panel choose NEO-DFT or
NEO-TDDFT, select the hydrogen sites and open **Nuclear basis & solver**.
Under **Ground-state solver** leave **Automatic** selected, or select
**Electronic DIIS + nuclear minimization** with EPC enabled. Keep PB4-D
and use a fixed geometry. For NEO-TDDFT, the
response solver is an independent choice. Reopen the result to see which
ground-state route completed the calculation.

```python
from aether_research.theory import calculate

atoms = [
    dict(el="O", x=0., y=0., z=0.),
    dict(el="H", x=0., y=.757, z=.586),
    dict(el="H", x=0., y=-.757, z=.586),
]
spec = dict(kind="NEO-DFT", atoms=atoms, method="pbe0", basis="6-31g",
            nuclei=[dict(atom=i, isotope="H") for i in (2, 3)],
            epc="epc17-2", cores=1, memoryMB=3072, maxCycle=150)
reference = calculate(dict(spec, neoDftSolver="standard"), advanced=True)
trial = calculate(dict(spec, neoDftSolver="semi"), advanced=True)
print(trial["neoDftSolver"], trial["energyHa"] - reference["energyHa"])
print(trial["trace"][-1])
```

## Acceptance checks

Without EPC, the joint predictor uses the full RKS electronic energy including
the XC energy and the exact nuclear interaction terms. It checks the occupied
subspace, electronic gap and nuclear orbital continuity before acceptance.
With EPC, the electronic extrapolation uses seven previous commutator differences. Each
nuclear orbital minimizes its energy for the current electronic density with
the other nuclear densities held fixed. The tangent-space Newton step shifts
negative curvature and backtracks when the energy rises beyond roundoff.
Every site then sees its updated neighbours. Both the grid for electronic
exchange and correlation and the 64 × 302 EPC quadrature are retained.

The ordinary PySCF electronic solve rechecks the proposal, including a new
evaluation of the EPC potential when enabled.
The energy must agree within 10⁻¹¹ Ha. The electronic gradient, maximum density
change and nuclear residual must each be below 10⁻⁸, and the change in the
EPC potential below 10⁻⁹. An unstable subspace, a changed occupied state, a
failed check or inadequate cache space routes the calculation through the
standard solver, reported as `standard-fallback`. In particular, the number
of trace entries differs from the number of predictor iterations. See
`electronicSteps` and `nuclearSteps` in the first entry.

This option targets closed-shell PBE0 and B3LYP with PB4-D and a level-3 grid.
Custom nuclear bases, gradients and geometry or basis optimization
use the ordinary route. D still requires the experimental `mass-epc17-2` model
when EPC is enabled. Numerical agreement within this model cannot establish
the physical accuracy of a deuterium isotope shift. For competing electronic
states or nearly degenerate paths, check the ordinary solution and inspect
the occupancies separately.

## Same-machine checks

The table gives median elapsed seconds on a shared Linux ARM64 host, Python
3.12 and PySCF 2.15.1. Each solver used one CPU thread, a fresh full PBE0 /
EPC17-2 job and 3072 MB memory allowance. After a warm-up, each case ran three
times per solver with alternating order. No solution was transferred across jobs.

| System | Basis | Standard (s) | Semi (s) | Speedup |
| --- | --- | ---: | ---: | ---: |
| LiH | 6-31G | 2.535 | 1.064 | 2.38× |
| H₂O | STO-3G | 3.667 | 1.455 | 2.52× |
| H₂O | 6-31G | 5.160 | 1.721 | 3.00× |

The largest difference between paired energies was 5.69 × 10⁻¹⁴ Ha. These
ratios include the clamped solve, full final checks and nuclear analysis.
Run the checks from the public source tree. Set BLAS and OpenMP thread counts
to one before starting Python.

```sh
python source/tests/neo_dft_fast_test.py -v
python source/tests/neo_dft_fast_test.py --benchmark
```

The timing script prints one JSON record per case. It stops timing that case
if the predictor is slower than the standard on its first post-warm-up pair.

A separate check paired this predictor with the in-core molecular-orbital
response kernel. For H₂O with 6-31G and cc-pVDZ the three lowest NEO-TDDFT
roots agreed with saved PBE0 / EPC17-2 standard calculations to within
1.21 × 10⁻⁹ eV in excitation energy and 2.68 × 10⁻¹² in oscillator strength.
The benchmark ratios above include only ground-state jobs.
