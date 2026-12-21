# Photoinduced H/D transfer in a finite vibrational environment

Use the Study job kind `quantumObservation` with engine `esipt` to ask how rapidly a hydrogen wavepacket moves to the acceptor side after sudden photoexcitation. A clamped-nuclei electronic scan and force derivatives are required. The engine never reads experimental times, rates or yields. It does not assume an adjustable solvent friction or Lindblad lifetime.

## Run the local HBQ example

In the [source edition](https://github.com/acdac318/Aether), install the package from the repository root with `python -m pip install .`, then change into `source/` for the examples below. The [interactive report](https://acdac318.github.io/Aether/hbq.html) and [time series](https://acdac318.github.io/Aether/hbq.csv) show the 150 fs simulations. Run `python examples/hbq/replay.py` to reconstruct the vibrational environment, check both stored time series and independently propagate the short example.

This development example is a vertical cut through 10-hydroxybenzo[h]quinoline (HBQ), with the transferring hydroxyl hydrogen replaced in the D calculation. The recorded inputs include electronic data from a separately installed ORCA. Replaying the dynamics needs NumPy and SciPy only. No ORCA binary, proprietary basis library or wavefunction file is included.

```python
from pathlib import Path
import json, sys
sys.path.insert(0, "bridge")
from study_api import Study

job = json.loads(Path("examples/hbq-transfer.json").read_text())
study = Study("HBQ H and D", "work/hbq-study")
record = study.run(job)
if record["status"] != "complete":
    raise RuntimeError(record.get("error"))
print(record["metrics"])
```

The small example uses 16 matched thermal replicas for a quick check. For the full run set grid to 255, dtFs to 0.02, steps to 7500, stride to 10, replicas to 256, temperatureK to 298.15 and seed to 20261222. The JSON job is also the Study MCP `aether_run` input under the existing job interface. Keep physical and numerical convergence separate. A completed Study record means the requested propagation finished.

With a TDA-PBE0/def2-SVP excited-state surface, the normalized acceptor population first reached 63.2% at 10.59 fs for H and 15.09 fs for D. The measured transfer times were 12 ± 6 and 25 ± 5 fs, respectively, in the fluorescence experiment cited below. The model captures the direction of the delay and underestimates its magnitude. The crossing criterion differs from an experimental fluorescence fit. At 150 fs the D minus H population difference was −0.37 percentage points. The 95% paired bootstrap interval from 2,000 resamples was −2.91 to +2.35 points and covers only the sampling of initial conditions. The populations can return to the donor side. Absolute transfer quantum yields for the pair remain unresolved.

## From electronic structure to a bath

Use one consistently oriented frame. Supply displacements x in Å as xA, two energy vectors groundEV and excitedEV in eV relative to the **same** zero, and one oscillatorStrength per point. Set dividingSurfaceA where the donor and acceptor distances are equal. The transfer particle is last in the atom list. Track electronic character along the cut. Following an index blindly through a crossing can change the surface. This implementation has one excited surface per run. It does not calculate a nonadiabatic branching ratio.

The public function `moving_bath` in bridge/observation_esipt.py takes spectator masses in u, full reference positions, a Cartesian ground-state Hessian in eV/Å², the gradient grid, excited-state gradients in eV/Å (energy derivatives, opposite sign from forces), and zero-based donor and acceptor indices. At fixed x the transfer atom moves with a fraction s of the acceptor displacement and 1−s of the donor displacement. Here s is its projected fractional position on the donor–acceptor line. The same Jacobian transforms the derivatives and the equilibrium Hessian. Translation and rotation of the nonlinear skeleton are removed. The heavy-frame approximation neglects cross kinetic terms and changes of the transfer metric. Unstable harmonic modes must be investigated before propagation.

The returned bath contains xA, omegaPerFs (angular frequencies), and gradients (one mass-weighted row per x, in √eV/fs). With u expressed in eV fs²/Å² the retained Hamiltonian is

\[
 T_x+V_*(x)+\sum_j \left[(P_j^2+\omega_j^2 Q_j^2)/2+G_j(x)Q_j\right].
\]

The potential is a fixed-skeleton cut. There is no extra relaxation energy subtracted from it. A local linearization with \(c_j=G'_j(0)\) gives the initial mass-normalized friction memory and the time-window average

\[
 K_X(t)=\sum_j {c_j^2\over m_X\omega_j^2}\cos(\omega_j t),
 \qquad
 \overline{\gamma}_X(T)=\int_0^T (1-t/T) K_X(t)\,dt .
\]

These quantities are reported in fs⁻² and fs⁻¹. The window is an analysis coordinate. It is never used as a rate in the equations of motion. The kernel can change sign and motion can recur. Propagation uses the full interpolated G(x) and the mean force on the explicit oscillators. The harmonic ground-state curvature on the excited surface is an approximation. An irreversible bulk friction needs additional environment data.

## Numerical and physical checks

The transfer coordinate starts in the ground vibrational eigenvector of the electronic ground curve. The bath starts from independent harmonic Wigner samples, shared across H and D. Choosing replicas=0 and temperatureK=0 instead places all spectator coordinates and velocities at the stationary origin. The excitation is impulsive and coordinate independent. The kinetic operator uses the sine eigenvectors of the hard-wall second difference. During each potential substep the position probability is constant, so both the mean-force oscillators and their integrated phase are advanced analytically. Adjacent kinetic half steps can be combined between output times. The reference path keeps each half step and advances replicas separately in double precision.

- transfer63Fs is the first crossing of \(P(0)+(1-e^{-1})(1-P(0))\) by the acceptor population. It is absent when that level is never reached. It is a time marker, not an exponential fit.
- enolDecayFs is the first fall of the integrated donor-side spontaneous emission indicator to 1/e of its initial value. Its vacuum weight is \(2\alpha^3 f(E/E_h)^2 E_h/\hbar\). It does not model a detection wavelength or the instrument response.
- weakKetoEmissionProbability is a perturbative time integral for a short observation window. It is not an absolute fluorescence or transfer quantum yield. Recrossing, nonradiative transitions, trapping and solvent effects matter. The absolute transferQuantumYield field stays null.
- Repeat with half the step, double the spatial resolution, coarser and denser electronic cuts, independent surfaces and larger ensembles. Check normDrift, energyDriftEV, maxEdgeProbability, matched-pair uncertainty and return flux before discussing isotope effects. Extrapolation outside the gradient grid is disabled.

The H/D time references are from [Lee, Kim and Joo, J. Phys. Chem. A (2013)](https://doi.org/10.1021/jp311884b). The experimental interpretation of HBQ emission at 150 fs comes from [Photophysical Model of 10-Hydroxybenzo[h]quinoline (2014)](https://doi.org/10.5012/bkcs.2014.35.3.881). For the distinction between excited-state pathways see [Nonadiabatic quantum dynamics of HBQ (2021)](https://doi.org/10.1007/s43630-021-00112-z).
