# Mixtures and uncertainty in Quantum Observation

The `ensemble` engine computes the expected product yield of an incoherent
mixture after one absorbed photon. A rare component can dominate the measured
signal when it absorbs more strongly. A mole-fraction average of the component
yields misses this effect.

## Run a teaching example

Use the source checkout or import `quantum_observation` from
`aether_research`. The built-in reduced calculation requires Node.js.
The following input deliberately uses invented cross sections to exercise
the calculation. It supplies no experimental data.

```python
from copy import deepcopy
from pathlib import Path
import json
from bridge import quantum_observation as qo

job = json.loads(Path("examples/quantum-observation.json").read_bytes())
other = deepcopy(job["model"])
for point in other["crossSectionCm2"]:
    point[1] *= 2
other["states"][0]["strength"] *= 0.6

request = {
    "job": job,
    "components": [
        {"name": "A", "fraction": 0.7,
         "levels": [{"name": "lower", "energyEV": 0, "J": 0},
                    {"name": "upper", "energyEV": 0.03, "J": 1, "model": other}]},
        {"name": "B", "fraction": 0.3, "model": other}
    ],
    "orientations": "isotropic",
    "uncertainty": {
        "parameters": ["sample.temperature", "sample.pressurePa"],
        "sigma": [2.0, 100.0],
        "returnCovariance": True
    }
}
result = qo.calculate({"kind": "quantumObservation", "engine": "ensemble",
                       "request": request})
print(result["populations"])
print(result["rows"][0]["absorptionWeights"])
print(result["rows"][0]["yield"], result["uncertainty"]["outputs"]["yield"]["sigma"][0])
```

Only reduced jobs may be nested. For local tests or profiling,
`observation_sample.calculate(request, runner=qo.calculate)` accepts a
deterministic reduced solver directly. Calls with identical reduced inputs
are cached within the request. `runnerCalls` counts distinct evaluations.

## Preparing the populations

- Fixed component fractions must sum to one. Use these for noninterconverting
  species, prepared mixtures or isotope abundances. A different isotope label
  alone changes no physics. Supply its own model with consistent energies,
  rates and cross sections.
- Within each component, list joint conformer, rotational, vibrational or
  electronic levels. Their relative weights are
  `weight × degeneracy × (2J+1) × exp(−energyEV / kBT)`. The defaults are
  unit weight and degeneracy, zero energy and J = 0. J is a nonnegative
  integer. Exclude its multiplicity from `degeneracy`. The calculation shifts
  energies before exponentiation to avoid numerical overflow.
- A level's `model` overrides its component's model, which in turn overrides
  the job model. A replacement model is complete. All components use the same
  final time, elemental composition, observed product and bath. Use distinct
  lower-state effects in `model.states[].lowerEV` only if they have not
  already been included in the ensemble populations.
- Isotropic light preparation is the default in the absence of
  `light.polarization`. Alternatively, supply `orientations` as a list such as
  `[{"polarization":[1,0,0],"weight":2},{"polarization":[0,1,0],"weight":1}]`.
  Each unit vector expresses the laboratory polarization in the molecular frame.
  Supply transition dipoles for all bright lines. The weighted second moment
  of these vectors gives the exact quadrature average for the reduced model's
  squared electric-dipole projections. It does not describe coherent alignment
  dynamics or orientation-sensitive detection.

## Absorption and uncertainty

Supply a positive-range, ordered isotropic `crossSectionCm2` table covering
every wavelength. A polarization-dependent line-strength ratio rescales each
cross section before mixing. At each wavelength the absorption weights are
proportional to population times cross section. `absorptionWeights` follows
the same order as `populations`. Zero total absorption leaves the conditional
yield undefined and stops the calculation.

Beer–Lambert attenuation uses the composition-averaged cross section and the
common absorber concentration. Supply concentration in mol/L or gas pressure
in Pa, together with temperature in K. `sample.moleFraction` scales the total
absorber density. Detector background and saturation apply once to the
combined response. Collisional quenching uses the shared bath concentration.
Check the remaining population and time-step sensitivity before interpreting
a finite-time yield as a long-time quantity.

Use `sigma` for independent standard deviations or `covariance` for a symmetric
positive semidefinite matrix in parameter order. Entries use the products of
the two parameter units. For the example above, a correlated alternative is
`"covariance": [[4.0, 50.0], [50.0, 10000.0]]`. Remove `sigma` when using it.
Supported inputs include temperature, concentration, pressure, mole fraction,
photon flux, exposure time, bandwidth, path length, illuminated area and
efficiency. Specify each nominal parameter explicitly at an interior value.

The solver uses central differences at two step lengths and extrapolates the
Jacobian J to fourth order. It reports the step sizes, change in derivative
and first-order standard deviations from J Σ Jᵀ. With `returnCovariance`
it also returns the wavelength-by-wavelength covariance for each observable.
Clipped detector signals and unconverged inputs block linear propagation.
Test convergence and nonlinearity separately for broad uncertainties. These
standard deviations exclude shot noise, unknown model errors and uncertainty
in the supplied component spectra.

Run `python tests/observation_sample_test.py` for synthetic analytic checks and
the comparison with the shared reduced engine.
