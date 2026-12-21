# A ground-state PCET channel from NEO-HF orbitals

The local tool `tools/neo_pcet.py` contracts the nuclear wavefunctions of **independently prepared** donor and acceptor states for H and D. It reports a conditional 0→0 channel rate and its H/D ratio. It requires NumPy and SciPy. It does not create electronic diabats, predict the electronic coupling, or calculate a thermally summed rate.

## Inputs

Supply four converged Aether NEO-HF JSON records, each with a single selected quantum H/D. Use identical fixed coordinates for every clamped atom, the same atom index for the transferring nucleus, atom order, charge, singlet multiplicity, basis specification and reference frame. Keep the isotope label in the nuclear record and the element H in the atom list. Each H/D pair must follow the same transfer direction.

Obtain and verify distinct electronic diabatic states independently. Record the actual evidence for localization in `diabaticEvidence`. Two ordinary unconstrained calculations can collapse to one state. The code rejects coincident nuclear centroids and near-identical orbitals. Different centroids alone cannot prove distinct electronic states. Moving the Gaussian basis artificially to manufacture an overlap has no predictive basis. If the required states are unavailable, stop at the paired isotope observables in the isotope guide.

Save a manifest like the following. Replace the illustrative parameters with independently justified values and the blank evidence field with your preparation and verification record. Empty evidence is rejected.

```json
{
  "diabaticEvidence": "",
  "couplingEV": 0.001,
  "lambdaEV": 0.5,
  "temperature": 298.15,
  "H": {"donor": "donor-H.json", "acceptor": "acceptor-H.json", "deltaGEV": -0.10},
  "D": {"donor": "donor-D.json", "acceptor": "acceptor-D.json", "deltaGEV": -0.09}
}
```

Run `python -I -B -X utf8 tools/neo_pcet.py manifest.json` in the Aether directory. The CLI resolves file paths relative to the manifest. Use only a trusted local manifest. JSON stdin is also accepted. Python callers can use `calculate(spec)` with the four result dictionaries embedded directly. `overlap_squared(left, right)` takes the two individual `nuclei[0]` dictionaries.

## Model and interpretation

For each isotope, `deltaGEV` is the acceptor minus donor ground vibronic free energy in eV, including that isotope's zero-point contribution once. This convention differs from the well-minimum gap in the harmonic ladder model. Supply the pure electronic coupling V in eV before the nuclear overlap factor, a common solvent reorganization energy λ in eV and a temperature in K.

The rate in s⁻¹ is (2π/ℏ) V² |S₀₀|² exp[−(ΔG₀₀ + λ)²/(4λkT)] / √(4πλkT). The initial ground population is one. The tool recovers each normalized real orbital up to sign from its rank-one AO density and integrates the displaced polynomial Gaussians analytically by the Gaussian product theorem. It checks normalization and reports logarithms for very small rates.

The model assumes weak electronic coupling, a classical solvent and a fixed donor–acceptor configuration. Excited channels, solvent dynamics, conformational averaging and changes in electronic coupling with proton position are omitted. The resulting ratio is a channel-specific KIE. For the physical context see [the nonadiabatic PCET treatment](https://doi.org/10.1021/jacs.5b04087).

## Verification

Run `python -I -B -X utf8 tests/neo_pcet_test.py` with PySCF. The synthetic Gaussian case gives the exact ratio exp(0.25). The full PB4-D test compares an orbital overlap to independent PySCF cross-basis integrals and checks that an identical unconstrained pair is rejected. These are mathematical checks. A physically validated diabatic reaction pair is still needed for a chemical benchmark.
