# From an observation calculation to detector signals

`bridge.observation_instrument.calculate(request)` converts simulated or supplied inputs to optical or ion detector signals. The same function is available in `aether_research.observation_instrument`. It requires NumPy and SciPy. Every example here uses synthetic parameters. Physical predictions require the sample, light source and instrument to be characterized independently.

## Distance-selective laser-induced fluorescence

In a pump–probe experiment on a diatomic molecule such as NaI, a probe may excite the moving wavepacket most efficiently near particular internuclear distances. The population of an electronic state alone cannot determine this signal. For a state-resolved detection window \(0\le W(R)\le1\), the input trace must contain

\[
p_W(t)=\int W(R)\rho_s(R,t)\,dR.
\]

The wavepacket solver can calculate this quantity directly. Use the same axis and grid as the propagation. For an illustrative window centered at 4 Å the following builds a complete test calculation.

```python
import numpy as np
from bridge.observation_wave import propagate
from bridge.observation_instrument import calculate

r = np.linspace(1., 9., 256, endpoint=False)
window = np.exp(-0.5*((r-4.)/0.3)**2)
wave = propagate(dict(
    axes=[dict(min=1., max=9., points=len(r), mass=10.)],
    initial=dict(state=0, center=[4.], sigma=[.2]),
    states=1, potential=0., dt=.05, duration=2.,
    detectors=[dict(name="probe", state=0, axis=0, weights=window)]
))
out = calculate(dict(kind="lif", source=wave, detector="probe", molecules=2e4,
                     excitationProbability=.04, fluorescenceYield=.25,
                     instrument=dict(efficiency=.5, fwhm=.15)))
```

This example is a free packet. A realistic NaI model needs appropriate coupled potentials and a probe window derived from its transition energies, strengths, pulse spectrum and collection band. A possible incoherent window is proportional to the squared transition dipole times a Gaussian in the difference between transition and probe energies. Scale the response so its maximum is at most one, with the peak probe excitation probability given separately. Inspect the window before propagation. The readout checks its expectation at each delay.

Each delay represents a fresh ensemble. The predicted emitted photon count is \(N p_W(t) p_{\mathrm{exc}}\Phi_{\mathrm{fl}}\). This assumes weak probing and fluorescence integrated after excitation. The populations retain loss from absorbing boundaries. Probe-induced coherent dynamics, detector dead time, collection anisotropy, quenching and saturation of the transition require additional modeling.

## Time-resolved fluorescence

```python
fl = calculate(dict(
    kind="fluorescence", molecules=1e6, radiativeRatesPerS=[0, 1e9], gateFs=100,
    source=dict(trace=[dict(timeFs=0, states=[1., 0.]),
                       dict(timeFs=200, states=[.25, .75])])))
```

The expected photons in a short gate are \(N\Delta t\sum_s p_s k_{r,s}\), with gate time converted from fs to seconds. Supply physical radiative rates in the collection band. Populations must include depletion and competing processes. Make the gate short compared with the fastest relevant change. The gate is a local rate approximation. It does not integrate an entire decay.

Use `source=wave` for populations per initial molecule, or one wavelength row from the reduced observation model for populations conditional on absorption. In the latter case the default ensemble size is the row's absorbed photon count when available, under the one-excitation-per-absorbed-photon assumption. An explicit `molecules` overrides that count. Pass the original trace to avoid applying instrumental broadening twice.

## Spectra and absorption

```python
spec = calculate(dict(kind="spectrum", wavelengthsNm=[490, 500, 510],
                      photons=[10, 100, 10], instrument=dict(fwhm=8)))
a = calculate(dict(kind="absorbance", wavelengthsNm=[250, 260],
                   concentrationM=.001, pathCm=1.,
                   crossSectionCm2=[1e-18, 2e-18], incidentPhotons=1e5))
ta = calculate(dict(kind="transientAbsorption", timesFs=[0, 100, 200],
                    offAbsorbance=.2, deltaAbsorbance=[0, -.05, .02],
                    incidentPhotons=1e5))
```

- `spectrum` uses photon counts at sequential wavelength settings with equal exposure. A sampled intensity trace is broadened along wavelength.
- `absorbance` computes \(A=cN_A l\sigma/(1000\ln 10)\) with concentration in mol/L, path in cm and cross section in cm². Alternatively pass `source` with reduced-model `rows` containing `nm` and `absorbedFraction`. A completely absorbed probe gives only a lower bound. The model assumes Beer–Lambert attenuation of a weak, collimated beam in a homogeneous sample.
- `transientAbsorption` returns the signed pump-on minus pump-off absorbance at one probe wavelength. Positive values indicate more absorption. Instead of tabulated `timesFs` and `deltaAbsorbance`, supply a population trace via `source`, signed state-specific `deltaCrossSectionCm2`, `concentrationM` and `pathCm`. The weighted sum of the differential cross sections is converted to absorbance. Use concentration of the contributing ensemble and include the excited fraction exactly once. Product signals and coherent response are absent unless represented in the supplied model. Net optical amplification is excluded.
- Incident photons and pump-off absorbance may be scalars or vectors. The sample and reference intensities are broadened **before** the logarithm and measured with independent noise. \(A_{\mathrm{obs}}=\log_{10}(I_{\mathrm{ref}}/I_{\mathrm{sample}})\). A nonpositive corrected intensity makes the ratio undefined.

## Ion flight times

```python
tof = calculate(dict(kind="tof", flightM=1., voltageV=1000., delayNs=10.,
                     timesNs=list(range(5000, 20000, 5)),
                     ions=[dict(massU=40, charge=2, count=120)],
                     instrument=dict(fwhm=18., efficiency=.7)))
```

For instantaneous acceleration through a potential \(V\) and field-free travel over \(L\), \(t=t_0+L\sqrt{m_u m/(2zeV)}\). Use ionic mass in unified atomic mass units and positive integer charge magnitude. A peak may specify `product` and `ionization` instead of `count` when `source.products` contains yields per initial molecule. Supply `molecules` for the ensemble size. The model integrates a Gaussian of fixed time width over each bin. It reports excluded tails and preserves distinct input peaks even if they coincide. Each post-trigger bin center is inverted to `massOverCharge`. This alone cannot distinguish charge states or isobars. Initial velocity spread, finite acceleration time and reflectron focusing need separate models.

## Resolution and inverse calibration

Axes increase strictly. `instrument.fwhm` uses the physical axis unit (fs, nm or ns) before axis calibration. By default the response is instantaneous. A Gaussian convolution integrates piecewise constant data with boundaries halfway between samples. Time traces beginning at zero have no emission before zero and the last value held afterward. A pump-on difference vanishes before zero in this convention. Other traces hold both endpoint values. Extend the measured domain and refine sampling to check boundary sensitivity.

On an exactly uniform axis, the readout can reuse one set of Gaussian bin integrals. It verifies the midpoint spacing and the eight-standard-deviation windows before applying a linear correlation. The first and last bins are integrated separately. Unequal grids retain the individual bin boundaries. The ion flight-time model uses its own acquisition window and integrates even weak right-tail peaks using survival probabilities.

For weak transients, Aether carries the pump-induced intensity change through the optical response to avoid subtracting nearly equal photon counts. The synthetic `signal` can therefore resolve changes below one rounding unit of either recorded intensity. The `recovered` value is inferred solely from the recorded counts. It may be zero for a nonzero synthetic signal, even in the absence of added noise. For strongly attenuated probes, the pre-pump reference contribution and the transmitted intensity are integrated separately.

| Setting | Meaning | Default |
|---|---|---|
| `axisScale`, `axisOffset` | Raw coordinate = scale × physical coordinate + offset | 1, 0 |
| `efficiency` | Detection probability per incident photon or ion, scalar or per bin | 1 |
| `background` | Mean dark events per acquisition, scalar or per bin | 0 |
| `gain`, `offset` | Detector units per event and electronic zero | 1, 0 |
| `shotNoise`, `seed` | Optional Poisson sampling of detected events plus background and reproducible seed | false, 0 |
| `readNoise` | Gaussian standard deviation in detector units | 0 |
| `saturation` | Upper clipping threshold in detector units | none |

Every row gives physical `x`, calibrated-axis readout `rawX`, recorded `counts`, clipping flag and `recovered` signal. Forward models add `ideal` before broadening, `signal` after broadening, `expectedCounts` and `noiseStd` before clipping. `calibrated` is the incident count estimate obtained by subtracting electronic zero, dividing by gain, subtracting background and dividing by efficiency. `recovered` uses the calibrated ratio for paired measurements. A negative background-subtracted count is retained for linear signals. Zero efficiency and clipping give null. Finite resolution, random noise and uncertain calibration factors cannot be removed by this inversion.

```python
corrected = calculate(dict(kind="calibrate", rawAxis=[508, 528], axisUnit="nm",
                           counts=[27, 47], referenceCounts=[107, 107],
                           instrument=dict(axisScale=2, axisOffset=8, offset=7)))
```

Omit `referenceCounts` for a single linear detector. Inverse calibration accepts measured arrays and never adds new noise. Use `python tests/observation_instrument_test.py` for Gaussian wavepacket overlap, attenuation, temporal signs, flight-time degeneracy, noise and clipping checks.
