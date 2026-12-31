# PCET across temperatures and configurations

Run checkout commands from `source/` unless specified otherwise.

Start with the [rate model](isotope-pcet.md). This Python tool in the Kit handles a rapidly equilibrating set of distinct configurations. Each configuration needs an electronic coupling, driving force, solvent reorganization energy and a pair of proton wells. Supply either harmonic parameters or `protonPotential` as in the [anharmonic example](../source/examples/pcet-anharmonic.json). The program reuses up to eight spectra with matching potentials, masses, grids and level counts across temperatures. The equilibrium gap samples in `verticalGapsEV` belong to a single temperature. Run separate jobs when these change with temperature. The examples are synthetic.

```sh
python -I -B -X utf8 tools/pcet_series.py examples/pcet-series.json
```

Set `temperature` in kelvin on each row. Set `weightH` and `weightD` to nonnegative relative equilibrium populations in configuration order for that temperature. The input can use separate isotope distributions. The program normalizes each distribution, averages rates independently for H and D, then takes their ratio. Inspect `rateFractions` next to `populations` to find rare configurations carrying most of the flux. Use a kinetic network if exchange is slow. Distances describe the displacement between proton wells and cannot be taken directly from heavy-atom separations.

Optional measurements on a row use `kie` and `sigmaLog10Kie`. For a measured ratio 12.0 with a standard deviation of 0.04 in log₁₀ units, enter `"kie":12.0,"sigmaLog10Kie":0.04`. The output `residualSigma` is the predicted minus measured log₁₀ ratio divided by that standard deviation. It excludes uncertainty in populations and theoretical parameters. No experimental observations are inferred, fitted or stored by default.

The tool increases the level cutoff up to 64 if the rate change or initial population check fails, records the final count per configuration and halts if unresolved. Inspect the warnings for unrepresented overlap. Check weak coupling and the harmonic approximation separately. This calculation does not simulate a time-dependent solvent or derive reaction rates from the displayed molecule.
