# Molecular calculations

Use these examples after the [installation check](README.md#run-your-first-calculation). They use the installed Python interface. The browser has its own JavaScript solver and optional WebAssembly kernels. Molecular jobs in Python use PySCF for the electronic integrals and reference states.

## How wide is a quantum hydrogen nucleus?

Choose a water molecule at fixed Cartesian coordinates in ångströms. Sites 2 and 3 are the two hydrogens, numbered from one. The oxygen stays fixed.

~~~python
import aether_research as ae

water = [
    dict(el="O", x=0, y=0, z=0),
    dict(el="H", x=0, y=0.757, z=0.586),
    dict(el="H", x=0, y=-0.757, z=0.586),
]
job = dict(atoms=water, sites=[2, 3], basis="6-31g", optimize=False, harmonic=False)
pair = ae.isotope_study(job)["neo"]
for symbol in ["H", "D"]:
    print(symbol, pair[symbol]["energyHa"], pair[symbol]["nuclei"][0]["rmsA"])
print("D minus H in Ha", pair["deltaEnergyHa"])
~~~

The first number is an energy in hartrees. The second is the spatial width in ångströms of the first selected nucleus. This NEO-HF model uses a separate wavefunction for each selected nucleus. The D calculation rebuilds the nuclear basis and the electron–nucleus integrals. It can start from the electronic density of the verified H calculation. The energy difference at fixed geometry is not a vibrational transition.

## What changes along a proton coordinate?

Starting from the water example, displace the first hydrogen and compare isotope pairs at the same geometries. This is a fixed-coordinate scan. No other atoms relax.

~~~python
frames = [[water[0], dict(water[1], y=y), water[2]] for y in (0.737, 0.757, 0.777)]
scan = ae.neo_scan(frames, sites=[2, 3], basis="6-31g", workers=1)
for point in scan["points"]:
    print(point["index"], point["neo"]["deltaEnergyHa"], point["projectedInitialGuess"])
~~~

For independent process workers, place the call inside an `if __name__ == "__main__":` block in a Python script. Set `workers` to the process count. Memory and core requests apply to each worker. Start with one core per worker. Use `reuse=False` for a cold geometry comparison. A change of occupied state can give a different branch even when both solves converge.

See [timings, convergence tests and the eight-geometry malonaldehyde example](neo-scan.md) for a comparison against independent H and D calculations.

## When only the energy matters

Use the lighter calculation to trace an energy curve. Each call checks the final coupled state at full precision. It omits the converged clamped energy and nuclear profiles returned by the full calculation.

~~~python
single = ae.neo_energy(water, [2, 3], isotope="D", basis="cc-pvdz")
print(single["energyHa"], single["solver"])
series = ae.neo_scan(frames, [2, 3], basis="6-31g", energy_only=True)
print([p["neo"]["deltaEnergyHa"] for p in series["points"]])
~~~

The [verification record](neo-scan.md#energy-only-check) uses identical geometries and electronic bases to the reference inputs.

## Which vibrations absorb infrared light?

Use `ae.isotope_study(dict(job, optimize=True, harmonic=True, neo=False))["harmonic"]` for optimized harmonic spectra. Check for imaginary modes before assigning peaks. The [water study](water-hd.md) describes the separate anharmonic model and its comparison with measured fundamentals.

## Which electronic method should I use?

| Question | Starting route | Check before using the result |
| --- | --- | --- |
| Is the geometry sensible? | [GFN2-xTB](gfn2-xtb.md) for a quick screen where the optional library is available | Refine the geometry and check the electronic state |
| How much does electron correlation matter? | [Compare HF, MP2, CCSD, CASCI and quantum algorithms](method-comparison.md) | Match the geometry, basis, frozen orbitals and active space |
| What light does the molecule absorb? | [Vertical excitations](photophysics.md) | Check oscillator strengths, root identity and basis sensitivity |
| How does a lattice vibration change a crystal gap? | [Frozen phonons](vibronic.md) | Check convergence with displacement and compare the band edges |
| Is a larger active space needed? | [DMRG](dmrg.md) | Verify the optional solver, ordering and bond dimension |

[NEO theory and supported methods](neo-extended.md) · [Classical and quantum benchmark](comparison-benchmark.md)
