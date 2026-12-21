# Rigid pores, adsorption and diffusion

Use [the input](../source/examples/porous.json) in Crystal properties or run the commands below from Aether with NumPy and SciPy installed. [The recorded run](porous-check.json) includes raw observables, sampling diagnostics and external input decks. The Zn–O–C lattice is synthetic. Treat its values as a software check.

~~~sh
python bridge/porous.py < examples/porous.json > pore-result.json
python tests/porous_test.py -v
~~~

## Supplying a structure

Supply three lattice row vectors in Å. Include each periodic site exactly once after expanding the CIF to P1. Use either `{"el":"C","frac":[0.2,0.3,0.4]}` or Cartesian `{"el":"C","x":2,"y":3,"z":4}` in Å. Resolve partial occupancies, guest removal, disorder and hydrogens before simulation. Replace the illustrative `hostParameters` by element using [mass in u, hard radius in Å, Lennard–Jones σ in Å, ε/kB in K]. Use `samples` equal to a power of two from 1,024 to 262,144. The input limits are 50,000 sites and 2,000,000 total trial moves. The face spacings for local GCMC must be at least twice the cutoff. The local calculation supports either orthogonal or oblique cells.

Four scrambled Sobol sets estimate the fraction of points at least one probe radius from every hard sphere. A second sequence samples the area of probe-inflated spheres in proportion to their full surface area and excludes covered points. Both include closed pockets. The diameter histogram uses twice the local distance to the nearest surface and a right-censored bin for oblique cells when the search radius is insufficient. Use Zeo++ for connected area, pore size distribution and limiting diameters.

## Comparing gases

The rigid one-site H₂, D₂, CH₄, N₂ and CO₂ models use shifted 12–6 interactions with Lorentz–Berthelot mixing. One sparse stencil of framework distances serves all gases. Each Henry coefficient in mmol g⁻¹ bar⁻¹ integrates a test particle over the whole cell. The `henrySelectivity` ratio represents infinite dilution. The classical H₂ and D₂ parameters are identical, so their classical ratio must equal one. Set `quantumCorrection` to `FH2` to add ħ²∇²U/(24 m kBT) to guest–host interactions. The host is infinitely heavy. The heat at zero loading includes the temperature derivative of this effective interaction. At low temperature this expansion may fail. [Cu-based frameworks studied with Feynman–Hibbs potentials](https://doi.org/10.1021/ja077469f) illustrate the motivation.

For finite pressure, use `gcmcMoves` of at least 1,024. The rigid host Boltzmann distribution over the Sobol points proposes insertions. With equal probability a uniformly sampled guest is proposed for removal. The forward acceptance ratio is zQ exp(−ΔUgg/kBT)/(N+1), with activity z=P/(kBT), Q the host Boltzmann integral and ΔUgg the change in guest pair energy. Deletion uses the inverse ratio. Each pressure and pure gas starts empty. Discard the first quarter of moves and inspect the eight-block standard error, acceptance and drift. Zero moves extrapolates the Henry slope through the origin.

Increase both quadrature density and chain lengths and repeat independent seeds. Check equilibration, pore connectivity, host parameters and real fluid fugacity. These screening calculations omit framework relaxation, chemical binding, multipoles, rotational states, guest–guest quantum corrections and mixture interactions. They cannot establish real molecular sieving or separation selectivity.

## External solvers

The calculation generates plain data. It never runs an external program. Use a new directory per gas, pressure and trajectory. Review the external force field, atom labels, guest definition and loading before a run. External binaries and external reference results are absent from this example.

~~~python
import json
from pathlib import Path
from bridge.porous import parse_output

x = json.loads(Path("pore-result.json").read_text())["external"]
Path("framework.cif").write_text(x["cif"])
for argv in x["zeo"]:
    print(" ".join(argv))
r = x["raspa"]
gas = "CH4"
for name, data in [("force_field",r["forceField"]),
                   (gas, r["molecules"][gas]),
                   ("simulation", r["adsorption"][gas][1])]:
    Path(name+".json").write_text(json.dumps(data, indent=2))
~~~

- [Zeo++](https://docs.rc.ufl.edu/software/apps/zeo%2B%2B/) uses the `network` command with high accuracy and its own atomic radii. Run the four printed argument lists in the folder containing framework.cif. The [command syntax](https://github.com/richardjgowers/zeoplusplus/blob/master/instructions.cc) distinguishes per-atom surface samples and total volume samples. Use `parse_output("zeo-res", text)`, `zeo-sa` or `zeo-vol` with the corresponding result file contents. Inspect the PSD file separately.
- [RASPA3](https://iraspa.github.io/RASPA3/) reads simulation.json, force_field.json, framework.cif and the gas JSON. The above example selects the second pressure in the input. The decks use the classical force field, fugacity coefficient 1 and no FH2. Review [RASPA3 input examples](https://github.com/iRASPA/RASPA3/blob/main/docs/manual/examples_basic.md) and run `raspa3` from that directory. Import a single result using `parse_output("raspa-loading", text)` or `raspa-henry`. Henry output retains mol/kg/Pa. Multiply by 100,000 to compare against mmol/g/bar.
- In another folder replace the simulation object with `r["diffusion"][gas]` for one guest in NVT. Read the self-MSD text with `parse_output("raspa-msd", text, [10,100])` only if 10–100 ps is a measured linear regime. The first two columns must give ps and total Å². The fitted slope divided by six gives the three-dimensional diffusion coefficient after unit conversion. Inspect anisotropy, trajectory lengths and independent replicas.

## Verification

The example took 1.94 s inside the solver on this Windows host with 8,192 points, four gases, five pressures and 4,096 moves per chain. At least one low-pressure H₂ chain accepted fewer than 50 moves. The loading curves are exploratory. Raising samples from 8,192 to 131,072 changed the accessible-to-probe fraction from 0.8132 to 0.8145 and the FH2 D₂/H₂ Henry ratio from 1.001737 to 1.001758. These figures measure sampling sensitivity on an illustrative cell. Seven local tests cover analytical hard-sphere limits, oblique boundaries, a dilute grand-canonical limit, the derivative of the Henry slope, isotope controls, import fixtures and validation. RASPA3 and Zeo++ were unavailable for native execution.
