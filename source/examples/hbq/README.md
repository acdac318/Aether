# HBQ and DBQ after photoexcitation

[Interactive comparison](https://acdac318.github.io/Aether/hbq.html) · [Method, observables and experimental sources](../../../docs/photoinduced-transfer.md)

From the source/ directory, use Python with NumPy and SciPy. The first command checks the gas-phase TDA-PBE0 and TDA-PBE electronic data, reconstructs the harmonic environment, checks stored population crossing times and reruns a 20 fs example. The second regenerates the report and CSV.

~~~sh
python examples/hbq/replay.py
python examples/hbq/report.py
~~~

To propagate the full 150 fs trajectories in a scratch copy, run the following commands. These replace the corresponding derived data files. Set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to 1 for the timing runs.

~~~sh
python examples/hbq/validate.py hybrid main
python examples/hbq/validate.py hybrid controls
python examples/hbq/paired.py hybrid
python examples/hbq/validate.py pbe main
python examples/hbq/validate.py pbe controls
python examples/hbq/validate.py hybrid timing 7
python examples/hbq/report.py
~~~

The electronic inputs come from an independent ORCA 6.1.1 installation. The PBE/def2-SVP optimized structure and harmonic Hessian are common to both cuts. Four singlet roots were requested at each point. The PBE0 cut has 41 points from −0.48 to 1.12 Å in 0.04 Å steps, with gradients every 0.08 Å. PBE uses the coarser 0.08 Å spacing and follows the bright state through a change of root. The electronic JSON files preserve the coordinate, gradients, excitations, selected roots and provenance. They allow offline replay of the dynamical calculation. No ORCA installation is required for this step.

The full calculation uses 256 matched H/D initial samples. The paired uncertainty reflects the finite sample only. Neither the position probability at a specified delay nor a count of crossings is an absolute transfer quantum yield. The simulations omit solvent, irreversible trapping and transitions between electronic surfaces. The experimental comparison uses the transfer times from [Lee, Kim and Joo](https://doi.org/10.1021/jp311884b). No experimental times are supplied to the solver.

The timing comparison uses a smaller 20 fs problem. It excludes electronic structure. The earlier vibrational pulse example uses its own model and includes assumed bath rates. Its reference solver is preserved under prior/. Those rates do not enter the HBQ calculations.
