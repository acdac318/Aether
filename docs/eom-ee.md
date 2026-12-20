# Vertical excitations of radicals

In **Jobs**, select **PySCF**, **EOM-EE-CCSD · R/U** and **Single point**. Enter the molecular charge and multiplicity. Set the root count under PySCF options. Use conventional integrals and the CPU. Review the UHF spin expectation in the result before assigning states.

| Multiplicity | Reference | Excitations |
|---|---|---|
| 1 | RHF → CCSD | Restricted singlets |
| 2 or greater | UHF → UCCSD | Spin-conserving EOM-EE, ΔMₛ = 0 |

The open-shell calculation uses PySCF's `EOMEESpinKeep`. It requires occupied and virtual orbitals of both spins after freezing the requested number of orbitals. No ECP, RI, spin-flip, solvent, response task, geometry optimization or GPU mode is enabled for this route. Open-shell EOM-IP and EOM-EA remain unavailable.

The total energy belongs to the CCSD reference. Each root reports a signed energy difference in eV. Wavelengths are energy conversions for positive gaps. A transition's brightness cannot be inferred from its energy. This calculation does not report oscillator strengths, excited-state spin purity, vibronic structure or a broadened spectrum. ΔMₛ = 0 preserves the spin projection. It does not establish a total-spin assignment.

For each open-shell root, Aether requires the solver convergence flag and checks the right-vector residual ‖Ar − ωr‖/‖r‖ ≤ 5 × 10⁻⁵ Ha in the packed EOM basis. It rejects a missing, complex or nonfinite root. Results and CSV exports include these residuals. The spin expectation in the report describes the UHF determinant.

## Reproduce the small-system checks

```sh
python -I -B -X utf8 tests/eom_ee.py > eom-ee.json
node --test tests/eom-ee.test.cjs
```

The [reference run](../source/examples/eom-ee.json) uses PySCF 2.14.0 on Linux AArch64. Windows PySCF 2.15.1 also passed. Both used one CPU thread.

- Li doublet with 6-31G yielded three near-degenerate roots at 1.938405 eV. Full CI in the same basis with the same PySCF installation gave 1.938527 eV, a maximum absolute gap difference of 0.000123 eV after rounding up.
- Planar methyl radical with STO-3G yielded two roots near 10.002024 eV. The largest residual in the two-root run was 8.38 × 10⁻⁸ Ha. This minimal basis is a numerical smoke test. The UHF spin expectation was 0.7653 versus 0.75 for a pure doublet.
- Closed-shell H₂ at 0.74 Å with 6-31G retained the first singlet excitation of 15.308991 eV.

The examples verify numerical behavior on these geometries. Assess basis convergence, spin contamination and state character separately for each research target.
