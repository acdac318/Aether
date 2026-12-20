# Quantum nuclei and light

See the [current release notes](changes.md) for software and dataset versions.

Open **Calculate → NEO · Quantum nuclei** to run a closed-shell NEO-HF single point with one quantum H or D in the browser. Use a paired Desktop session for full PB4-D, multiple quantum nuclei, or **Calculate → Excited states · Emission**. **Save input** exports the job for Desktop, Python or a local runner. Check both basis and model convergence before interpreting properties.

## 水素核の量子化

1. 3D 表示で水素を選んで **Calculate → NEO · Quantum nuclei** を開きます。未選択時は最初の水素が選択されます。番号は 1 始まりです。
2. ブラウザ版では、量子核として H または D を 1 個選び、他の原子核は固定します。電子基底には STO-3G、3-21G、6-31G が使えます。「核基底と解法」には s、p の指数を初期入力しています。d を含む PB4-D と複数量子核の計算にはデスクトップ版を使います。[手法ごとの適用範囲と計算例](neo-extended.md)も参照してください。
3. **Run locally** で結合した電子・核の計算を実行します。ρ は核の平均位置を通る X、Y、Z 軸の密度断面です。RMS は平均位置まわりの 3 次元二乗平均平方根です。密度の規格化、核運動エネルギー、SCF 残差を確認してください。
4. NEO-DFT と NEO-TDDFT は最大 4 個の H/D を扱います。電子汎関数は PBE0 または B3LYP です。H のみなら epc17-1、epc17-2 を選べます。複数の H には各核の相関項を足す近似を使います。D を含む場合は **なし**（API では `epc="none"`）を明示し、比較する H 側も同じ設定にそろえます。核間と電子・核間のクーロン相互作用は残ります。
5. 各結果を JSON に保存し、核の分布を **核密度 · CUBE** で書き出します。NEO-MP2、NEO-CCSD、NEO-CCSD(T) の核密度は NEO-HF 参照状態の値です。核の質量を変えると核基底の指数も変わります。固定核 RHF からのエネルギー差だけでは同位体シフトを評価できません。

## Hamiltonian and scope

Real, nonrelativistic, gas-phase, all-electron, closed-shell reference. 2–24 atoms, H through Ar, up to 80 electronic AOs for quantum studies. Atomic coordinates use Å, energies Hartree. The nuclear basis is spherical PB4-D (4s3p2d, 23 functions per H). Deuteron exponents are scaled by the square root of the deuteron to proton mass ratio. The electronic core removes the point potential of every selected nucleus. Classical repulsion includes only clamped nuclei. Electron–nucleus attraction and pairwise nuclear repulsion use four-center Coulomb integrals with opposite signs. Each quantum nucleus has its own kinetic operator and a repulsive clamped-core potential.

NEO-HF alternates a converged electronic RHF with generalized nuclear eigenproblems. It mixes nuclear densities, verifies total-energy accounting and requires both |ΔE| < 10⁻⁹ Ha and a nuclear metric residual below 10⁻⁷. Quantum nuclei form a distinguishable Hartree product. No inter-nuclear exchange, explicit electron–nucleus correlation functional or optimization of basis centers is applied. Optional preliminary optimization acts only on the clamped electronic ground state.

NEO-FCI uses the full electronic singlet sector times one or two distinguishable nuclear spaces. The solver checks projected symmetry, eigenpair residuals and the variational bound against NEO-HF. The [memory preflight](cas-resources.md) uses the actual electronic and nuclear dimensions. Low excitations can be predominantly nuclear. The dimensionless oscillator strength is (2/3) ΔE |μ|² in atomic units with the full electron and nuclear dipole. The fixed-frame model retains a clamped nucleus. A complete free-molecule rovibronic treatment lies outside its scope.

[Multicomponent algorithms, tests and examples](neo-extended.md) cover spin adaptation, matrix-free CI, NEO-MP2, NEO-CCSD(T), NEO-CASSCF, site-additive epc17 and adiabatic NEO-TDDFT. D requires explicit `epc="none"` in both DFT methods.

References include the [PB series basis publication](https://doi.org/10.1063/5.0009233), [nuclear basis data](https://github.com/cp2k/cp2k/blob/master/data/NUCLEAR_BASIS_SETS) and a [review of NEO theory](https://doi.org/10.1021/jacs.6c15297).

## Excited states and emission

**TDA** computes vertical singlet energies, length-gauge oscillator strengths, natural transition orbital weights and electron/hole centroids. The overlap uses transition amplitudes contracted with cross-geometry AO overlap matrices on both indices. The initial state is one-based. Request neighboring roots when tracking. The BFGS line search checks the gradient and step acceptance. An overlap below 0.55 or a best-to-second gap at most 0.05 triggers smaller steps, then an error. These are diagnostics, not proof of adiabatic continuity. Near a degeneracy the single-root procedure can be inappropriate. This path uses [PySCF singlet response](https://pyscf.org/user/tddft.html) and analytic excited-state gradients. It does not implement an analytic excited-state Hessian. A vertical emission estimate is only returned after max |gradient| < 3 × 10⁻⁵ Ha/bohr. Confirm that the structure is a minimum and consider solvent and vibronic effects before comparing with measurements.

**ΔSCF** uses fixed orbital offsets from HOMO and LUMO, maximum overlap and separate unprojected and spin-projected results. Check the convergence, overlap, singlet weight and warnings before interpreting intensities or couplings. A blank coupling is undefined. See [projection, GMH and verification](photophysics.md). [Open-shell EOM-EE](eom-ee.md) is a separate electronic structure route.

## Automation

```python
import aether_research as ae

job = dict(kind="NEO-FCI", name="H2", basis="6-31g", roots=6,
           atoms=[dict(el="H", x=0, y=0, z=0), dict(el="H", x=0, y=0, z=.74)],
           nuclei=[dict(atom=2, isotope="H")])
h = ae.quantum_study(job)
d = ae.quantum_study(dict(job, nuclei=[dict(atom=2, isotope="D")]))
for r in (h, d):
    print(r["energyHa"], r["nuclei"][0]["rmsA"], r["residualHa"])
tda = ae.quantum_study(dict(kind="TDA", atoms=job["atoms"], basis="6-31g",
                            roots=3, root=1, track=True, steps=20))
```

Run `python -I -B -X utf8 bridge/theory.py --quantum < quantum-input.json` in a shell with standard input redirection. The paired study API operations are `quantumStudy` with a `job`, and `quantumReports`. For IR/NMR use `theorySpectrum` and `spectrumReports`. Only the paired Desktop bridge enforces the project budget and wall-clock limit. Projects retain all successful reports. [Page by offset and limit](study-limits.md) to fetch older results. These foreground calculations reserve the local project queue. They do not checkpoint an in-progress eigensolve. Running a job directly in Python uses local CPU and may change thread limits.

See [regression inputs and tests](../source/tests/multicomponent_test.py), [measured values](../source/examples/neo-light.json) and [experimental spectra](experiments.md).

## Eigensolver recovery

For a stalled TDA iteration with a transition space up to 384 and adequate memory, Aether reconstructs the same singlet response matrix by applying the kernel to blocks of unit vectors. It checks symmetry, diagonalizes the matrix and separately evaluates the residual on every requested eigenvector. Results must satisfy the original threshold. Each state and path step identifies the solver. This is a reliability measure and can take longer than a successful iterative solve.

In the formaldehyde test (PBE0/6-31G*, gas phase, fixed coordinates in the measurement file), two of four iterative roots missed the 10⁻⁸ residual threshold. The same matrix gave four verified positive roots after direct recovery. These values are computational regression data and do not represent experimental peak assignments.

