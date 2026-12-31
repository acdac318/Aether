# Raman & optical response / ラマン・光学応答

Use the RHF response panel with a closed-shell molecule. It generates a Python script with the current coordinates and settings. The script runs locally in a Python environment containing PySCF, NumPy and SciPy. The HTML file itself submits no job and does not execute Python.

For small closed-shell systems (3–19 atomic orbitals) the in-memory solver now batches the 18 finite fields with a refined zero-field state. It reuses the index permutations of the packed two-electron integrals and rebuilds the Coulomb and exchange map for each displaced geometry. Ordinary J/K builds check each solution. A failed check sends the entire field stencil back to conventional RHF. Raman displacements can fall back individually. The field step, normal-coordinate step and electronic convergence targets are unchanged. Small differences in the converged dipoles can be amplified in the second derivative, so check the field-step dependence of β before interpreting it.

1. 同じ RHF 基底で構造最適化した後、最終構造を開きます。**ラマン・光学応答**で基底を選び、電場刻み、波長、ラマン測定条件を設定します。
2. **計算用 Python を保存**を押し、保存先で次を実行します。Windows PowerShell 7 では Python 環境の `python.exe` を指定できます。

```sh
python -I -X utf8 -B aether-response.py > result.json
```

3. **result.json を開く**から結果を読み込みます。静的分極率 α、第一超分極率 β、指定波長の動的分極率、ラマン散乱活性と相対強度を確認できます。ラマン表は CSV で保存できます。
4. 入力 JSON だけを保存した場合は Kit の `python -I -X utf8 -B bridge/response.py response.json > result.json` でも実行できます。PowerShell 5.1 ではリダイレクトの既定が UTF-16 になるため、PowerShell 7 または `Out-File -Encoding utf8` を使用してください。

## 同位体・温度・レーザー波長を一括計算する

同じ分子構造でラマン強度を比べるときは、Python または Kit の JSON 入力で一度に計算できます。次の例は原子順 O, H, H の水です。質量の 0 は標準の平均質量を使います。

```python
from aether_research.response import run_series

water = {
    "atoms": [{"el": el, "x": 0., "y": y, "z": z}
              for el, y, z in [("O", 0., 0.), ("H", .75695, .58588), ("H", -.75695, .58588)]],
    "basis": "6-31g**", "raman": True, "wavelengthsNM": [532., 633.]
}
variants = [{"masses": mass, "laserNM": laser, "temperature": temp}
            for mass in ([], [0, 2.01410177812, 2.01410177812])
            for laser in (532., 633.) for temp in (250., 298.15)]
series = run_series(water, variants)
print(series["work"])
for case in series["results"]:
    print(case["masses"], case["settings"]["temperature"], case["lines"])
```

Kit で使う場合は `{"format":"aether.response.series.v1","template":...,"variants":[...]}` の各値に上の水分子、条件の配列を入れ、通常の `bridge/response.py` に渡します。`results` は入力順で、1件ずつ既存の結果形式です。`scfCalls` はその条件を単独で計算する場合の点数です。実際の系列の点数は `work.scfPoints`、独立計算した場合の合計は `work.independentSCFPoints` です。

変えられるのは `masses`、`temperature`、`laserNM`、`wavelengthsNM`、`displacement`、表示幅 `width` です。構造、電荷、基底関数、電場刻みを変えるときは別の系列にします。全条件を事前に検査し、いずれかが共鳴や不安定性の検査を通らなければその系列は失敗します。

固定核の電子応答と電子エネルギーの二階微分は一度だけ求めます。質量または変位幅が変わるたびに正規振動と正負の変位先を計算し直します。温度とレーザー波長は非共鳴ラマンの相対強度に反映します。この温度変更で分子構造や電子状態の熱平均は行いません。[独立実行との全条件比較](periodic-speed-91.md)も参照してください。

## Scope and numerical checks

- Vacuum RHF, closed shell, atoms H–Ar. The input accepts at most 32 atoms, 160 basis functions and 512 occupied–virtual pairs. These are software limits. Computation and memory grow rapidly with basis size.
- Static response is electronic and evaluated with the nuclei held fixed. The driver adds **+F⋅r** to the one-electron Hamiltonian, solves the SCF equations for each field and differentiates the total dipole. The Taylor convention is μᵢ(F) = μᵢ(0) + ΣⱼαᵢⱼFⱼ + ½ΣⱼₖβᵢⱼₖFⱼFₖ + … . The central stencils use six axial and twelve mixed fields. The unperturbed reference brings the total to 19 SCF calculations. The tensors in JSON use Cartesian x,y,z order and atomic units.
- The implementation uses PySCF [singlet A and B matrices](https://pyscf.org/_modules/pyscf/tdscf/rhf.html) and occupied–virtual position matrix elements D. The real TDHF tensor is 4Dᵀ[A+B−ω²(A−B)⁻¹]⁻¹D. Incident photon energy is expressed in Ha. The driver rejects singular or nonpositive reduced matrices. Use wavelengths below the first singlet resonance in photon energy. No damping, absorption, electronic resonances, frequency-dependent β or second hyperpolarizability γ are computed.
- `alphaRelativeMismatch` compares finite-field α against independent zero-frequency TDHF. An error greater than 0.5% stops the calculation. `betaPermutationMismatchAU` measures an absolute symmetry difference. Repeat with different field steps and a diffuse basis to assess convergence of β. A small mismatch alone does not establish basis convergence.
- Raman uses the [RHF harmonic modes](https://pyscf.org/_modules/pyscf/hessian/thermo.html) and static TDHF polarizabilities at positive and negative mass-weighted displacements along each vibrational mode. ΔQ is in Å√u. Two additional SCF calculations are required per mode. Isotope masses from the input affect the normal coordinates.
- The symmetric polarizability derivative R is in Å²/√u. The [nonresonant Placzek invariants](https://paoflow.org/en/stable/api/autoapi/PAOFLOW/phonon/do_ir_raman/index.html) use a = Tr(R)/3, γ² = 1.5 ‖R−aI‖² and activity S = 45a² + 7γ² in Å⁴/u. Relative Stokes line heights scale as (ν₀−ν)⁴S / {ν [1−exp(−hcν/kT)]}. The highest line is assigned 100. The UI applies Gaussian broadening for display. Negative frequencies, modes up to 1 cm⁻¹ and nonpositive scattered frequencies receive zero plotted intensity.
- A large residual gradient triggers a warning. The driver does not optimize coordinates. Check convergence of the electronic state, normal modes and displacement sensitivity before interpreting a spectrum. Relative intensities exclude experimental apparatus and solvent corrections.

## Reproduce

At H₂ 0.74 Å in STO-3G the geometry is off the RHF minimum. This test checks numerical consistency. PySCF 2.15.1 returned isotropic α(0) = 1.02209747 a.u. by finite field with step 0.001 a.u. and α(532 nm) = 1.03082321 a.u. by TDHF. The relative static mismatch was 9.49 × 10⁻⁷. The single Raman activity was 22.7640 Å⁴/u with ΔQ = 0.005 Å√u. The test compares the dynamic result to the oscillator-strength sum rule for this one-transition case and the Raman activity to an independent finite-field bond stretch. Water tests compare two field sizes for β.

```sh
python3 -I -X utf8 -B tests/pyscf_response.py
AETHER_TEST_PYSCF_BIN=/absolute/path/to/python3 node --test tests/response-ui.cjs
```

The UI test requires a current HTML build, Chrome and Playwright. It verifies that the downloaded script matches the fixed driver plus the displayed JSON before running it.
