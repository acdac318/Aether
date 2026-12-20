# Select active orbitals and average electronic states

## 軌道一覧から計算を準備する

1. たとえば N₂ の結合長を 1.10 Å にし、RHF / STO-3G で計算します。
2. **Orbitals → 活性空間を選択** で電子が入っている行と空の行を選びます。もう一度押すと選択を外せます。CAS(2, 3) は 2 電子を 3 軌道に配置する計算です。
3. CASCI は軌道を固定し、CASSCF は軌道も調整します。手法を選び、**計算設定へ** を押します。現在の構造は開き直しません。
4. 基底、電子数、多重度、1 から始まる軌道番号を確認します。CASSCF の重みを空欄にすると単一状態、`[0.75,0.25]` を入れると低い順に二つの一重項を 3 対 1 の重みで扱います。計算実行には PySCF の接続が必要です。

番号を渡した後、PySCF は RHF を再計算します。軌道係数は引き継がれません。差が 0.01 eV 未満の近い準位を一部だけ選んだ場合は確認を促します。これは状態の一致を保証する基準ではありません。近い準位の混合や順序の入れ替わり、軌道の性質、自然占有数を調べてください。開殻軌道を選ぶ場合は Job Center で多重度と活性空間を直接設定します。上記の例は操作用であり、窒素の解離を記述する空間の推奨例ではありません。

## Weighted SA-CASSCF via aether_pyscf

```json
{
  "atoms":[{"el":"Li","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":1.65}],
  "charge":0,"multiplicity":1,"method":"casscf","basis":"sto-3g","task":"sp",
  "cores":1,"memoryMB":1024,"maxSeconds":1200,
  "pyscf":{"activeElectrons":2,"activeOrbitals":2,"activeIndices":[2,3],
           "stateWeights":[0.75,0.25],"analyticGradient":true}
}
```

Weights must be positive, sum to one and fit the singlet space. Use `task:"opt"` and omit `analyticGradient` for a geometry optimization. The returned energy and gradient describe the weighted objective. Individual energies, spin and natural occupations are recorded under `activeSpace.stateRoots`. The analytic derivative contracts the optimized state's averaged densities. Individual state gradients, nonadiabatic couplings and overlap tracking during optimization remain outside this path. Weights attach to energy order, so inspect crossings with the [separate tracking workflow](state-average.md). AVAS and DMET proposals accept `spaces.calculate("SA-CASSCF",weights=[0.75,0.25],memory_mb=1024)`.

## Resource checks

For m active orbitals, the determinant count at fixed spin projection is C(m,nα) × C(m,nβ). The spin-compatible state count subtracts the dimension for the next projection. Aether estimates CI vectors, orbital links, Davidson work arrays, AO/MO transformation storage and root-dependent work before starting the solver. The GUI estimate uses the active space alone. The solver repeats the check with the actual AO count. PySCF string-address width and available memory still matter. These are estimates, not measured peak RSS or guarantees of feasibility. For NEO-CASSCF and NEO-FCI, a separate estimate includes the nuclear product basis, singlet projection and solver workspaces. Their particle and symmetry assumptions still apply.

## Reproducible checks

Run `python -I -B tests/cas_resources_test.py` with PySCF. Set `AETHER_TEST_PYSCF_BIN` to that interpreter and run `node --test tests/cas-resources.test.cjs` to exercise the local MCP adapter. `node tests/cas-orbitals-ui.cjs` tests the browser handoff with installed Chrome.

| PySCF 2.15.1, one CPU thread | Determinants | Total energy (Ha) |
| --- | ---: | ---: |
| H₂ 0.76 Å, cc-pVTZ, CASCI(2,17) | 289 | −1.17061500183 |
| Ar₂ 3.76 Å, 6-31G, CASCI(34,18) | 324 | −1053.54554208873 |
| N₂ 1.10 Å, 6-31G, CASCI(10,10) | 63,504 | −108.97145032130 |

The H₂ check reproduces a direct PySCF CASCI calculation within 10⁻⁸ Ha. The LiH example gave −7.82361473656 Ha. The axial H derivative was 0.016322106 Ha/bohr against 0.016321901 from a centered ±0.0001 Å displacement. These local regressions check implementation consistency within one engine. They do not establish physical accuracy or timing advantages.
