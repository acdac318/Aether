# PySCF advanced calculations / 拡張計算

Research 版のジョブ管理で **PySCF** を選び、手法と基底を設定して「PySCF」の詳細を開きます。単体 HTML では入力条件を準備できます。実行には同梱版または [PySCF サーバー](pyscf.md) を使います。各設定は入力 JSON の `pyscf` 内に保存されます。ジョブの詳細には実際の参照状態、設定、計算値を表示します。

## First calculation / 活性空間を試す

中性一重項 H₂ を 0.74 Å にし、手法を **SC-NEVPT2**、基底を **6-31G**、一点計算にします。活性電子数と活性軌道数はそれぞれ 2、軌道番号を `[1,2]` にします。結果の **CAS(2, 2)** に自然占有数、CASSCF エネルギー、動的相関補正が表示されます。

```json
{"atoms":[{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.74}],"charge":0,"multiplicity":1,"basis":"6-31g","method":"nevpt2","task":"sp","cores":1,"memoryMB":1024,"pyscf":{"activeElectrons":2,"activeOrbitals":2,"activeIndices":[1,2]}}
```

これを `job.json` として保存すれば、端末からも実行できます。

```sh
python3 -I -X utf8 -B bridge/jobs.py < job.json
```

PowerShell 7 では次の形です。

```powershell
$OutputEncoding = [System.Text.UTF8Encoding]::new($false)
Get-Content -Raw -Encoding utf8 job.json | python -I -X utf8 -B bridge/jobs.py
```

## Methods and result conventions

| Method / option | Computation | Read the result |
|---|---|---|
| `casci`, `casscf`, `nevpt2` | Fixed-orbital CASCI or [single-state and weighted singlet](cas-resources.md) [CASSCF](https://pyscf.org/user/mcscf.html) with the FCI solver. RHF or ROHF reference. Optionally add [strongly contracted NEVPT2](https://pyscf.org/user/mrpt.html) for root 0. | `activeSpace.energy` is CASSCF. Add `activeSpace.correction` once to recover `energy`. Natural occupations are descending eigenvalues of the active 1-RDM. The final spin must agree with the requested multiplicity. |
| `eom-ee`, `eom-ip`, `eom-ea` | [RHF-based EOM-CCSD](https://pyscf.org/user/cc.html) for singlet excitations, ionization or electron attachment. Set `roots` from 1 to 30. | `energy` is the CCSD ground-state energy. `eom.deltaEV` stores signed differences in eV. EA uses E(N+1) − E(N), the negative of the conventional electron affinity. Oscillator strengths are unavailable for this path. |
| `rpa` | PySCF [direct RPA](https://pyscf.org/_modules/pyscf/gw/rpa.html) from a closed-shell RHF reference, default imaginary-frequency integration and auxiliary basis. | `energy` includes the RPA correction. The RI checkbox refers to the SCF reference. |
| `b2plyp` | RKS with 53% HF exchange, 47% B88 exchange and 73% LYP correlation, then 27% MP2 correlation using those Kohn–Sham orbitals. | `scfEnergy` precedes the perturbative step. No empirical dispersion correction. |
| `eom-ee` with multiplicity ≥ 2 | [Spin-conserving EOM-EE-UCCSD](eom-ee.md) from a UHF reference. | Signed excitation energies and right-vector residuals. ΔMₛ = 0 does not assign total spin. |
| `rohf` | Restricted open-shell HF single point or optimization. | Orbitals include singly occupied levels. Check the internal stability test, charge and multiplicity. |
| `ghf`, `soc` | [Generalized HF](https://pyscf.org/_modules/pyscf/scf/ghf.html) with two-component spinors. The optional one-electron spin–orbit operator requires nonzero CRENBL spin–orbit channels. | Multiplicity is nominal. GHF can mix α and β and change spin. Atomic `spinVectors` are Mulliken populations of the Pauli matrices. α/β counts are null. |

Use a vacuum reference without ECP for these CAS paths. The SCF reference supplies orbital energies, Mulliken charges, dipole and the top-level spin value. The active-space spin appears separately. Leave `activeIndices` empty to start immediately after the inactive doubly occupied orbitals. Explicit 1-based indices specify the initial orbital subset. Occupations can change as the orbitals optimize. Inspect symmetries, occupations and competing roots. The [CAS preflight](cas-resources.md) estimates working memory from the determinant count. RI must be off for CASCI, CASSCF, NEVPT2, B2PLYP, RPA and EOM.

Additional [LibXC functionals](https://pyscf.org/user/dft.html) use keys `m06`, `m06l`, `m06-2x`, `m06hf`, `mn15`, `mn15l`, `tpss`, `tpssh`, `revtpss`, `scan`, `r2scan`, `blyp`, `bp86`, `b97`, `pbesol`. Test grid convergence, especially with Minnesota functionals. The installed PySCF and LibXC builds must supply all requested derivatives.

## Basis and ECP data / 混合基底・相対論

Use `basisMap` for atom-specific and element-specific overrides. For example `{"Fe":"def2-tzvp","2":"def2-svpd"}` uses def2-TZVP on iron and def2-SVPD on the second atom in the input. A numeric key always takes priority. In the form choose an atom, a basis and **Set atom basis**. All basis names are restricted to built-ins. Input arrays and filenames cannot execute code.

The 22 basis keys comprise `sto-3g`, `6-31g`, `6-31g*`, `6-31g**`, `6-31+g*`, `6-31++g**`, `6-311g**`, `6-311++g**`, `cc-pvdz`, `cc-pvtz`, `cc-pvqz`, `aug-cc-pvdz`, `aug-cc-pvtz`, `def2-svp`, `def2-svpd`, `def2-tzvp`, `def2-tzvpd`, `def2-tzvpp`, `def2-tzvppd`, `def2-qzvp`, `ano-rcc`, `crenbl`. Check element coverage. ANO-RCC provides an all-electron option for scalar X2C when supplied by PySCF. Diffuse functions can introduce near-linear dependence.

- For lanthanides and actinides try `basis:"crenbl"` with `pyscf.ecp:"crenbl"`. The driver checks the number of replaced electrons against each atom in PySCF. Helium needs a different basis. CRENBL and def2 can coexist on different atoms. In that case select `crenbl`. For SOC use CRENBL for every ECP and verify the actual operator. Some elements including U lack the required spin–orbit terms in the tested table.
- Scalar ECP jobs support HF or DFT single points and optimizations subject to the method limits. GHF requires a conventional vacuum single point with MINAO and no Newton iteration. ECP spin–orbit is limited to the supplied one-electron operator. No two-electron SOC, DKH, ZORA, multiplet assignment or state interaction is included.
- 独自 ECP は `ecp:"custom"`、`ecpMap` に元素または入力順番号を指定します。値は PySCF のスカラー ECP 配列 `[coreElectrons,channels]` です。偶数個の内殻電子を置換し、価電子を最低 1 個残します。各チャネルは `[l,powers]` で、局所項 −1、s 項 0、p 項 1 の順です。各 `powers` は動径次数 0～6 の 7 配列で、各次数に `[exponent,coefficient]` を並べます。係数と対応する価電子基底は利用者が検証してください。型と数値範囲の確認だけでは物理的妥当性は保証できません。既存の表からの変換例は以下です。

```python
from pyscf import gto
import json
ecp = gto.basis.load_ecp("crenbl", "Li")
for _, powers in ecp[1]:
    for rows in powers:
        for primitive in rows:
            del primitive[2:]  # scalar coefficients only
print(json.dumps({"Li": ecp}))
```

LiH の例では Li に CRENBL を選び、出力を ECP 数値配列欄に貼り付けます。PySCF にファイルパスや式は渡しません。MCP では数値 ECP 配列の入力を提供していません。

## SCF, symmetry breaking and vibrational analysis

- **安定性解析** は `stability:"internal"` で真空中の RHF、UHF、RKS、UKS 一点計算に対する [SCF 解の内部安定性](https://pyscf.org/user/scf.html) を確認します。`"both"` は RHF・UHF の外部安定性も調べます。負の曲率を検出しても解は変更しません。安定という判定は大域的最低エネルギーの保証ではありません。
- **自動収束制御** は `autoNewton:true` で通常 SCF が反復上限までに収束しなければ、有限な最後の密度行列から Newton 法で再開します。`newtonFallback` が true の場合に切り替わっています。AutoTRAH と異なるアルゴリズムです。`diisSpace` は 2～32、初期密度 `guess` は minao、atom、hcore、huckel、sap から選択できます。SGX は Newton 併用不可です。
- **Broken symmetry** は離れた H₂（2 Å、UHF、一重項）で `spinSeed:[1,-1]` を試してください。各原子に −1～1 の偏りを与えて初期 α・β 密度を再規格化します。最終的な原子スピンは拘束しません。DFT で指定すると UKS になります。確認には `spinPopulations` と ⟨S²⟩ を使います。
- **軌道入れ替え** は UHF または UKS 一点計算の詳細で、スピン別に占有・空軌道のエネルギーを見ながら選択し、IMOM ボタンを押します。新規条件を確認してからキューに追加します。入力例は `swapAlpha:[1,2]` です。α・β ごとに 1 個ずつ指定できます。SCF 参照状態を再計算し、昇位した占有部分空間との初期最大重なりにより軌道を選びます。縮退軌道の順番は変化し得ます。スピン初期偏りと併用できません。
- **同位体** は `masses:[2.0141,0]` のように入力順で u 単位の質量を与えます。0 は元素の既定質量です。`numericalHessian:true` は各方向 ±0.001 bohr の中心差分を対称化します。N 原子で追加勾配は最大 6N 回です。ddCOSMO 中ではこの設定が必須で、全変位を計算します。
- **等価な変位の再利用** は真空中の小分子（2～6 原子、160 AO 以下）の独立した CPU 計算で動作します。閉殻 RHF、PBE、PBE0、B3LYP が対象です。占有・空軌道の間隔が 0.05 Ha より大きいときに限り、二原子分子の並進と、核配置・基底・参照密度が保たれる座標面の鏡映を調べます。勾配の原子順と符号を復元してから元の差分と質量重み付けを適用します。質量が異なっても電子の問題が等価なら利用できます。DFT の勾配には格子応答を含めます。格子の収束と電子状態の連続性は別途確認してください。`AETHER_DISPLACEMENT_SYMMETRY=off` で全変位と比較できます。
- **解析 Hessian** は小分子の通常の全電子 RHF と整数占有の開殻 UHF で、固定軌道項の並進不変性を利用します。α と β の軌道応答は全原子について計算します。`AETHER_HESSIAN_SUM_RULE=off` で全中心を明示的に計算できます。スピン汚染や電子状態の安定性は元の SCF 解に依存します。

## Reproducibility

Verified locally on PySCF 2.15.1 for Windows with one thread. Values below are regression checks for the particular geometries. Energies are in Ha unless specified.

| System | Calculation | Result |
|---|---|---:|
| H₂ 0.74 Å | CASSCF(2,2)/STO-3G, full CI cross-check | −1.1372838345 |
| H₂ 0.74 Å | CASSCF(2,2)/6-31G | −1.1462344231 |
| H₂ 0.74 Å | SC-NEVPT2(2,2)/6-31G | −1.1494370369 |
| H₂ 0.74 Å | EOM-EE-CCSD/6-31G, first singlet | 15.308991 eV |
| H₂ 0.74 Å | EOM-IP-CCSD/6-31G, checked against exact two-electron FCI and one-electron energy | 16.193831 eV |
| H₂ 0.74 Å | B2PLYP/6-31G | −1.1604066058 |
| H₂ 0.74 Å | dRPA@RHF/6-31G | −1.1551015310 |
| H₂ 2.0 Å | RHF/STO-3G | externally unstable |
| H₂ 2.0 Å | UHF/STO-3G, opposite atomic spin seeds | −0.9372128331 |
| Cl⁻ | GHF/CRENBL with SOC | −14.7657896074 |
| U⁶⁺ | RHF/CRENBL, 78-electron ECP | −44.2270028897 |

```sh
python3 -I -X utf8 -B tests/pyscf_advanced.py
AETHER_TEST_PYSCF_BIN=/absolute/path/to/python3 node --test tests/pyscf-advanced.test.cjs
node tests/pyscf-advanced-ui.cjs
```

The UI test needs Playwright, Chrome and a rebuilt HTML file. The regression suite also checks independent mixed-basis and custom-ECP calls, ROHF, Newton restart, SOC rejection when no operator exists, isotope scaling, numerical solvent frequencies and ECP structural optimization.
