# Local PySCF jobs / PySCF によるローカル計算

**Windows and Mac Research downloads include the Python runtime and PySCF.** Open the bundled launcher to start. For the source Kit, follow the instructions below.

Aether Kit can run local calculations with Python, PySCF and SciPy. ORCA and Gaussian are optional for this workflow. The standalone HTML uses its own smaller engine. The Kit does not include a Python distribution or the computational engines.

## Start a calculation

Use an existing Python environment containing [PySCF](https://pyscf.org/user/install.html), NumPy and SciPy. Check it in isolated mode. From the Kit directory run the appropriate job server command.

```sh
/path/to/venv/bin/python3 -I -c "import pyscf, scipy; print(pyscf.__version__, scipy.__version__)"
node bridge/jobs.cjs --pyscf /path/to/venv/bin/python3
```

For Windows with an existing PySCF environment in the default WSL distribution, supply the absolute Linux Python path.

```powershell
node bridge/jobs.cjs --pyscf-wsl /path/to/venv/bin/python3
```

Open the private localhost URL in the terminal. In **Job manager**, choose PySCF, select your system and settings, then add a job. Leave the terminal open. See job manager for log files and stopping a job. A minimal check is neutral singlet H₂ at 0.740 Å, RHF/STO-3G, single point, no density fitting. Expect about −1.1167593074 Ha.

## What runs

Read the [advanced calculation guide](pyscf-advanced.md) for 34 methods, 22 basis options, isotope masses, ECP arrays, active spaces, spinors, orbital promotion, stability checks and limitations.

| Task | Methods | Output and limitations |
|---|---|---|
| `sp` | RHF, UHF, ROHF, GHF, 20 semilocal and hybrid functionals | Total energy, SCF levels, Mulliken populations, dipole in D and ⟨S²⟩. GHF permits CRENBL spin–orbit coupling. |
| `sp` correlated | MP2, CCSD, CCSD(T), B2PLYP, dRPA, EOM-CCSD, CASSCF, SC-NEVPT2 | Vacuum, SCF reference properties. CASSCF and NEVPT2 also accept an open shell with a compatible active space. |
| `opt` | HF or DFT | Cartesian BFGS with analytic gradients, starting and accepted structures. Maximum absolute gradient below 3 × 10⁻⁵ Ha/bohr. |
| `freq`, `optfreq` | RHF, UHF or DFT | Analytic Hessian in vacuum by default. Enable numerical Hessian for ddCOSMO. Optional isotope masses in u. Frequencies in cm⁻¹, negative for imaginary modes. |
| `tda`, `tddft` | RHF, open-shell UHF, RKS or UKS | Vertical singlet excitations for restricted references and spin-conserving response for unrestricted references. Full response uses TDHF for HF and TDDFT for DFT. Returns energy in eV, wavelength in nm, transition dipole in atomic units and length-gauge oscillator strength. |

The CPU driver can reuse atomic MINAO records for conventional neutral HF or DFT starts. It projects them onto the current basis and geometry for each calculation. For ordinary RKS and UKS response at grid levels 1–5, basis values can be reused within a single response calculation if they fit the memory budget. The numerical integrator is restored on exit. The length-gauge strength uses the same transition dipole as the returned vector. Full-response roots with nonpositive signed norm are rejected. Compare summed strengths within a degenerate group because its individual eigenvectors can rotate.

Use [UHF or UKS](https://pyscf.org/user/scf.html) or ROHF for collinear open shells. DFT selects RKS for multiplicity 1 and UKS for higher multiplicity or explicit spin seeds. For spin contamination compare ⟨S²⟩ to S(S+1), with S = (multiplicity − 1)/2. Charge and multiplicity must agree with the electron count. The dipole of a charged system depends on the coordinate origin.

The desktop PySCF driver accepts 1–512 atoms and up to 16,384 orbital levels counting both spin channels. Optimization and frequencies require at least two atoms. Check actual memory and scratch requirements before larger jobs, especially [coupled cluster](https://pyscf.org/user/cc.html), active spaces and Hessians. Memory sets a target for PySCF. The operating system may allocate additional memory.

## Elements, relativity and integral approximations

| Elements | Basis policy | `pyscf.ecp` | Replaced electrons per atom |
|---|---|---|---:|
| H–Ar | See above | `none` | 0 |
| K–Kr | def2 | `none` | 0 |
| Rb–Xe | def2 | `def2` | 28 |
| Cs–La | def2 | `def2` | 46 |
| Ce–Lu | CRENBL | `crenbl` | 54 |
| Hf–Rn | def2 | `def2` | 60 |
| Fr–Lr | CRENBL | `crenbl` | 78 |

Select a basis by element or atom using `basisMap`. The table shows a typical choice. The driver supports [molecular ECPs](https://pyscf.org/user/gto.html#ecp) for HF/DFT single points and optimizations, subject to method restrictions. For neutral AuH, def2-ECP removes 60 electrons and leaves 20 active. The driver checks each core size before SCF. Transition metal spin states need separate calculations and stability checks. CRENBL spin–orbit terms require a separate GHF calculation with `soc` enabled.

For an all-electron HF or DFT vacuum single point, `"x2c":true` requests PySCF's [spin-free one-electron X2C](https://pyscf.org/user/scf.html) Hamiltonian. This does not add a spin–orbit operator. The supplied basis sets are general-purpose. Check basis suitability and relativistic property corrections before quantitative interpretation.

For single points with RHF, UHF, PBE0 or B3LYP, `"sgx":true` invokes [PySCF SGX](https://pyscf.org/user/sgx.html) with `pjs=True`. The Coulomb matrix uses density fitting and exchange uses seminumerical integration with P-junction screening. The separate `grid` level controls DFT quadrature. SGX is independent of ORCA RIJCOSX. It can run with ddCOSMO or all-electron spin-free X2C. Disable RI, Newton and recovery. Compare to conventional integrals on a representative case.

Results include `ecpElectrons`, `electrons`, `ecp`, `x2c`, `sgx` and `electronicSettings` with the PySCF version, reference, base basis, XC identifier, integrals, Hamiltonian and α/β counts. GHF has no conserved α/β counts and reports these as null.

## Settings and results

The job specification accepts these fields under `pyscf`.

| Key | Default | Range and meaning |
|---|---|---|
| `ri` | false | [PySCF density fitting](https://pyscf.org/user/df.html) with its automatic auxiliary basis |
| `integrals` | conventional | `conventional` or `fitted`. The [fitted core](fitted-core.md) accelerates HF, DFT and MP2 and corrects the fitting error with a large set. |
| `ecp` | none | `none`, `def2`, `crenbl` or `custom` |
| `sgx`, `x2c` | false, false | DF-J/SGX-K or spin-free X2C under the restrictions above |
| `frozen` | 0 | Number of lowest occupied spatial orbitals to exclude from MP2, CCSD or CCSD(T) correlation. Integer 0–256, strictly less than the doubly occupied count. |
| `grid` | 3 | DFT grid level 0–9 |
| `maxCycle` | 100 | SCF cycles, 5–1000 |
| `convTol` | 1e-9 | SCF convergence setting in Ha, 1e-12–1e-4 |
| `levelShift`, `damping` | 0, 0 | SCF level shift 0–5 Ha, mixing factor 0–0.95 for initial conventional iterations |
| `newton` | false | Second-order SCF. The optional recovery run enables Newton and allows at least 200 cycles. |
| `solvent`, `epsilon` | none, 78.3553 | `none` or [ddCOSMO](https://pyscf.org/user/solvent.html), static relative permittivity 1–200. HF/DFT energies, optimizations and numerical Hessians. |
| `roots` | 5 | 1–30 [excited states](https://pyscf.org/user/tddft.html) or EOM roots, capped by the corresponding problem size |
| `optSteps` | 60 | 1–200 BFGS iterations. Line search can require extra gradient evaluations. |

For example, neutral water has five doubly occupied RHF orbitals. With `"pyscf":{"frozen":1}`, the oxygen 1s pair stays in SCF and four pairs are correlated. The [frozen count](https://pyscf.org/user/mp.html#frozen-orbitals) counts **orbitals**, so one orbital corresponds to two electrons. The driver accepts the same setting with density fitting. It uses exactly the integer supplied, defaults to zero, and reports the count as `frozen` in the reply. A migration proposal based on [ORCA's frozen-core settings](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/frozencore.html) merits review against the original calculation.

`bridge/jobs.py` reads one JSON job from stdin and prints its final JSON after `AETHER_RESULT `. The server validates jobs separately. A job for direct use with `python -I -B bridge/jobs.py` looks like this.

```json
{"atoms":[{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.74}],"charge":0,"multiplicity":1,"cores":1,"memoryMB":512,"method":"pbe0","basis":"def2-svp","task":"optfreq","pyscf":{"grid":3,"convTol":1e-9,"ri":false}}
```

`atoms` are final Cartesian coordinates in Å. `energies` holds accepted optimization energies for optimization tasks, or the last 1000 SCF and final energies otherwise. `trajectory` includes the starting geometry. Each normal mode has a frequency, reduced mass in u and a unit-length, flattened Cartesian displacement vector in atom order. [Harmonic analysis](https://pyscf.org/_modules/pyscf/hessian/thermo.html) excludes translation and rotation. Check stationarity before interpreting a spectrum. No transition-state search, IR intensities, constraints, kinetic model, solvent Hessian or finite-temperature corrections are included. SCF convergence alone does not establish the ground state.

## PySCF-only verification and timings

The local tests in `tests/pyscf_heavy.py` checked the installed def2 sets, all three ECP core sizes, Cu²⁺, SGX and scalar X2C. Direct PySCF calls using separately specified geometries and settings serve as implementation checks. They use the same underlying scientific library as the runner. Results below use PySCF 2.14.0, def2-SVP and one CPU thread.

| Geometry | Calculation | Total energy (Ha) |
|---|---|---:|
| AuH, 1.52 Å | RHF, 60-electron ECP | −135.3424161894 |
| RbH, 2.4 Å | RHF, 28-electron ECP | −24.3270982928 |
| CsH, 2.5 Å | RHF, 46-electron ECP | −20.3798549854 |
| Cu²⁺, doublet | UHF, ⟨S²⟩ = 0.750953 | −1637.8177715964 |
| HCl, 1.275 Å | RHF, spin-free X2C | −461.1867365382 |

Run `python3 -I -B tests/pyscf_heavy.py --timings` to repeat the example below. Benzene is a regular hexagon with carbon and hydrogen radii 1.396 and 2.478 Å. The test uses PBE0/def2-SVP, DFT grid level 1, SCF tolerance 10⁻⁸ Ha and 1024 MB. Times are median wall times across three interleaved calls after loading the library, on one WSL CPU thread. They exclude installation, Python startup and UI overhead. These timings depend on this runtime and concurrent machine load.

| Integrals | Median seconds | Energy (Ha) | Difference from conventional (mHa) |
|---|---:|---:|---:|
| Conventional | 5.2593 | −231.8016040944 | 0 |
| DF | 4.1420 | −231.8016437166 | −0.03962 |
| DF-J/SGX-K | 34.8662 | −231.8016931829 | −0.08909 |

DF was faster and SGX was slower in this example. Repeat with representative molecules and tighter integration grids before choosing production settings.

## Independent comparison with ORCA

The source tests use separate, freshly created local temporary directories for each engine. Only the optional cross-check runs ORCA. Run with a licensed local installation if you want to reproduce it. From the source directory with a Python environment containing PySCF and SciPy, run

```sh
python3 -I -B tests/pyscf_driver.py
python3 -I -B tests/pyscf_crosscheck.py --orca /path/to/orca
```

Windows with PySCF in WSL can run the paired comparison using Windows Python.

```powershell
python -I -B tests/pyscf_crosscheck.py --orca orca.exe --pyscf-wsl /path/to/venv/bin/python3
```

These are measured total energies in Ha for fixed neutral singlets with def2-SVP. Water has O at the origin and H at (0, ±0.757, 0.587) Å. Methane has C at the origin and H at the four sign combinations of (±0.629, ±0.629, ±0.629) Å with positive product. All calculations use one thread and no density fitting. ORCA uses VeryTightSCF and NoRI. PySCF uses convTol 1e-10. All-electron MP2 uses [NoFrozenCore](https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/MP2.html) on the ORCA side. The additional water check uses ORCA FrozenCore and PySCF frozen=1. PBE0 uses [DefGrid3 and NoCOSX](https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/numericalintegration.html) in ORCA and grid level 5 in PySCF. The numerical quadratures differ.

| System | Method | ORCA 6.1.1 | PySCF 2.14.0 | Absolute difference (Ha) |
|---|---|---:|---:|---:|
| H₂O | RHF | −75.960975166635 | −75.960975166986 | 3.5075e−10 |
| H₂O | MP2 | −76.164589987762 | −76.164590015858 | 2.8096e−8 |
| H₂O | MP2, frozen=1 | −76.162130042697 | −76.162130070706 | 2.8009e−8 |
| H₂O | PBE0 | −76.276280307509 | −76.276270049213 | 1.0258e−5 |
| CH₄ | RHF | −40.169177376017 | −40.169177376063 | 4.6207e−11 |
| CH₄ | MP2 | −40.333938967174 | −40.333938964709 | 2.4645e−9 |
| CH₄ | PBE0 | −40.428373610476 | −40.428365789347 | 7.8211e−6 |

The preselected absolute tolerances were 2 × 10⁻⁶ Ha for RHF and MP2, 3 × 10⁻⁵ Ha for PBE0. These seven energies check only these inputs. ORCA keywords such as RIJCOSX, dispersion, solvent, chosen auxiliary bases and integration grids require separate review. Check B3LYP conventions and the local [functional implementation](https://pyscf.org/user/dft.html) before comparing energies across software versions.

## 日本語

ORCA を使わずに計算する場合は、PySCF・NumPy・SciPy を利用できる Python 環境と Node.js を用意します。上記のコマンドでジョブ管理を起動し、表示された専用 URL を開いて PySCF を選んでください。Web 単体版には Python 環境は含まれません。

重い元素には def2、CRENBL、利用可能な ANO-RCC を選べます。Ce～Lu と Fr～Lr は CRENBL を指定できます。ECP と全電子計算用のスピンフリー X2C は併用できません。SGX は PySCF の半数値交換積分と密度フィッティングによるクーロン積分を組み合わせます。上記ベンゼンの実測では通常計算より低速でした。[拡張計算の設定と注意点](pyscf-advanced.md)も確認してください。

既定では一重項の DFT は RKS、多重度が 2 以上なら UKS を使います。スピンの偏りや昇位を指定すると一重項でも UKS を使います。MP2・CCSD・CCSD(T) は閉殻の一点計算用で、既定では全電子を相関対象にします。中性の水分子で `frozen` を 1 にすると酸素 1s の電子対を凍結します。構造最適化は解析勾配と BFGS を使います。振動解析は解析 Hessian または解析勾配の中心差分を選べます。

上表は水とメタンを同じ座標・基底で計算した実測値です。全電子 MP2 の比較では ORCA 側の凍結内殻を解除し、PBE0 では COSX を無効にしました。格子や補助基底、分散・溶媒モデルなどの条件はエンジン間で異なります。移行時は各入力を個別に照合してください。

## Export and repeat

**Details → Study ZIP** records the initial and final coordinates, validated input settings, full numerical result, CSV, a draft Methods and Results note, and the input file's SHA-256 digest. Extract and open `input.json` to review the same settings before running again. Open `result.json` to inspect the result without rerunning. Original engine logs remain separate. Verify all citations against the [PySCF citation guide](https://pyscf.org/about.html) and the original sources for the methods and basis sets used.
