# 実験スペクトルと分子構造を照合する

**Experiments** で実測データを開き、候補ごとに計算したピークや手持ちの標準試料と比較できます。測定ファイルの読み込みや計算はローカルで行います。単独の表は現在選んだ測定を示します。複数の測定を横断する場合は [Combined evidence](experiment-fusion.md) を開き、Compare all または Predict & compare を選びます。

## はじめて使うとき

1. 種類と入力形式を選び、ファイルを枠にドロップします。ヘッダーのない CSV は種類を指定し、ピーク表なら **Peak list**、連続波形なら **Profile** を選びます。検出下限、端点間の直線補正、FID の設定などは読み込み前に指定します。
2. 高分解能 MS の例として、**MS** と **Peak list** を選んで測定欄に `47.04914,100` を貼り付けます。これは動作確認用の合成値です。ピークを選択し、前駆イオンを [M + H]⁺、許容差を 5 ppm に設定して **Find formulas** を押します。C₂H₆O の候補からエタノールとジメチルエーテルを生成できます。両者は同じ理論同位体分布になります。
3. 分子式や SMILES からの [候補生成](formula.md)、現在の構造、XYZ、計算結果を併用できます。初期座標・結合・電荷・多重度を確認してください。候補集合は網羅的ではありません。NMR や IR 単独から未知の構造を一意に復元する機能はありません。
4. **Single point** で Web の RHF/STO-3G 一点エネルギーを、**Optimize + IR** で最適化と調和振動計算を実行できます。Web の IR は数値微分で最大12原子です。Desktop 接続時は PySCF で IR や RHF GIAO 遮蔽定数を計算できます。選択した候補または最大8候補を順番に計算します。読み込みだけでは計算は始まりません。
5. 同じ試料の IR や NMR を読み込み、基準と誤差幅を設定して順位が変わるか確認します。グラフ上で範囲をドラッグすると拡大します。ピークを押すと、帰属候補の原子や対応するモードの変位を表示します。変位は見やすいよう拡大しています。未帰属のピークには分子の割り当てを表示しません。
6. **Export analysis** で選択中の測定、候補、設定、参照ピーク、比較結果を JSON に書き出します。測定と座標を含むので共有先を確認してください。生の測定ファイル、装置設定、計算の入力・ログも別途保管してください。

## 読み込めるデータ

通常のテキストは小数点にピリオドを使い、カンマ・タブ・空白などで列を区切ります。一般の一次元データは横軸と強度の2列です。1個のテキストは最大24 MiB、1走査は最大524,288点です。

| 測定 | 形式と扱い |
|---|---|
| FT-IR | 波数 cm⁻¹ と吸光度。透過率 %T のときは専用の入力を指定し、−log₁₀(T/100) に変換します。干渉波形では等間隔の光路差 cm、試料、任意の背景を使います。直流成分の除去後にフーリエ変換し、背景があれば振幅比を吸光度に変換します。背景なしの振幅は単光束です。装置固有の位相・大気補正は行いません。 |
| NMR | ppm と強度。複素 FID は等間隔の秒・実部・虚部の3列と、観測周波数 MHz、中心 ppm が必要です。指数窓、ゼロ充填、FFT、絶対値または位相を補正した実部を使います。既知の基準物質で回転方向と軸を確認してください。 |
| Bruker | 同じ測定の fid と acqus を同時に選択します。1D 複素、AQ_mod 1 または 3、32ビット整数または64ビット実数、既知の非負 GRPDLY に限定します。整数点を除き、端数は位相補正に使用します。処理済み 1r と procs、または 2rr・procs・proc2s も対応します。XDIM ブロックが完全なものに限り、強度は相対値です。2rr は絶対値の局所極大を抽出します。生の多次元 ser は未対応です。[Bruker 形式とデジタルフィルター](https://nmrglue.readthedocs.io/en/latest/reference/bruker.html) |
| 2D NMR | 種類を先に指定し、F2 ppm、F1 ppm、符号付き強度の処理済み交差ピーク表を使います。F2 は ¹H、F1 は COSY/NOESY で ¹H、HSQC/HMBC で ¹³C です。対角線やアーチファクトは別途確認してください。 |
| JCAMP-DX | 1ブロックの XYDATA、XYPOINTS、PEAK TABLE。AFFN/PAC、SQZ、DIF、DUP、倍率と検査点に対応します。NTUPLES 等は単独表に変換してください。NMR の Hz は観測 MHz で換算します。[IUPAC JCAMP-DX 表 VI–VII](https://iupac.org/wp-content/uploads/2021/08/JCAMP-DX_IR_1988.pdf) |
| MS | m/z と強度、単一走査 MGF/MSP、mzML の指定番号の走査。mzML は CV が直接指定された非圧縮または zlib の float32/64 配列です。Numpress は未対応です。 |
| XPS / XAS / EXAFS | XPS と XAS はエネルギー eV と強度の比較、XAS は最大正勾配の位置を表示します。EXAFS は抽出済み k (Å⁻¹) と χ(k) を等間隔に入力し、kⁿ 重みと Hann 窓によるフーリエ振幅を比較します。R = πf は位相未補正で、結合距離の確定値には使えません。[XrayLarch の変換規約](https://millenia.cars.aps.anl.gov/xraylarch/downloads/xraylarch-2026-03_docs_examples/doc/xafs_fourier.html)。光電子断面積や多重散乱の計算は行いません。 |

## 帰属と数値の見方

- **IR** は正の振動数に設定した倍率を掛けます。強度がなければ位置だけを比較します。非正の振動数、停留点、構造の妥当性を確認してください。
- **NMR** は同じ計算法と基底で求めた遮蔽定数から δ ≈ σref − σ とします。基準を手入力するか、Desktop の RHF で明示的に TMS を計算します。近い値はまとめ、棒の高さにサイト数を用います。J 分裂、緩和、溶媒や配座平均は含みません。[2D NMR の相関](https://web.stanford.edu/group/chem-NMR/help_docs/2D_experiments.htm)は COSY/HMBC で結合2～3本、HSQC で1本、NOESY で設定した原子間距離以下を候補にします。これらは帰属仮説です。実際の相関強度や存在を保証しません。
- **MS** は一価イオンのみです。候補探索は中性の閉殻を仮定し、整数で非負の不飽和度を要求します。C≤60、N≤10、O≤16、任意で S≤2、Cl と Br の合計≤2。2–1200 m/z で上位50式までです。[NIST 天然同位体組成](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&isotype=all)から質量差の整数ごとに M+6 までの重心を予測し、実測と同じ相対検出下限で照合します。MS/MS 断片、同位体濃縮や異性体識別は対象外です。
- **位置スコア** は実測と計算の合成誤差幅 σ をユーザーが指定します。1D は最大256実測ピークと512予測ピークを順序を保って一対一に対応させ、標準化した差 z が3以下の重み exp(−z²/2) の合計を両ピーク数の平均で割り100倍します。MS 誤差は ppm です。2D は両軸の標準化距離が短い順に重複を除き、実測数で割ります。2D の RMSE は F2 のみです。2σ 内に別候補がある場合は曖昧と表示します。σ を ±25% 変えた範囲は仮定への感度を示します。確率や信頼区間の校正はしていません。強度のコサイン類似度は対応済みピークに限った補助指標です。
- **混合試料** は同じ種類の標準スペクトルを2～12個登録し、各上位128ピークを σ 幅のガウス関数で広げ、各最大値を1にして非負最小二乗近似します。比率は信号寄与です。標準間の類似度、残差、装置の応答係数を確認せずに濃度を推定できません。

## 計算結果の取り込みと再現

`aether.spectra.v1` JSON は name、method、atoms（el, x, y, z は Å）と、modes（frequency は cm⁻¹、intensity は km/mol、任意の displacements は3Nの平坦配列）または shieldings（atom は1始まり、el、sigma は ppm）を持ちます。原子順序と計算条件をそろえてください。

`node --test tests/experiments.test.cjs` は既知の複素 FID、2rr、干渉波形、合成 70 対 30 の既知信号、同質量異性体、実計算の水分子の振動を検証します。`tests/experiments-ui.cjs` はブラウザでの読み込みと帰属を確認します。これらのテストは未知試料の同定精度を測るものではありません。

## Local theory calculations and limits

Use a paired Desktop session or call `aether_research.spectrum(job)`. The bridge saves `spectrumReports` separately from general electronic jobs. Only closed-shell singlets with 2–24 atoms (H through Ar) and up to 160 electronic AOs are accepted. The browser-only quick calculation uses a separate solver and property set.

- IR supports RHF, B3LYP or PBE0. The analytic electronic Hessian is projected into mass-weighted normal modes. A symmetric displacement of ±0.002 bohr √u along each mode gives the dipole derivative. In atomic units the integrated intensity in km/mol is 974.88011 times its squared norm. Frequencies are unscaled. Check imaginary modes and residual gradients. On optimized water, RHF/STO-3G gave 2169.85, 4139.81, 4390.84 cm⁻¹ and 7.24, 44.28, 29.96 km/mol. H₂ has one IR-inactive mode in the same calculation.
- NMR gives absolute GIAO-RHF shielding tensors in ppm. Chemical shifts require a reference at a compatible level. Optimized gas-phase TMS at RHF/STO-3G gave mean shielding 33.67357 ppm for H and 247.19877 ppm for C. A geometry or basis mismatch can invalidate a comparison. These demonstration settings do not establish experimental accuracy. The coupled response is provided by [PySCF Properties](https://github.com/pyscf/properties) with the [included license and modification note](properties-license.md). No CC shielding or ab initio J couplings are inferred from these tensors.
  For small real RHF references with eightfold packed in-memory integrals, Aether solves the three magnetic response equations together. The antisymmetric first-order density cancels the Coulomb term. The exchange projection includes the occupied-space response to the GIAO overlap derivative. The solver checks the residual with the ordinary PySCF response operator, both before and after division by orbital energy gaps. Ineligible references, insufficient workspace, a failed Cholesky factorization or excessive residual use the original iterative CPHF path. The direct path is limited to 36 atomic orbitals and 256 occupied–virtual pairs. No field-dependent density or integral is reused across molecules.

The normal-mode convention follows [PySCF harmonic analysis](https://pyscf.org/_modules/pyscf/hessian/thermo.html). See also [IR intensities](https://cfour.uni-mainz.de/cfour/index.php?n=Main.InfraredIntensities) and [quantum nuclei and photoexcitation](quantum-study.md).
