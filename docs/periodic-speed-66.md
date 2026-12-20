# Ice Ic 128量子核での周期NEOの実測

2026年12月17日。192原子の同一構造で、固定核、水素、重水素の順に計算した。4 MPIランクでのソルバー全体は **1258.730 秒から 986.273 秒に短縮（1.28倍）**。単一計算10倍、研究全体100倍の目標は未達。個別処理の倍率を全体に掛けていない。

[集計結果とプロファイル](periodic-speed-66.json) · [前回の条件と実測](periodic-stream.md) · [分子SCFの比較](jobs-scf-io.md)

## 4ランクでの経過時間

| 区間 | 前回の秒数 | 今回の秒数 | 前回 ÷ 今回 |
|---|---:|---:|---:|
| 準備からコア行列完成まで | 80.041 | 59.059 | 1.36× |
| 固定核の反復 | 496.311 | 412.116 | 1.20× |
| Hの反復 | 399.104 | 281.043 | 1.42× |
| Dの反復 | 283.167 | 234.038 | 1.21× |
| ソルバー全体 | 1258.730 | 986.273 | 1.28× |
| 読み込みを含む合計 | 1265.527 | 989.637 | 1.28× |

各版1回。区間はログに出た最終反復までの時間差で、終了処理が全体に含まれる。読み込みを含む合計は MPI グループ内で計測し、OS のプロセス起動時間は含まない。両方とも WSL Linux ARM64、CPU FP64、各ランクの BLAS と OpenMP は1スレッド。前回比で分散 FFT、H/D の初回に同じ密度行列を確認したときの再利用、格子上の重なり積分の分解、新しい核場処理が入った。今回だけランク0でプロファイルを採取した。実行時の負荷にも差があるため、全体の差を特定の変更や並列効率だけに帰属できない。

## 計算結果の照合

氷則を満たし単位胞の単純な繰り返しにならない 2×2×2 の理想化 Ice Ic。酸素64、水素128。全128サイトを個別に量子化し、スーパーセルの縮約を使わない。512価電子、384電子基底、GTH-SZV、GTH-PADE、LDA/VWN、Γ点、247³格子、各サイト7個の動径ガウス関数、明示的な電子・陽子相関なし。密行列の全固有値を計算した。固定核・H・D の反復数は両方で 12、8、7。エネルギー変化 10⁻⁸ Ha 未満、演算子残差 10⁻⁷ Ha 未満、核の残差 10⁻⁸ Ha 未満を確認した。

| 照合項目 | 最大絶対差 |
|---|---:|
| 全反復のエネルギー | 2.728e-12 Ha |
| 全反復の演算子残差 | 2.684e-14 Ha |
| 最終エネルギー | 1.364e-12 Ha |
| 全バンドの固有値 | 3.961e-13 eV |
| 電子数 | 2.274e-13 |
| ギャップ | 9.948e-14 eV |
| D と H のギャップ差 | 8.704e-11 meV |
| 核の RMS 半径 | 3.331e-15 Å |
| 核軌道係数（全体の符号を揃えて比較） | 2.827e-13 |

全バンドの順序、占有境界のギャップ、電子数、核軌道の規格化とサイト対応も検査した。電子軌道そのものの重なりや別の準安定解は検査対象外。この格子での再現性を示す比較で、実験値、基底、k 点、セルサイズに関する物理的収束は `unresolved` のまま。

## 同じ MPI グループ内で核場の実装だけを入れ替えた比較

以前は逆格子の行ごとに全128核を順に参照していた。ランク0の動径表は 68,182 要素 × 128 核 × 8 バイトで約66.6 MiB。今回は1核分の約533 KiBを参照しながら最大1,024行を処理する。ARM64 では隣接する2要素を倍精度 NEON で同時に計算する。同じ動径に落ちる寄与は元の順に加算する。カットオフ、格子、核基底の省略はない。

前回収束した H の核軌道係数を入力とし、ポテンシャルを作り、分散 FFT を経て随伴写像を適用した。A を旧版、B を新版として ABBA BAAB の順に測った。各試行でランク間の最大時間を取り、各版4試行の中央値を示す。表の部分時間を足しても全体の中央値には一致しない。

| 操作 | 旧版の秒数 | 新版の秒数 | 旧版 ÷ 新版 |
|---|---:|---:|---:|
| ポテンシャル | 2.191 | 0.769 | 2.85× |
| 順方向 FFT | 0.062 | 0.060 | 1.03× |
| 核基底への射影 | 2.972 | 0.651 | 4.57× |
| 3操作の合計 | 5.302 | 1.476 | 3.59× |

全試行でポテンシャルと射影の各要素の最大絶対差はいずれも0。随伴関係の相対誤差は最大 5.481e-12。表にはセルと動径表の準備、電子密度の構築、SCF は含まれない。

## 次に時間を短縮する箇所

ランク0で `integrate` は自己時間 513.06 秒、`_gamma_density` は 342.69 秒、`Blocks.__iter__` は 64.91 秒。3関数で約 920.66 秒（ソルバー時間の約93%）を占めた。核場を適用する `apply` の自己時間は 18.88 秒だった。自己時間は関数の中から呼ぶ別の計測対象の時間を除く。全ランクの合計ではなく、ランク0での経過時間である。次の重点は原子軌道（AO）の重み付き積分と電子密度の構築に置く。

### 同一の z 方向の関数を共有する試作

`work/performance66/axis.py` では、同一の z 方向の関数を完全一致で 156 本にまとめた。各 (x,y) で格子上の AO を A = Z L と表し、疎な行列 L を使って、密度の計算を Z (L C)、ポテンシャル積分を Lᵀ (Zᵀ diag(v) Z) L に分解する。距離による打ち切りや小さい特異値の削除はない。

同じ192原子の全247³格子を4ランクで分け、固定乱数で作った128列の直交行列と正負のある試験ポテンシャルを使った。各経路1回、最遅ランクの時間。密度は 13.925 → 6.081 秒、積分は 19.926 → 13.000 秒。新経路の準備に別途 0.026 秒。密度の最大絶対差は 5.551e-16、積分行列の最大絶対差は 2.414e-14。実際の SCF 反復、補空間からの差し引きが小さくなる行の処理、別の基底やメモリ使用量の比較が残る。今回のソルバー計測にこの試作は含めていない。`mpiexec -np 4 python -I -B work/performance66/axis_control.py` で再試験できる。

## ローカルで再検証する

非公開の `work/performance66/Aether-speed-66.zip` に同じ入力、結果、ログ、両版のコードと照合用スクリプトを保存した。展開したルートから、保存結果の検査だけなら以下を実行する。必要な依存関係は前回の記録を参照。

```sh
sha256sum -c SHA256SUMS
python -I -B work/performance66/report.py
python -I -B tests/ice_ic_audit.py work/ice-ic-128.json work/ice-full65.json work/performance66/ice.json
```

以下は再計算用。ネイティブ計算を使う場合は各版を実行先でコンパイルする。この PC では Zig cc の下記フラグに `-nostdlib` を加えた。ネイティブライブラリを指定しない場合は NumPy 経路が使われる。CPU ごとに適切な BLAS 設定は異なる。

```sh
set -e
mkdir -p work/repeat
export OPENBLAS_CORETYPE=ARMV8 NPY_DISABLE_CPU_FEATURES=SVE
export MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cc -O3 -march=native -ffp-contract=off -fPIC -shared work/performance66/previous.c -o work/repeat/old.so
cc -O3 -march=native -ffp-contract=off -fPIC -shared bridge/gamma_radial.c -o work/repeat/new.so
export AETHER_RADIAL_LIBRARY="$PWD/work/repeat/new.so"
python -I -B tests/radial_kernel_test.py
mpiexec -np 4 python -I -B tests/ice_ic_radial_compare.py work/ice-full65.json work/repeat/old.so work/repeat/new.so
export AETHER_NEO_TRACE=1
mpiexec -np 4 python -I -B tests/ice_ic_solver_profile.py work/ice-ic-128.json work/repeat/profile.json > work/repeat/new.json 2> work/repeat/new.log
python -I -B tests/ice_ic_audit.py work/ice-ic-128.json work/ice-full65.json work/repeat/new.json
```

再計算で旧版も実行する場合は `AETHER_RADIAL_LIBRARY` を旧版の絶対パスにし、`four-rank-snapshot/tools/periodic_mpi.py` に同じ入力を渡す。既存の数値を再利用しない新規測定が必要な場合だけ行う。

