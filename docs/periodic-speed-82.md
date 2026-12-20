# Ice Ic 128量子核での同期の削減と検証手順

2026-12-17 JST · [前回の測定](periodic-speed-81.md) · [再生した数値とハッシュ](periodic-speed-82.json) · [計算設定](periodic-stream.md)

## どこに時間がかかったか

前回の同じ Ice Ic 入力と同じ C ビルドの記録を調べた。192 原子、量子核 128 個、512 電子、384 AO、Γ 点、GTH-SZV、247³ 格子、各ランク 1 スレッド、SCF 許容差 10⁻⁸ Ha。時間は秒。

| MPI ランク | 前回のソルバー全体 | ランク 0 の integral（31 回） | ランク 0 の _sum_grid（29 回） |
|---:|---:|---:|---:|
| 4 | 151.999 | 1.540 | 2.165 |
| 8 | 182.458 | 24.086 | 25.085 |

どちらの関数の時間も通信相手を待つ時間を含む。単純に加算して短縮余地とはみなせない。今回の変更では `_sum_grid` 自体を省略しない。全ランクで各通信の前の局所処理時間と通信内の滞在時間を分けて測れるようにした。各ランクの経過時間を使い、時計の同期や反復ごとの追加バリアは要求しない。最終集計はソルバーの外で行う。

## 変更点

* 標準経路では、分散 FFT で確認済みの最終電子数を再利用する。各反復で保存値をクリアし、再評価や同位体間で古い値が混ざるのを防ぐ。未確認なら従来の積分に戻る。固定核、H、D の各終端で 1 回ずつ、全ランク合計で 361,661,352 バイトの格子読み出しと 3 回の集約を省ける。
* 試験設定 `"gridReductions": "paired"` は CPU 分散 FFT と Γ 点のスクリーニングを使う試行反復に限る。電子数の部分和を一旦保持し、場のエネルギーの部分和と独立の FP64 成分として同時に足す。最初の組は従来の 2 回の集約を併走し、一致しなければ停止する。毎回電子数を検査する。最終確認、全精度の再評価は別々に集約する。既定は `separate`。ソース更新に伴い古い実測に基づく自動選択のキーは変わり得る。
* 前回の 27 反復と同じ軌跡なら、同位体間で初回の密度を 1 回共有し、試行 22 回、全精度 4 回となる。電子数、密度差の L1 積分、場のエネルギーに関するスカラー集約は、旧版 57 回、標準 54 回、試験設定 34 回の見込み。試験設定では初回照合の 2 回を含む。約 40% 減はこの集約回数に限る。全通信量や実行時間の削減率は未測定。

## 実施した確認

6 件の単体テストに合格。前回の 4、8 ランクの保存結果から各 27 枚の占有射影行列 P と初期演算子 F₀ を読み、行をランク数で分割し、2 Tr(P) と 2 Tr(P F₀) を順次加算と二分木加算で再生した。同じ加算順で別々に足した場合との符号付き縮約の差は両方とも 0 Ha、電子数の 512 からの最大差は 2.274 × 10⁻¹³ e。再生にはそれぞれ 0.382 秒、0.359 秒を要した。これらは集約の算術テスト用の値であり、実格子の部分和、自己無撞着な電子エネルギー、SCF 所要時間には使えない。

同時実行中の別研究が 18 論理 CPU を使用していたため、新しい MPI 本計算は起動していない。変更後の電子状態、収束履歴、実時間の一致・改善は未確認。前回の物理収束判定は `unresolved` のまま。単一計算 10 倍、研究全体 100 倍はいずれも未実証。

## 再現と次の実測

前回のアーカイブを展開し、今回の差分を重ねる。BLAS と OpenMP は各 1 スレッドに固定する。保存データの再生には MPI 実行は不要。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I -B tests/periodic_grid_reductions_test.py
python -I -B work/performance82/measure.py
```

次は計算資源が空いた時に、前回と同じ環境、同じ `AETHER_PAIRED_ADJOINT=1` ビルドを指定して実測する。下記は試験設定の 4 ランクの例。標準経路は元の `work/ice-ic-128.json` を使い、出力先を別にする。8 ランクでは比較対象を `final8.json`、`statesFinal8.npz` に替える。全ランクの計測は診断用とし、時間比較は両方とも同じ計測設定で行う。

```sh
# 前回と同じ Linux Arm64 向けビルドが手元にない場合だけ作成する。
if [ ! -f work/performance81/pair/release.so ]; then
    mkdir -p work/performance81/pair
    zig cc -target aarch64-linux-gnu -O3 -Werror -ffp-contract=off -fPIC -nostdlib -shared -s -DAETHER_PAIRED_ADJOINT=1 bridge/gamma_radial.c -o work/performance81/pair/release.so
fi
echo 'c11e6f97842d8d7b1f7ff05cc8a0b2c6d423d5f36807228da655afc3c5637c1d  work/performance81/pair/release.so' | sha256sum -c - || exit 1
export OPENBLAS_CORETYPE=ARMV8 NPY_DISABLE_CPU_FEATURES=SVE
export AETHER_RADIAL_LIBRARY="$PWD/work/performance81/pair/release.so"
export AETHER_MPI_PROFILE_ALL=1 AETHER_NEO_TRACE=1
d=work/performance82
mpiexec -np 4 python -I -B tests/ice_ic_solver_states.py "$d/ice-paired.json" "$d/profile4.json" "$d/states4.npz" >"$d/run4.json" 2>"$d/run4.log"
python -I -B tests/ice_ic_audit.py work/ice-ic-128.json work/performance81/steady.json "$d/run4.json"
```

確認対象は `acceleration.pairedGridSteps`、`profile4.ranks.json` の実通信回数と各ランクの時間、全反復のエネルギー・残差、H/D 差、核係数、`states4.npz` 内の `projectors` と `firstOperatorHa` の全要素。保存データ再生の一致だけで試験経路を既定にしない。
