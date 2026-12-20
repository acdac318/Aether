# DFT の電子状態探索で格子上の原子軌道を再利用

2026年12月17日。PBE0/cc-pVDZ で初期密度を変えて電子状態を探索した。探索全体の中央値は N₂ で **4.077 秒 → 2.385 秒（1.71 倍）**、O₂ で **5.650 秒 → 4.360 秒（1.30 倍）**。全試行で、エネルギー、スピンの二乗、密度行列の要素の最大絶対差はすべてゼロだった。

## N₂ 一重項 · 1.40 Å

RKS を MINAO、原子密度、1電子近似の順に実行した。[各試行の計測値とソースの SHA-256](state-grid-cache.json)

| 測定項目 | 変更前 | 変更後 |
|---|---:|---:|
| 積分格子の構築回数 | 3 | 3 |
| 格子上の原子軌道評価回数 | 26 | 1 |
| 予熱時の原子軌道評価の合計時間 | 1.474 秒 | 0.048 秒 |
| 予熱時の格子構築の合計時間 | 0.269 秒 | 0.281 秒 |
| SCF 反復数 | 6、6、8 | 6、6、8 |

## O₂ 三重項 · 1.35 Å

UKS を MINAO、原子密度の順に実行した。⟨S²⟩ はそれぞれ 2.007916、2.007916。[各試行の計測値とソースの SHA-256](state-grid-open.json)

| 測定項目 | 変更前 | 変更後 |
|---|---:|---:|
| 積分格子の構築回数 | 2 | 2 |
| 格子上の原子軌道評価回数 | 18 | 1 |
| 予熱時の原子軌道評価の合計時間 | 1.113 秒 | 0.059 秒 |
| 予熱時の格子構築の合計時間 | 0.174 秒 | 0.186 秒 |
| SCF 反復数 | 7、7 | 7、7 |

## 再利用の条件

初期密度によって PySCF が除外する積分点は変わり得る。そこで、[状態探索](../source/bridge/electronic.py)は各初期密度から格子を独立に作る。[格子の処理](../source/bridge/aether_scf.py)は同じ SCF 内での再利用に加え、直前の収束済み SCF と条件が一致するときだけ、格子上の原子軌道値と一次導関数を次の開始点でも使う。原子と基底、積分環境、格子座標、重み、スクリーニング用配列は形状、データ型、全バイトを照合する。積分器の型、カットオフ、微分次数、基底表現も確認する。次の計算に渡すのは複製した軌道値と配列の範囲だけ。重み、格子座標、スクリーニング用配列は次の計算のものを使う。初期密度、反復履歴、収束判定は共有しない。

照合用データと原子軌道の格納量が 256 MB、設定メモリの 16%、積分器の利用可能メモリの 25% のどれかを超えるときは、開始点をまたぐ共有を行わない。同じ SCF 内では既存のメモリ制限に従って再利用する。別の探索にはデータを引き継がない。前回の[二電子積分の共有](state-integrals.md)は両比較版で有効だった。

## 測定条件

Windows x64、PySCF 2.15.1、NumPy 2.4.4、CPU 1スレッド、設定メモリ 1,024 MB、格子レベル 3、SCF 閾値 10⁻⁹ Ha。各版1回の予熱時に `Grids.build` と `NumInt.eval_ao` を計測した。探索全体の測定では計数処理を外し、旧・新・新・旧を2巡して各版4回の中央値を取った。分子生成から状態探索終了までを含み、Python 起動、事前インポート、検証用の照合は含めていない。

全試行で時間を除く状態診断の全項目と密度行列の全要素が変更前の対照と一致した。安定性検査はこの計時では無効にした。初期値の個数と異なる物理状態の個数は区別する。大規模分子、異なる格子条件や GPU での速度比、実験値への精度は未検証。

[測定スクリプト](../source/tools/state_grid_bench.py)と[テスト](../source/tests/state_grid_test.py)は Aether ディレクトリで実行する。比較元のディレクトリには直前の `aether_scf.py` と `electronic.py` を置く。

```sh
python -I -B tests/state_grid_test.py -v
python -I -B tests/state_integral_test.py -v
python -I -B tests/jobs_grid_cache_test.py -v
python -I -B tests/study_grid_cache_test.py -v
python -I -B tests/electronic_test.py -v
python -I -B tools/state_grid_bench.py --previous work/performance72/scf --out work/performance72/scf/repeat.json
python -I -B tools/state_grid_bench.py --case oxygen --previous work/performance72/scf --out work/performance72/scf/repeat-open.json
```
