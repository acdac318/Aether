# 標準の分子 DFT ジョブで積分格子を再利用

2026年12月17日、分子の単一点計算を Windows x64、PySCF 2.15.1、NumPy 2.4.4、CPU 1スレッド、メモリ指定 1,024 MB で比較した。3例とも既定の格子レベル3と SCF 収束閾値 10⁻¹⁰ Ha を使用した。[全入力、個別の時間、照合結果、ソースの SHA-256](jobs-grid-cache.json)

| 対象 | SCF 反復数 | 格子上の AO 評価回数 | AO 保存量 | 変更前 | 変更後 | 速度比 |
|---|---:|---:|---:|---:|---:|---:|
| O₂ 三重項、UKS-PBE0/cc-pVDZ、密度フィッティング | 7 | 9 → 1 | 24.1 MiB | 2.520 秒 | 2.047 秒 | 1.23 倍 |
| H₂CO、RKS-PBE0/6-31G* | 9 | 11 → 1 | 46.7 MiB | 2.784 秒 | 1.750 秒 | 1.59 倍 |
| NO 二重項、UKS-B3LYP/cc-pVDZ | 11 | 13 → 1 | 23.9 MiB | 3.896 秒 | 3.199 秒 | 1.22 倍 |

この3例では、反復ごとのエネルギー、最終エネルギー、軌道エネルギー、占有、反復数、スピン、Mulliken 電荷、双極子、開殻系のスピン分布が全試行で一致した。O₂ と NO の ⟨S²⟩ はそれぞれ 2.00700 と 0.75239 だった。実験値への精度や電子状態の安定性はこの比較では検証していない。

## どの処理を省いたか

[標準ジョブ](../source/bridge/jobs.py)でも、[分子走査・分光計算](study-grid-cache.md)と同じ手順で一つの SCF 段階に限って格子上の原子軌道値と一次導関数を保存する。構造、積分格子、使用する基底がその間は変化しないため、反復ごとに変わる電子密度と交換相関項の計算に再利用できる。構造最適化の次のステップや勾配計算にデータを持ち越さない。設定メモリの 16%、積分器の利用可能メモリの 25%、256 MB のうち最小の容量を超える場合は通常の計算を続ける。

対象は標準 CPU の真空 RKS・UKS の CDIIS、EDIIS 段階で、RI も含む。各段階の `execution.stages` に再利用した格子走査の回数 `reusedGridPasses` と AO データのバイト数 `cachedAOBytes` を記録する。AO 保存量は計算全体のメモリ消費量とは異なる。Aether SCF 独自の制御、GPU、Newton、SGX、X2C、MOM、溶媒、カスタム XC、B2PLYP は従来経路を維持した。

## 測定と再現

予熱時に `NumInt.eval_ao` の呼び出しを数えた。計時時には計数を外し、変更前・変更後・変更後・変更前の順に2巡した。表は各版4回の中央値。各回とも分子の構築から結果辞書の作成までの `jobs.run` 全体で、プロセス起動と GUI は含まない。メモリや系の大きさで積分格子の分割数と再利用率は変わる。速度比はこの小分子3例での結果に限られる。

[テスト](../source/tests/jobs_grid_cache_test.py)は同じ汎関数をカスタム XC で指定した対照計算を使用し、閉殻系の解析勾配、密度フィッティングを使う開殻系、メタ GGA の計算結果を比較する。[測定ツール](../source/tools/jobs_grid_bench.py)の `--previous` には旧版の `jobs.py` と `aether_scf.py` を保存したディレクトリを指定する。

```sh
python -I -B tests/jobs_grid_cache_test.py -v
python -I -B tools/jobs_grid_bench.py --previous work/performance70/scf --out work/performance70/scf/repeat.json
```
