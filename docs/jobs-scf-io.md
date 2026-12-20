# 分子計算の反復中に発生する一時書き込みの削減

2026年12月17日、Windows x64 版の Python、PySCF 2.15.1、NumPy 2.4.4 を使い、CPU 1スレッド、メモリ指定 1,024 MB で比較した。[全入力・各試行の時間・照合した項目](jobs-scf-io.json)

[分子ジョブの実行処理](../source/bridge/jobs.py)では、PySCF が既定で毎反復保存していた一時 HDF5 の SCF データを読み戻す工程がなかった。内部生成した計算オブジェクトにだけ `mf.chkfile = None` を設定した。PySCF のコンストラクタは空の一時ファイルを作る場合がある。Aether で明示的に保存する波動関数、密度行列、積分と最適化の採用ステップは [wave_asset.py](../source/bridge/wave_asset.py) が引き続き記録する。

| 対象 | PySCF の反復保存回数 | 変更前 | 変更後 | 速度比 |
|---|---:|---:|---:|---:|
| NO 二重項、UHF/cc-pVDZ | 18 → 0 | 0.539 秒 | 0.119 秒 | 4.53 倍 |
| N₂ 結合長 1.65 Å、RHF/cc-pVDZ、Aether SCF auto | 9 → 0 | 0.286 秒 | 0.073 秒 | 3.90 倍 |
| H₂CO、PBE0/6-31G*、格子レベル 0 | 10 → 0 | 0.505 秒 | 0.252 秒 | 2.01 倍 |
| H₂O 構造最適化、RHF/3-21G、SCF 7回 | 50 → 0 | 1.273 秒 | 0.176 秒 | 7.25 倍 |

予熱時に各版の `SCF.dump_chk` 呼び出しを計数した。計時中は計数を外し、旧・新・新・旧を2巡した。表は各版4回の中央値。各試行は新しい分子の構築から結果辞書の作成までの `jobs.run` 全体で、Python プロセス起動、事前のライブラリ読み込み、GUI、明示的な波動関数保存は含まない。全試行のエネルギー履歴、軌道エネルギーと占有数、スピン、電荷、双極子、適用時の最適化軌跡と最大勾配は、変更前の対照と数値が完全に一致した。SCF エネルギー閾値は各例とも 10⁻¹⁰ Ha。

高速化の大きさは、計算時間に占める一時ファイル入出力の割合に依存する。大規模系、他のファイルシステム、GPU や MPI での速度比は未検証。N₂ の引き伸ばした制限解の安定性、H₂CO の積分格子収束や実験値への一致を判定する試験は含まない。

## 再実行

旧版の `jobs.py` と同じディレクトリに、比較対象と同じ `aether_scf.py` を置く。この PC で保存した比較元は `work/performance66/scf/jobs-before.py`。出力先には新規ファイル名を指定する。

```sh
python -I -B tests/jobs_scf_checkpoint_test.py -v
python -I -B tools/jobs_scf_io_bench.py --previous work/performance66/scf/jobs-before.py --out work/performance66/scf/repeat.json
```

[回帰テスト](../source/tests/jobs_scf_checkpoint_test.py)は PBE、MP2、CCSD、CASCI、CASSCF、NEVPT2、Aether SCF での構造最適化、最大重なり法の基準状態と励起配置について、実際に一時保存を有効にした対照計算と比較する。別の試験で Aether の保存ファイルから密度と対称圧縮積分を復元し、再収束したエネルギーを照合する。
