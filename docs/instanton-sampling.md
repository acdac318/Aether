# H/D 作用差の不確かさを減らすエネルギー計算点

`instantonSampling` は、与えた候補点からポテンシャルエネルギー面（PES）を調べる順序を提案します。目的は H と D の[固定端の虚時間経路](instanton.md)から求める L = (Sᴰ − Sᴴ)/ħ の推定分散を、単位費用当たりで大きく減らすことです。L は指数因子 exp(−S/ħ) の H/D 比の自然対数です。揺らぎの前因子、分裂幅、反応速度は計算しません。

## 実行

Python、NumPy、SciPy のある環境で Aether のルートから実行します。[例](../source/examples/instanton-sampling.json)には 2 つの移動座標と 2 つの振動座標のモデル、候補 6 点、仮定した誤差モデルを収録しています。

```python
import json, runpy
from pathlib import Path

calculate = runpy.run_path("bridge/instanton_sampling.py")["calculate"]
job = json.loads(Path("examples/instanton-sampling.json").read_text(encoding="utf-8"))
r = calculate(job)
print(r["labels"], r["logAmplitudeRatioHD"], r["priorStd"])
for point in r["selected"]:
    print(point["id"], point["pointA"], point["posteriorStd"])
```

| 入力 | 指定方法 |
| --- | --- |
| `surface` | `kind` が `instanton` の入力。H のうち D に置換する座標に `deuterate` を指定。両経路が数値検査に通らない場合は停止 |
| `gp.lengthScaleA` | 共通の PES 誤差の相関長 ℓ。正の値、単位 Å |
| `gp.amplitudeEV` | 1 点での PES 誤差の標準偏差 σ。正の値、単位 eV |
| `candidates` | 一意の文字列 `id` と、`surface.coordinates` と同じ順の座標値 `pointA`（Å）。任意の `cost` は同じ単位で比較できる正の相対費用、既定値 1。`noiseEV` は各計算の独立誤差の標準偏差（eV）、既定値 0 |
| `batchSize` | 選ぶ点数の上限。既定値 1、候補数まで |
| `cores`、`memoryMB`、`maxSeconds` | 任意。指定すると `surface` の設定に優先。メモリーの見積もりと実行時間の上限を検査 |

例の L は約 3.80002 です。ℓ = 0.11 Å、σ = 0.01 eV、計算誤差 0.0005 eV の仮定では、`start`、`end`、`right` の順に選ぶと、L の予測標準偏差は 0.09199 → 0.07633 → 0.06602 → 0.05652 と下がります。候補での電子状態計算や外部ジョブ送信は行いません。計算済みの点は候補から除き、既知データの影響を反映できる誤差モデルを使ってください。

## なぜこの点を選ぶのか

経路が停留し端点が固定されていれば、微小な PES 変化に伴う経路の移動は、作用の一次変化に寄与しません。虚時間積分を台形則で離散化し、各時刻の重みを ħ で割って w とします。等間隔なら内部点は Δτ/ħ、両端はその半分です。

    δL ≈ Σᵢ wᵢ [δV(qᴰᵢ) − δV(qᴴᵢ)]

H と D に共通の誤差を使うため、同じ座標の符号付き重みは合算できます。両経路が完全に一致すれば一次の不確かさはゼロです。共通端点の項も相殺されます。例で端点が選ばれるのは、近くの内部点のエネルギー誤差と相関するためです。

PES の誤差にはガウス過程を仮定し、共分散を K(x,y) = σ² exp(−‖x−y‖²/(2ℓ²)) とします。符号付き重みを a とすると、`priorStd` は √(aᵀKa) です。各段階で、それまでに選んだ全観測点を条件に次の値を計算します。

    分散減少量 = Cov(L, V(x))² / (Var(V(x)) + noiseEV²)
    選択スコア = 分散減少量 / cost

スコアが最大の点を選び、残りの候補の共分散を更新します。誤差ゼロの同一点を繰り返し選ぶことはありません。数値的に識別できる改善がなければ早く終了します。`selected` は選択順に `varianceReduction`、`reductionPerCost`、追加後の `posteriorStd` を返します。グラフの 0 点目は追加前の予測です。

これは固定した誤差モデルでの逐次選択です。有限予算での最適な組み合わせや、実際の誤差の上限は保証しません。座標間の距離には Å 単位のユークリッド距離を使います。相関長や誤差振幅への感度を調べ、実際に新しいエネルギーを得たら PES を更新して両経路を最適化し直してください。停留経路が別の経路に切り替わる場合や誤差が大きい場合、一次近似は破綻し得ます。

[検証](../source/tests/instanton_sampling_test.py)は `python -I -B -X utf8 tests/instanton_sampling_test.py -v` で実行できます。障壁を変化させた再最適化による感度、共分散行列を直接解いた条件付き分散、両経路の相殺、費用、観測誤差、重複点、入力の不備を確認します。
