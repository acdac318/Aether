# H/D の置換位置とトンネル経路の作用

同じ数の H を D に置き換えても、移動する水素と周囲の振動に関わる水素とでは、トンネル経路への影響が異なります。`isotopeSweep` は同じポテンシャル上で質量の組み合わせごとに[固定端の虚時間経路](instanton.md)を最適化し、無次元の作用 S/ħ を比較します。[入力例](../source/examples/isotope-sweep.json)は 4 組の座標を環状に結合した仮想モデルです。実在する水クラスターのポテンシャルや測定値を使っていません。

## 実行

Python、NumPy、SciPy のある環境で、Aether のルートから実行します。

```python
import json, runpy
from pathlib import Path

calculate = runpy.run_path("bridge/isotope_sweep.py")["calculate"]
job = json.loads(Path("examples/isotope-sweep.json").read_text(encoding="utf-8"))
result = calculate(job)
print(result["siteLabels"], result["patterns"], result["solves"])
print(result["converged"], result["massInversions"], result["warnings"])
for group in result["groups"]:
    print(group["deuteriums"], group["resolved"], group["minAction"], group["maxAction"])
for row in result["table"]["rows"]:
    if row[0] in ("HDHDHDHD", "DHDHDHDH"):
        print(row)
```

## 入力と対称性

- `surface` に `kind` が `instanton` の入力を指定します。始点、終点、ポテンシャル、虚時間の長さ、離散化は全配置で共通です。`deuterate` を true にした座標だけが置換対象になり、H は入力の `massU`（0.99〜1.02 u）、D は 2.014102 u を使います。
- 配置文字列の順序は `siteLabels` で確認できます。例では T1、S1、T2、S2、T3、S3、T4、S4 です。T は二重井戸を移動する座標、S はその移動に応じて平衡位置が変わる調和振動の座標です。
- 任意の `waterPairs` には重複しないラベルの組を指定します。各組が HD または DH のとき HDO の列に 1 を加算します。HH と DD は加算せず、組を指定しない場合は列の値が null になります。組は集計と対称性の確認に使います。
- `permutations` の各行には、置換対象のラベルを入力順にどのラベルへ写すかを列挙します。質量、始点と終点、障壁や力定数、`shiftsA`、結合、初期経路のオフセット、水素の組を保存する置換だけを受け付けます。`initialPathA` を使う場合は置換を指定できません。
- 指定した置換を繰り返して互いに移る配置をまとめ、代表配置だけで経路を解きます。`permutations` を省略するか空配列にすると、全配置を個別に解きます。対称性を使っても全 2ⁿ 行を保持するため、サイト数 n に対して必要メモリーは指数関数的に増えます。
- 最上位の `memoryMB`、`maxSeconds`、`cores` は `surface` の同名設定に優先します。時間制限は探索全体に適用し、メモリーは作業領域と保存する診断結果の見積もりで判定します。ネイティブ計算のスレッド数は起動環境で設定します。

## 出力の解釈

`table.rows` は配置、D 数、HDO 数、S/ħ、全 H からの変化、非加算成分、判定、代表配置の順です。置換したサイト集合を A、作用を s(A) = S(A)/ħ とすると、変化は Δs(A) = s(A) − s(∅)、非加算成分は Δs(A) − Σ(i∈A) Δs({i}) です。非加算成分が負なら、複数置換による変化が各単独置換の変化の和より小さいことを表します。`fullDActionChange` は全 D と全 H の作用差です。差を求めるために必要な配置が未解決なら該当値は null になります。

`representatives` には代表配置ごとの多重度、選ばれた初期経路、離散化を細かくしたときの変化、移動座標の中点通過時刻が入ります。時刻とラベルは代表配置に対応します。`groups` は同じ D 数のうち解決済みの配置を集計し、件数、最小値、最大値、幅を返します。同じ作用を与える配置が複数あると、丸め誤差で最小・最大のラベルが変わることがあります。

**質量を増やした場合の検算**では、同じ経路に対する運動項は質量を増やしても減少しないことを利用します。ある配置の作用が、その D の一部を H に戻した配置の作用より `actionTolerance` を超えて小さいとき、`massInversions` に [軽い配置, 重い配置] の組が入ります。軽い配置が複数あれば、解決済みの候補のうち作用が最大のものを報告します。両者は表で未解決になり、範囲の集計から外れます。代表経路の局所的な収束と、表の最終判定を区別してください。別の初期経路や、より細かい離散化で確認できます。

未解決の配置が 1 件でもあれば `converged` は false、`chart` は null です。全件が数値検査に通っても `physicalConvergence` は unresolved のままです。虚時間の長さ、ポテンシャルの妥当性、経路の大域的な最小性は別途確認が必要です。作用差だけから分裂幅、熱反応速度、速度論的同位体効果を確定することはできません。

## 256 配置の検証

入力例には 4 組を 1 組ずつ巡回させる置換があります。恒等操作と 3 種の回転で不変な配置の数はそれぞれ 256、4、16、4 なので、代表配置の数は (256 + 4 + 16 + 4) / 4 = 70 です。多重度 1 が 4 件、2 が 6 件、4 が 60 件となり、元の全 256 配置を復元できます。

| 配置 | D 数 | HDO 数 | S/ħ |
| --- | ---: | ---: | ---: |
| HHHHHHHH | 0 | 0 | 10.47255691 |
| HDHDHDHD | 4 | 4 | 10.59530415 |
| DHDHDHDH | 4 | 4 | 14.79558331 |
| DDDDDDDD | 8 | 0 | 14.94706683 |

例では同じ HDO 4 組でも、D が S 側にある場合と T 側にある場合で作用に約 4.20028 の差があります。全 D と全 H の差は約 4.47451 です。

[テスト](../source/tests/isotope_sweep_test.py)を Windows の同梱 Python、1 スレッドで実行しました。1 回の測定で、70 代表の計算は 2.846 秒、256 配置の個別計算は 10.325 秒でした。時間は Python 起動とモジュール読込を除く `calculate` の実測値です。両方で全 256 配置が解決し、`massInversions` は空でした。全行を照合した最大絶対差は作用と作用変化で 5.33×10⁻¹⁵、非加算成分で 8.88×10⁻¹⁵ でした。

```sh
python -I -B -X utf8 tests/isotope_sweep_test.py -v
```
