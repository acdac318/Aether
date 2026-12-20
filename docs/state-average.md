# 状態平均 CASSCF と電子状態の追跡

Kit の bridge/state_average.py は PySCF、NumPy、SciPy を使うローカル計算コマンドです。複数の一重項に共通の軌道を状態平均エネルギーで最適化し、連続した構造で電子状態を対応付けます。ブラウザや MCP からの実行には対応しません。

## H₂ の計算例

次の JSON を Kit の直下に scan.json として UTF-8 で保存します。H₂ の結合長を 0.74 Å から 0.76 Å に変え、CAS(2,2) の二つの一重項を 7 対 3 の重みで平均します。

~~~json
{
  "format": "aether.state-average.v1",
  "charge": 0,
  "multiplicity": 1,
  "basis": "6-31g",
  "activeElectrons": 2,
  "activeOrbitals": 2,
  "orbitals": [1, 2],
  "weights": [0.7, 0.3],
  "frames": [
    {"atoms": [{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.74}]},
    {"atoms": [{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.76}]}
  ]
}
~~~

PowerShell 7 で、PySCF が使える環境の python を指定します。標準入力でも同じ JSON を受け取れます。リダイレクト先は新しいファイル名を指定してください。

~~~powershell
python -I -X utf8 -B bridge/state_average.py scan.json > states.json
if ($LASTEXITCODE -eq 0) {
    $r = Get-Content -Raw states.json | ConvertFrom-Json
    $r.frames | Select-Object frame,energy,nearDegenerate
    $r.frames[-1].roots | Format-Table root,track,energy,overlapSquared,margin,reliable
}
~~~

Python からは Kit 直下で from bridge.state_average import compute を使い、辞書を compute(job) に渡せます。計算途中に未収束、スピンの混入や次元の不整合を検出すれば失敗として停止します。

## 条件

- H～Ar、1～24 原子、1～32 構造。[活性空間のメモリ見積もり](cas-resources.md)は実際の AO 数を使います。構造間で原子の順序と元素、全体の電荷を固定します。座標は Å です。電子数は偶数で、多重度は 1 に限ります。基底は sto-3g、6-31g、6-31g**、cc-pvdz、def2-svp を選べます。
- [PySCF の CASSCF](https://pyscf.org/user/mcscf.html) を使用します。閉殻 RHF から開始し、activeOrbitals は 2 以上、activeElectrons は正の偶数です。活性空間に空きと、要求した数の一重項が必要です。
- orbitals は各構造で計算した RHF 軌道番号のリストで 1 始まりです。省略すると非活性二重占有軌道の直後から連続した軌道を選びます。各構造は独立に最適化します。構造間で RHF の軌道順や活性空間の性質が変化することがあるため、電子配置と自然占有数を確認してください。
- weights は低エネルギー順に 2 個以上の正の数を指定し、合計を 1 にします。既定値は [0.5, 0.5] です。[state_average_](https://pyscf.org/_modules/pyscf/mcscf/addons.html) に指定する重みは、その構造のエネルギー順位に付きます。状態ラベルの交換が起きると、不等重みの場合は同じ状態に異なる重みが割り当てられる場合があります。weightChanged を確認してください。
- 既定値は cores=1、memoryMB=1024、maxCycle=80 です。memoryMB は PySCF の目安です。全構造で高精度の収束や適切な活性空間を保証するものではありません。

## 読み方

frames の energy は核反発込みの状態平均エネルギー、roots の energy は各状態の全エネルギー、gapHa は同じ構造の最低根からの差です。すべて Hartree 単位です。spinSquared は ⟨S²⟩、activeNaturalOccupations は各状態の活性空間の 1 粒子密度行列の固有値です。

構造間の [AO 重なり](https://pyscf.org/_modules/pyscf/gto/mole.html) を MO 基底に変換し、非活性二重占有軌道も含む α と β の Slater 行列式の重なりを小行列式で求めます。これを実 CI 係数で縮約した符号付き多電子重なりが overlapFromPrevious です。行が前の根、列が現在の根です。座標の平行移動、回転、原子の入れ替えは自動補正しません。細かい構造間隔と共通の座標系を使用してください。

|値|意味|
|---|---|
|root|現在のエネルギー順位。1 始まりです。|
|track|重なりの絶対値の二乗の総和を最大化する一対一の対応を、先頭の構造からつないだラベルです。|
|overlapSquared|対応する前後の状態の重なりの二乗です。波動関数の符号反転に依存しません。|
|margin|二乗値と、同じ行または列にある最も強い別候補の二乗値との差です。|
|reliable|既定では二乗値が 0.5 以上、差が 0.1 以上、同点なし、近接した根もなく、前段までの対応が信頼できる場合だけ true です。minOverlapSquared と minMargin で閾値を変更できます。|

根のエネルギー間隔が 10⁻⁵ Ha 未満の場合は nearDegenerate が true となり、全ラベルを慎重に扱います。一度不確かになったラベルは後続の構造でも不確かなままです。これは重なりによる事後解析です。非断熱結合の計算、励起状態の時間発展、状態交差付近での一意なラベル決定は行いません。

## ローカル検算

Windows の PySCF 2.15.1 で、上の例の状態平均エネルギーは −0.9633561959 と −0.9653793395 Ha でした。0.74 Å で二根は −1.1316009586 と −0.5707850831 Ha です。等重みで基底を STO-3G にした場合、0.74 Å での二根は −1.1372838345 と −0.1683524330 Ha でした。全軌道が活性になるこの小さな例では、同じ PySCF で Mₛ=0 の全状態を対角化し ⟨S²⟩ で選んだ一重項とも照合できます。LiH の 1.60 → 1.61 Å の例では、非活性二重占有軌道を含む重なりを確認しました。

~~~powershell
python -I -X utf8 -B tests/pyscf_state_average.py
~~~
