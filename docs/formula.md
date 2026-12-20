# Structure editor / 構造式エディター

Open **Aether-Draw.html** or choose **Edit → Structure editor**, enter a formula and select **Draw** or press Enter. Try these examples offline.

| Input | Interpretation |
|---|---|
| `H₂O`, `CH3CH2OH`, `CH3COOH` | Water, ethanol and acetic acid |
| `C2H6O` | Choose ethanol or dimethyl ether |
| `C6H6` | Benzene or hexa-1,5-diyne |
| `(CH3)2CHOH`, `CH3(CH2)4CH3` | Branched alcohol and linear alkane |
| `CC(=O)N`, `C1CCCCC1`, `c1ccccc1` | Acetamide, cyclohexane and benzene in SMILES mode |

Auto checks the local formula examples first. **CO** means carbon monoxide in Auto or Formula mode. Select **SMILES** for methanol (`CO`). A molecular formula specifies composition. The proposed structures are a small selection of common possibilities. Specify connectivity explicitly when the intended isomer matters.

### Draw and export

1. Select **Clear** for a blank page or **From 3D** for an inferred neutral molecule. Verify bond orders, charges, hydrogen positions and stereochemistry before using a generated model.
2. Drag a bond. The endpoint snaps to 30° increments and a common length. Hold Alt to place it freely. Click two vertices to join them. Select a bond tool and click an existing bond to change it. Click a second time with a wedge tool to reverse its direction. The narrow end marks the stereocentre.
3. Click a ring tool and place it on blank space, an atom or a bond for a separate, shared-vertex or fused ring. V selects Move. Shift-drag an atom in Move mode to reposition a connected component. A replaces the element, E erases. Use Space-drag and the wheel to pan and zoom. Undo and redo use Ctrl or Cmd with Z and Shift-Z.
4. Draw reaction and equilibrium arrows, add text, set charges or enter an isotope mass number. The drawing JSON preserves all marks. Reopen it with **Open…**. This format and the first V2000 MOL record are supported. MOL retains ordinary single/double/triple bonds, wedge direction, supported isotopes and charges. Reaction graphics and text are not MOL fields. Export SMILES for supported ordinary valences without stereo or use MOL for wedges.
5. Copy the transparent PNG from the toolbar or use Ctrl+C with focus on the canvas. The clipboard requires browser permission. Download a 4096 px PNG or an editable SVG as an alternative. Paste a SMILES expression or MOL text with the canvas focused. A connected drawing without stereo bonds can become an approximate 3D starting geometry. The editor refuses to discard wedge information in an automatic 3D conversion. XYZ carries coordinates only.

### Scope and API

The local parser handles up to 256 input characters, 48 drawn atoms and 160 atoms including hydrogen. Elements are H, B, C, N, O, F, Si, P, S, Cl, Br and I. It supports selected condensed groups and a [SMILES](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html) subset with single, double and triple bonds, branches, one-digit ring labels, explicit `[H]` and neutral aromatic c/n rings with assignable alternating bonds. Selected isotope and charge forms such as [13CH3] and [NH4+] work. The 3D builder excludes unsupported bracket atoms, disconnected fragments, salts and stereochemical syntax. Drawings can hold up to 512 atoms via MOL or JSON. CDX and CDXML are unsupported. CO has a dedicated neutral triple-bonded model. The proposed multiplicity is 3 for O₂, 2 for an odd electron count and 1 otherwise. Verify charge, spin and configuration independently.

The deterministic builder uses ring polygons, approximate bond distances, local angle constraints and short-range separation. The preview is a starting guess. Especially for fused or strained rings, large sketches, stereocentres and flexible chains, inspect overlaps, torsions and stereochemistry. Each calculation engine has its own size and basis limits.

```js
require('./src/model.js');
require('./src/builder.js');
require('./src/formula.js');
const result = Formula.build({text:'C2H6O', mode:'auto', isomer:1});
console.log(result.name, result.formula, result.xyz);
const sketch = Formula.parse({text:'CC(=O)O', mode:'smiles'});
const edited = Formula.to3D(Formula.layout(sketch), {addHydrogens:true});
```

Coordinates use Å. Links contain two zero-based atom indices followed by integer bond order. The zero-based isomer index selects one of the returned candidates. The graph stays local. No structure service, account or remote code is involved.

### 日本語

`Aether-Draw.html` または **編集 → 構造式エディター** を開きます。分子式・示性式・SMILES を入力して **描画** を押します。`C2H6O` ではエタノールとジメチルエーテルを選択できます。異性体候補の網羅性は保証しません。

**消去** で白紙に戻ります。結合をドラッグすると長さと角度がそろいます。Alt キーを押しながら自由に作図できます。環のツールを選び、既存の結合をクリックして縮合環を作れます。移動ツールで Shift を押しながらドラッグすると分子単位で移動できます。くさびの向きを変えるには同じ結合をもう一度クリックします。

矢印や注記も後で編集する場合は **作図を保存** を使います。MOL は V2000 の一部に対応し、立体結合を保持します。SMILES の入出力は一部の表記に限ります。貼り付け用には透過 PNG、編集用には SVG を選べます。CDX・CDXML は未対応です。3D 初期構造の生成は立体指定のない単一分子で、水素補完前 48 原子、補完後 160 原子までです。計算前に結合・電荷・立体配置・多重度を確認してください。
