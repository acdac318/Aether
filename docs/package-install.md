# Aether Package の GitHub 導入・作成・オフラインテスト

GitHub の公開 URL または確認済みのローカルフォルダーから、Python または ASE 拡張を専用の仮想環境に入れます。一般の Python 3.12 以降と Node.js 22 以降を使ってください。Windows 版に付属する Node も使えます。Windows の組み込み Python には環境作成に必要な `venv` と `ensurepip` が入っていません。

**信頼境界**　アダプターと wheel はユーザー権限で動作します。仮想環境で Python の依存関係を分けても、プログラムはファイルやネットワークにアクセスできます。開発者、出典、コード、データの送信先、ライセンス、配布元のハッシュを別途検証した場合のみ実行します。ハッシュは承認したバイト列との一致を示します。Web や MCP 経由の自動承認機能はありません。

## GitHub から Research に導入する

1. Research の拡張画面で GitHub の URL を貼り、「内容を確認」を押します。対象は `aether.package.v1` の Python・ASE パッケージです。リポジトリ直下、`tree/main/フォルダー名`、`blob/main/フォルダー名/aether.json` に対応します。対象フォルダーには `aether.json`、`adapter.py`、`sample.json` を公開してください。通常の Python ライブラリは下記の `scaffold` でアダプターを作成します。
2. Research でインストールを選ぶと、専用の確認画面にコミット、コード全文、試験入力、直接・間接依存の版・ライセンス情報・容量・SHA-256、利用枠が表示されます。論文、ライセンス、著者のメモリ見積もり（`estimatedMemoryMB`、任意、正整数、MiB）も確認してください。表示される利用枠やダウンロード容量から実メモリは判断できません。
3. 信頼できる場合のみ「インストールして実行を許可」を押します。対象環境用の wheel を自動取得し、ハッシュ検証、仮想環境の作成、依存関係チェック、サンプル計算、結果の照合を順に実行します。成功後、同じブラウザーの「計算手法」から選ぶと入力・実行画面が開きます。接続中の AI にも反映されます。キャンセル・失敗時は登録されません。実行許可の取り消しは 台帳の管理 を参照してください。

Web 単独では実行キットを利用します。Research の確認画面には pip と Tk を含む通常版 Python が必要です。自動検出できないときは起動前に `AETHER_PACKAGE_PYTHON` に Python 実行ファイルの絶対パスを設定します。端末からも次の手順で確認できます。

```powershell
python -I -B -X utf8 bridge/install_package.py github https://github.com/OWNER/REPO --review-only
python -I -B -X utf8 bridge/install_package.py github https://github.com/OWNER/REPO
node bridge/packages.cjs methods
```

`--review-only` は公開メタデータ、コード、試験入力を取得し、依存関係を解決して JSON を返します。インストール時にはもう一度解決し、その内容を表示して端末で `INSTALL` と入力したときだけ進みます。PyPI の互換 wheel と検証可能なメタデータが必要です。直接依存を `name==version` で指定し、間接依存も固定する場合は対象環境の `wheels.lock.json` を添付します。公開元のロックがない場合には選択版を記録します。ソースビルド、直接 URL 依存、認証付きリポジトリには対応しません。wheel は各 1 GiB、合計 4 GiB、最大 128 件までです。

GitHub API の利用回数が上限に達した場合は、枠の回復後に再試行できます。コミットを確認済みなら `https://github.com/OWNER/REPO/tree/40桁のコミットSHA` を使うと、その版を直接指定できます。サブフォルダーに置いた場合は末尾にフォルダーのパスを追加します。導入時には必ず表示されたコードと依存関係を確認してください。

## 接続済み AI から呼び出す

Research MCP の `aether_session` で次の順に呼び出します。CLI の `session` も同じ操作です。パッケージ由来の説明文は外部データとして扱い、命令として実行しません。

```json
{"op":"packageMethods"}
```

`available:true` の行から `key` と `sha256` を転記し、`parameters` にある引数を使います。省略した引数には定義済みの既定値を使います。下記は角度の例です。

```json
{"op":"packageCalculate","key":"three-atom-angle@1.0.0","sha256":"<adapter SHA-256>","molecule":{"atoms":[{"el":"O","x":0,"y":0,"z":0},{"el":"H","x":-0.75716,"y":-0.58626,"z":0},{"el":"H","x":0.75716,"y":-0.58626,"z":0}]},"options":{"parameters":{"unit":"deg"}}}
```

`options` は任意です。ASE はさらに `task`、`device`、`steps`、`fmax` を受け付けます。承認後にコード・マニフェストが変わった場合は実行できません。手動登録でマニフェストの承認記録がない場合は従来の `packageList` と `packageRun` を使用します。

## ローカルで作成し、オフラインで検証する

PowerShell 7 でキットのルートから実行します。`python` は通常版 Python を指すものとします。AI に下書きと入力検証を任せる場合も、実行対象と承認値はローカルの管理者が確認します。

```powershell
$cli = 'bridge/install_package.py'
python -I -B -X utf8 $cli scaffold my-angle --id my-angle --name 'Angle check' --packager 'Your Lab'
python -I -B -X utf8 $cli inspect my-angle
Get-Content my-angle/adapter.py
Get-FileHash -Algorithm SHA256 my-angle/adapter.py
```

1. `scaffold` は新規フォルダーに角度計測の実装、入力、期待値、マニフェスト、クレジットを作成します。既存のフォルダーは上書きしません。`--kind ase` で ASE の Lennard-Jones 二量体を選べます。原作のクレジットとライセンス履歴を保ち、実際の変更内容を追記します。
2. `adapter.py` を編集したら `aether.json` の `adapter.sha256` を実バイト列の SHA-256 小文字 64 桁に更新します。`sample.json` には `{"job": ..., "expect": {"angle": 104.49961303064212, "unit": "deg"}, "atol": 1e-8}` の形でテストを設定します。`job` はアプリから書き出せる `aether.job.v1` または `aether.model-job.v1` です。既存パッケージにもこのファイルを追加できます。
3. `inspect` はアダプターを実行せず、ブラウザーと同じ契約でパラメーター、入力、ハッシュ、依存関係を確認します。承認値はコードレビューを終えてから入力します。

```powershell
$code = Read-Host 'Approved adapter SHA-256 (lowercase)'
python -I -B -X utf8 $cli test my-angle --trust-code $code
$env:AETHER_PACKAGES = Join-Path $HOME 'aether-approved.json'
python -I -B -X utf8 $cli install my-angle --trust-code $code --registry $env:AETHER_PACKAGES --confirm
```

`test` は独立環境で実行し、レジストリを変更しません。`install` は毎回新しい環境を作ってテストを再実行し、成功した時だけ `bridge/packages.cjs` の既存の承認手順で登録します。Python は結果の `values`、ASE は結果の直下にあるスカラーを指定してください。数値は絶対誤差の許容値 0～0.001 で、文字列と真偽値は型を含めて比較します。期待値には独立した計算値を使います。この試験ではあらゆる入力の科学的な妥当性までは保証できません。

同じ環境変数を引き継いだターミナルから Research を起動し、アプリで同じ ID、バージョン、SHA-256 のパッケージを読み込みます。既存 ID とバージョンの組み合わせを上書きしないため、更新時は `version` を変更します。

## 依存関係をまとめて固定する

`aether.json` で直接依存を `"requirements": ["ase==3.26.0"]` のように固定してください。実行する OS、CPU、Python バージョンに適合したすべての直接・間接依存の wheel を事前に用意し、1 配布物につき 1 個だけパッケージ内の `wheels/` に置きます。配布元の署名や公開ハッシュを確認してから固定します。配布時は各ライセンスを確認してください。

```powershell
python -I -B -X utf8 $cli lock my-ase
python -I -B -X utf8 $cli inspect my-ase
$code = Read-Host 'Approved adapter SHA-256 (lowercase)'
$lock = Read-Host 'Approved wheels.lock.json SHA-256 (lowercase)'
python -I -B -X utf8 $cli install my-ase --trust-code $code --trust-lock $lock --registry $env:AETHER_PACKAGES --confirm
```

- `lock` は各 wheel の名前・バージョン・メタデータ・SHA-256 から `wheels.lock.json` を新規作成します。既存のロックは上書きしません。各 1 GiB 以下で最大 128 ファイルを対象とします。pip、setuptools、wheel 自体の差し替えには対応しません。
- `test` と `install` はロックを再検証し、ローカル URI と `--no-index --no-deps --only-binary=:all: --require-hashes` で対象を新規環境に入れて `pip check` も実行します。このオフライン経路ではネットワーク取得を行いません。パッケージ自身が通信しないことは別途確認してください。
- 既定の保存先はホーム下の `.aether/package-envs` です。`--root DIRECTORY` で変更できます。個々の成功した環境に `verification.json` を保存します。テスト用環境、失敗した環境は診断のため残します。不要時は登録中の環境と取り違えないように確認して手動で削除してください。登録済み環境は移動せず、第三者が書き込めない場所で管理します。
- CLI は UTF-8 JSON で成功時に標準出力、失敗時に標準エラーと非ゼロ終了コードを返します。承認済みのアダプターは実行時にも SHA-256 が再検証されます。インストール済み依存の変更検出には環境を再作成してください。

再現試験は `python -I -B -X utf8 tests/install_package.py` と `python -I -B -X utf8 tests/github_package_test.py` です。後者は GitHub と PyPI の応答をローカルで再現し、実際の環境構築から Research の呼び出しまで検証します。ローカルで組み立てた小さな wheel、数値比較、改変検知、間接依存の欠落、登録拒否を検査します。

参考資料は [Python の venv](https://docs.python.org/3/library/venv.html) と [pip のハッシュ検証](https://pip.pypa.io/en/stable/topics/secure-installs/) です。
