# 承認した Slurm ジョブ 1 件の投入・監視・結果取得

`bridge/slurm-run.cjs` はローカル端末の管理者向け CLI です。既存の Slurm テンプレート だけを扱います。ブラウザーと Research の API には投入権限を与えません。既存の `slurm.cjs` を直接実行する場合の権限管理とは独立しています。

## オフラインの計画確認

```sh
node bridge/slurm-run.cjs plan job.sh
```

この操作では通信しません。Aether が生成した単一ノード・閉殻 RHF または PBE0 のスクリプトを再生成して照合し、入力ファイルの SHA-256、パーティション、メモリ、CPU 数と上限時間を表示します。CPU 分は CPU 数 × 制限時間です。

## 1 回分の許可

自分で管理する SSH 設定の別名、対象機関の規定、割当、消費量、利用料金を管理者が確認してください。**追加料金なしと判断できない場合はここで止めます。** CLI に請求を照会する機能はありません。`maxCost` と `noAdditionalCost` は管理者による確認の記録です。

自分だけが編集できるローカルフォルダーに、以下の形式の UTF-8 JSON を 1 件用意します。`sha256` は確認したファイルそのものの小文字 64 桁です。`partition` は入力と完全一致させ、既定パーティション使用時は空文字にします。

```json
{
  "format": "aether.slurm-permit.v1",
  "alias": "my-hpc",
  "sha256": "置換する入力ファイルのSHA-256",
  "partition": "cpu-dev",
  "maxCores": 2,
  "maxMemoryGiB": 4,
  "maxMinutes": 30,
  "maxCoreMinutes": 60,
  "maxCost": 0,
  "noAdditionalCost": true
}
```

実行環境変数 `AETHER_SLURM_APPROVAL` に許可ファイルの絶対パスを設定してください。`run` は **SSH で実際に計算を投入**します。確認済みの 1 件に限り使用します。

```sh
node bridge/slurm-run.cjs run job.sh --confirm --poll-seconds 30 --wait-minutes 60
```

許可ファイルと同じ場所に `.run` を付けた作業フォルダーを排他的に作成し、投入前に `request.json` とスクリプトを保存します。同じ許可で再投入できません。SSH の接続先確認や認証が必要な場合に設定を緩める処理はありません。

## 中断後の監視と検証

`accepted.json` のジョブ番号を確認します。監視の上限に達すると終了コード 2 で停止し、計算自体は停止しません。許可ファイルと入力を変更せず、次のコマンドで同じ番号だけを監視できます。

```sh
node bridge/slurm-run.cjs resume job.sh --confirm
```

- 投入応答が不明な場合や `accepted.json` が欠けた場合、自動再投入しません。重複を防ぐため施設側の `squeue`、`sacct` で実際の状態を確認します。異常終了で `monitor.lock` が残った場合は、他の監視プロセスが停止していることを確認した管理者が対処します。
- `COMPLETED` のときだけ結果を取得します。番号、構造、電荷、手法・基底、SCF 収束、軌道占有・原子電荷、最終エネルギーを照合し、`result.json` と検証記録 `verified.json` を保存します。受信ファイルだけが存在する状態は未検証です。既に検証済みの `resume` はローカルでハッシュを確認します。
- `node --test tests/slurm-run.test.cjs` は通信処理をすべて模擬します。実際の HPC 環境や課金システムでの動作は未検証です。
