#!/usr/bin/env node
'use strict';

// Standalone optional CLI. No client secrets or SSH keys are read by Aether.
const {spawnSync} = require('node:child_process');
const fs = require('node:fs');
require('../src/cluster.js');
const {inspect, readResult} = globalThis.Cluster;

const usage = `Aether · Slurm
  node bridge/slurm.cjs inspect job.sh
  node bridge/slurm.cjs submit my-hpc job.sh --confirm
  node bridge/slurm.cjs status my-hpc 12345
  node bridge/slurm.cjs fetch my-hpc 12345 result.json

inspect はオフラインで実行します。submit は SSH で実際にジョブを投入します。
送信先、分子情報、割当、料金を確認してから --confirm を付けてください。`;

const args = [
  '-T', '-o', 'BatchMode=yes', '-o', 'StrictHostKeyChecking=yes',
  '-o', 'ClearAllForwardings=yes', '-o', 'ForwardAgent=no', '-o', 'ConnectTimeout=15'
];
const dir = '"$HOME/.aether-jobs"';

function cleanMessage(message) {
  return String(message).replace(/[\u0000-\u001f\u007f-\u009f]/g, ' ').trim().slice(0, 512);
}

function remote(alias, command, input) {
  const result = spawnSync('ssh', [...args, alias, command], {
    shell: false, windowsHide: true, encoding: 'utf8',
    input: input || '', timeout: 60000, maxBuffer: 2 * 1024 * 1024
  });
  if (result.error) throw result.error;
  if (result.status !== 0) {
    throw new Error('SSH またはリモート処理が失敗しました。' + cleanMessage(result.stderr));
  }
  if (result.stderr) console.error(cleanMessage(result.stderr));
  return result.stdout;
}

function readJob(file) {
  const stat = fs.statSync(file);
  if (!stat.isFile() || stat.size >= 128 * 1024) throw new Error('128 KiB 未満のジョブファイルを指定してください。');
  return inspect(fs.readFileSync(file, 'utf8'));
}

function run(argv, ssh = remote) {
  if (!argv.length || argv[0] === '--help') return usage;
  const [action, alias, id, value] = argv;
  if (action === 'inspect' && argv.length === 2) {
    return JSON.stringify(readJob(alias).job, null, 2);
  }
  // Only known command templates, literal SSH aliases and decimal job IDs
  // can reach the shell on the remote side. Local file paths never reach SSH.
  if (!alias || !/^[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}$/.test(alias)) {
    throw new Error('SSH 設定に登録した接続先の別名を指定してください。');
  }
  if (action === 'submit') {
    if (value !== '--confirm' || argv.length !== 4) throw new Error(usage);
    const {script} = readJob(id);
    const command = `set -eu; umask 077; mkdir -p ${dir}; cd ${dir}; sbatch --parsable`;
    try {
      const response = ssh(alias, command, script).trim();
      const match = /^([1-9][0-9]{0,11})(?:;[A-Za-z0-9_.-]+)?$/.exec(response);
      if (!match) throw new Error('ジョブ ID を取得できませんでした。' + cleanMessage(response));
      return `Slurm がジョブ ${match[1]} を受け付けました。\nnode bridge/slurm.cjs status ${alias} ${match[1]}`;
    } catch (error) {
      throw new Error(error.message + '\n重複投入を避けるため、再試行前に接続先の squeue と sacct を確認してください。');
    }
  }
  if (!id || !/^[1-9][0-9]{0,11}$/.test(id)) throw new Error('数値の Slurm ジョブ ID を指定してください。');
  if (action === 'status' && argv.length === 3) {
    const command = `state=$(squeue -h -j ${id} -o %T 2>/dev/null) || state=""
if [ -n "$state" ]; then printf '%s\\n' "$state"; else sacct -n -X -j ${id} -o State -P; fi`;
    const state = cleanMessage(ssh(alias, command));
    if (!state) throw new Error('ジョブがキューまたは会計記録に見つかりません。');
    return id + '  ' + state;
  }
  if (action === 'fetch' && argv.length === 4) {
    if (!/\.json$/i.test(value)) throw new Error('新しい .json ファイル名を指定してください。');
    const output = ssh(alias, `cd ${dir} && cat aether-${id}.json`);
    const result = readResult(output);
    if (result.jobId !== id) throw new Error('取得したデータのジョブ ID が一致しません。');
    fs.writeFileSync(value, JSON.stringify(result, null, 2) + '\n', {flag: 'wx', mode: 0o600});
    return `保存しました。 ${value}  (${result.energy} Eh)`;
  }
  throw new Error(usage);
}

if (require.main === module) {
  try { console.log(run(process.argv.slice(2))); }
  catch (error) {
    console.error(error.message);
    process.exitCode = 1;
  }
}
module.exports = {run};
