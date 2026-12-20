#!/usr/bin/env node
'use strict';

// Trusted local CLI only. This entry point is deliberately separate from
// Aether's browser, AI helper and MCP stdio server.
const fs = require('node:fs');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {once} = require('node:events');
const {pipeline} = require('node:stream/promises');

const windows = process.platform === 'win32';
const engines = {
  orca: {name:windows ? 'orca.exe' : 'orca', ext:/\.inp$/i, input:'job.inp', output:'job.out',
    normal:/(?:^|\n)[ \t*]*ORCA TERMINATED NORMALLY[ \t*]*(?:\r?\n[ \t]*TOTAL RUN TIME[^\n]*)?\s*$/i},
  gaussian: {name:windows ? 'g16.exe' : 'g16', ext:/\.(?:gjf|com)$/i, input:'job.gjf', output:'job.log',
    normal:/(?:^|\n)[ \t]*Normal termination of Gaussian 16\b[^\n]*\s*$/i}
};
const usage = `Aether · ローカル計算
  node bridge/native.cjs orca input.inp --confirm [--exe 絶対パス]
  node bridge/native.cjs gaussian input.gjf --confirm [--exe 絶対パス]

入力には OS コマンドやファイルの書き込み指定が含まれることがあります。
内容を確認した信頼できる入力だけを --confirm 付きで実行してください。
Gaussian は標準入出力で動く g16 用です。G16W の GUI は起動しません。`;

function parse(argv) {
  const [engine, input, ...flags] = argv;
  if (!Object.hasOwn(engines, engine) || !input || input.startsWith('--')) throw new Error(usage);
  let confirmed = false;
  let explicit;
  for (let i = 0; i < flags.length; i++) {
    if (flags[i] === '--confirm' && !confirmed) confirmed = true;
    else if (flags[i] === '--exe' && !explicit && flags[i+1] && !flags[i+1].startsWith('--')) explicit = flags[++i];
    else throw new Error(usage);
  }
  if (!confirmed) throw new Error(usage);
  const info = engines[engine];
  if (!info.ext.test(input)) throw new Error('入力ファイルの拡張子を確認してください。\n' + usage);
  return {engine, input, explicit, info};
}

function localAbsolute(p) {
  return windows ? /^[A-Za-z]:[\\/]/.test(p) : path.isAbsolute(p) && !p.startsWith('//');
}

function executable(info, explicit, env) {
  const envPath = Object.keys(env).find(k => windows ? k.toUpperCase() === 'PATH' : k === 'PATH');
  const dirs = (env[envPath] || '').split(path.delimiter).filter(localAbsolute);
  const candidates = explicit ? [explicit] : dirs.map(d => path.join(d,info.name));
  for (const candidate of candidates) {
    if (!localAbsolute(candidate)) continue;
    const name = path.basename(candidate);
    if ((windows ? name.toLowerCase() : name) !== info.name) continue;
    try {
      if (!fs.statSync(candidate).isFile()) continue;
      fs.accessSync(candidate,fs.constants.X_OK);
      const exe = path.normalize(candidate);
      const childEnv = {...env};
      delete childEnv[envPath];
      childEnv.PATH = [...new Set([path.dirname(exe), ...dirs])].join(path.delimiter);
      return {exe, childEnv};
    } catch { /* Try the next absolute PATH entry. */ }
  }
  throw new Error(info.name + ' を起動できません。PATH または --exe で実行ファイルの絶対パスを指定してください。');
}

function readInput(file) {
  if (!localAbsolute(file)) throw new Error('この PC 上の入力ファイルを指定してください。');
  const stat = fs.statSync(file);
  if (!stat.isFile() || stat.size > 16 * 1024 * 1024) throw new Error('16 MiB 以下の入力ファイルを指定してください。');
  const data = fs.readFileSync(file);
  let text;
  try { text = new TextDecoder('utf-8', {fatal:true}).decode(data); }
  catch { throw new Error('UTF-8 の入力ファイルを指定してください。'); }
  if (!text.trim() || text.includes('\0')) throw new Error('空またはバイナリの入力ファイルは使えません。');
  text = text.replace(/\r\n?/g,'\n');
  while (!text.endsWith('\n\n')) text += '\n';
  return text;
}

async function run(argv, {launch = spawn, env = process.env, report = () => {}} = {}) {
  const {engine, input, explicit, info} = parse(argv);
  const file = path.resolve(input);
  const text = readInput(file);
  const {exe, childEnv} = executable(info, explicit, env);
  const dir = fs.mkdtempSync(path.join(path.dirname(file),'aether-' + engine + '-'));
  const scratch = path.join(dir,'scratch');
  const output = path.join(dir,info.output);
  const stderr = path.join(dir,'stderr.txt');
  const copy = path.join(dir,info.input);
  report('実行ファイル  ' + exe + '\n作業フォルダー  ' + dir);
  fs.mkdirSync(scratch,{mode:0o700});
  fs.writeFileSync(copy,text,{encoding:'utf8',flag:'wx',mode:0o600});
  Object.assign(childEnv,{TMPDIR:scratch,TEMP:scratch,TMP:scratch,LC_ALL:'C'});
  if (engine === 'gaussian') childEnv.GAUSS_SCRDIR = scratch;
  // Gaussian reads standard input, whereas ORCA takes the input filename.
  const fd = engine === 'gaussian' ? fs.openSync(copy,'r') : 'ignore';
  let child;
  try {
    child = launch(exe, engine === 'orca' ? [info.input] : [], {
      cwd:dir, env:childEnv, shell:false, windowsHide:true, stdio:[fd,'pipe','pipe']
    });
  } finally {
    if (typeof fd === 'number') fs.closeSync(fd);
  }
  // Keep just the end of stdout in memory. Save UTF-8 even on Windows.
  const sink = target => fs.createWriteStream(target,{flags:'wx',mode:0o600,encoding:'utf8'});
  let tail = '';
  const status = once(child,'close');
  const stdout = pipeline(child.stdout.setEncoding('utf8'), async function* (stream) {
    for await (const text of stream) {
      tail = (tail + text).slice(-16384);
      yield text;
    }
  },sink(output));
  const errors = pipeline(child.stderr.setEncoding('utf8'),sink(stderr));
  let code, signal;
  try { [[code,signal]] = await Promise.all([status,stdout,errors]); }
  catch (error) {
    if (child.exitCode === null && child.signalCode === null) child.kill();
    await Promise.allSettled([stdout,errors]);
    throw error;
  }
  if (code !== 0) throw new Error('計算が異常終了しました（' + (signal || code) + '）。' + output + ' と stderr.txt を確認してください。');
  if (!info.normal.test(tail)) throw new Error('正常終了の記録がありません。' + output + ' と stderr.txt を確認してください。');
  return {dir,output,stderr,scratch,copy,exe};
}

if (require.main === module) {
  const argv = process.argv.slice(2);
  if (!argv.length || argv[0] === '--help') console.log(usage);
  else run(argv,{report:console.log})
    .then(({output}) => console.log('正常終了  ' + output))
    .catch(error => {
      console.error(error.message);
      process.exitCode = 1;
    });
}
module.exports = {run};
