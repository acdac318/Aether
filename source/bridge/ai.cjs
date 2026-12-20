#!/usr/bin/env node
'use strict';

const http = require('node:http');
const fs = require('node:fs');
const path = require('node:path');

const host = '127.0.0.1';
const port = 4317;
const authority = host + ':' + port;
const origin = 'http://' + authority;
const maxInput = 128 * 1024;
const maxOutput = 1024 * 1024;

class RequestError extends Error {
  constructor(status, message) {
    super(message);
    this.status = status;
  }
}

function checkPayload(data) {
  const bad = new RequestError(400, '質問とモデル名を確認してください。');
  if (!data || typeof data !== 'object' || Object.keys(data).length !== 3 ||
      data.stream !== false || !Array.isArray(data.messages) || data.messages.length !== 2) throw bad;
  // Only a local model name with an optional namespace and tag, never a URL.
  const model = data.model;
  if (typeof model !== 'string' || model.length > 160 || model.includes('..') ||
      !/^(?:[\w][\w.-]*\/)?[\w][\w.-]*(?::[\w][\w.-]*)?$/.test(model)) throw bad;
  if (/[:-]cloud/i.test(model)) {
    throw new RequestError(400, 'クラウドモデルは使えません。ollama ls で手元のモデルを確認してください。');
  }
  const messages = ['system','user'].map((role, i) => {
    const item = data.messages[i];
    if (!item || Object.keys(item).length !== 2 || item.role !== role ||
        typeof item.content !== 'string' || !item.content.trim()) throw bad;
    return {role, content:item.content};
  });
  return {model, messages, stream:false};
}

async function readJSON(stream, limit, error) {
  const chunks = [];
  let size = 0;
  for await (const chunk of stream) {
    size += chunk.length;
    if (size > limit) throw error;
    chunks.push(chunk);
  }
  try {
    const text = new TextDecoder('utf-8', {fatal:true}).decode(Buffer.concat(chunks));
    return JSON.parse(text);
  } catch { throw error; }
}

// No redirect handling, inherited browser headers, arbitrary URLs, or API keys.
function askLocal(payload, downstream, upstreamPort, timeoutMs) {
  return new Promise((resolve, reject) => {
    const body = JSON.stringify(payload);
    const request = http.request({
      hostname:host, port:upstreamPort, method:'POST', path:'/api/chat', agent:false,
      headers:{'Content-Type':'application/json', 'Content-Length':Buffer.byteLength(body)}
    });
    const abort = () => request.destroy(new Error('Client disconnected'));
    downstream.once('close', abort);
    const timer = setTimeout(() => {
      const error = new RequestError(504, 'Ollama の応答が時間内に届きませんでした。小さいモデルでお試しください。');
      reject(error);
      request.destroy(error);
    }, timeoutMs);
    request.once('close', () => {
      clearTimeout(timer);
      downstream.off('close', abort);
    });
    request.once('error', reject);
    request.once('response', async response => {
      try {
        if (response.statusCode === 404) {
          throw new RequestError(404, '指定したモデルが見つかりません。ollama ls のモデル名を入力してください。');
        }
        const bad = new RequestError(502, 'Ollama の応答を読み取れません。モデルと動作状況を確認してください。');
        if (response.statusCode !== 200) throw bad;
        const value = await readJSON(response, maxOutput, bad);
        const content = value?.message?.content;
        if (value?.done !== true || value.message?.role !== 'assistant' ||
            typeof content !== 'string' || !content.trim()) throw bad;
        resolve({message:{role:'assistant', content}, done:true});
      } catch (error) {
        reject(error);
        response.destroy();
      }
    });
    request.end(body);
  });
}

// Tests may substitute a loopback mock port. The CLI has no configuration
// channel for the upstream host or port.
function createBridge(html, {upstreamPort = 11434, timeoutMs = 180000} = {}) {
  let active = 0;
  return http.createServer({requestTimeout:15000, headersTimeout:10000}, async (req, res) => {
    res.setHeader('Cache-Control', 'no-store');
    res.setHeader('X-Content-Type-Options', 'nosniff');
    res.setHeader('X-Frame-Options', 'DENY');
    res.setHeader('Referrer-Policy', 'no-referrer');
    res.setHeader('Cross-Origin-Resource-Policy', 'same-origin');
    res.setHeader('Content-Security-Policy', "frame-ancestors 'none'; connect-src 'self' https://www.basissetexchange.org https://raw.githubusercontent.com https://api.github.com");
    function json(status, value) {
      if (res.destroyed) return;
      res.writeHead(status, {'Content-Type':'application/json; charset=utf-8'});
      res.end(JSON.stringify(value));
    }
    function deny(status, message) {
      if (!req.complete) res.setHeader('Connection','close');
      json(status, {error:message});
    }
    const headers = req.headers;
    if (headers.host !== authority || req.headersDistinct.host?.length !== 1 ||
        (headers.origin !== undefined && headers.origin !== origin)) return deny(403, '接続元が一致しません。');
    if (['/','/index.html','/?lesson','/index.html?lesson'].includes(req.url) && ['GET','HEAD'].includes(req.method)) {
      res.writeHead(200, {'Content-Type':'text/html; charset=utf-8','Content-Length':Buffer.byteLength(html)});
      return res.end(req.method === 'HEAD' ? undefined : html);
    }
    if (req.url !== '/api/chat') return deny(404, 'ページがありません。');
    if (req.method !== 'POST') return deny(405, 'POST を使用してください。');
    if (headers.origin !== origin || (headers['sec-fetch-site'] && headers['sec-fetch-site'] !== 'same-origin')) {
      return deny(403, 'ローカルの Aether を開いてください。');
    }
    if (req.headersDistinct['content-type']?.length !== 1 ||
        !/^application\/json(?:\s*;\s*charset=utf-8)?$/i.test(headers['content-type']) ||
        headers['content-encoding']) return deny(415, 'UTF-8 の JSON 形式のみ受け付けます。');
    // Browser fetch provides the exact length for a JSON string body.
    if (!headers['content-length'] || headers['transfer-encoding']) return deny(411, 'データ長が必要です。');
    if (Number(headers['content-length']) > maxInput) return deny(413, '送信内容を 128 KiB 以下にしてください。');
    if (active >= 2) return deny(429, '回答を待ってから再度お試しください。');
    active++;
    try {
      const data = await readJSON(req, maxInput, new RequestError(400, 'JSON を読み取れません。'));
      const payload = checkPayload(data);
      if (!res.destroyed) json(200, await askLocal(payload, res, upstreamPort, timeoutMs));
    } catch (e) {
      if (res.destroyed) return;
      if (e instanceof RequestError) deny(e.status, e.message);
      else deny(502, 'ローカルの Ollama に接続できません。Ollama を起動してください。');
    } finally { active--; }
  });
}

if (require.main === module) {
  try {
    const html = fs.readFileSync(path.join(__dirname, '..', 'dist', 'index.html'));
    const server = createBridge(html);
    server.on('error', error => {
      console.error(error.code === 'EADDRINUSE'
        ? 'ポート 4317 は使用中です。起動済みの Aether がないか確認してください。'
        : 'Aether を起動できません。' + error.code);
      process.exitCode = 1;
    });
    server.listen(port,host, () => {
      console.log('ブラウザーで ' + origin + '/ を開いてください。終了するには Ctrl+C を押します。');
    });
  } catch {
    console.error('dist/index.html が見つかりません。配布フォルダーの構成を確認してください。');
    process.exitCode = 1;
  }
}

module.exports = {createBridge};
