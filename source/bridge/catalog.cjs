#!/usr/bin/env node
'use strict';
// Private, append-only exchange catalogue. Use a reviewed export for AETHER_LIBRARY.
const fs=require('node:fs'),path=require('node:path');
const {inspect}=require('./reuse.cjs');
const {DatabaseSync}=require('node:sqlite');
const check=(ok,msg)=>{if(!ok)throw Error(msg)};
const hex=id=>typeof id==='string'&&/^[0-9a-f]{64}$/.test(id);
function open(file){
  const db=new DatabaseSync(file);
  db.exec(`PRAGMA busy_timeout=10000;
    PRAGMA trusted_schema=OFF;
    CREATE TABLE IF NOT EXISTS records (
      record TEXT PRIMARY KEY, digest TEXT NOT NULL, method TEXT NOT NULL,
      basis TEXT NOT NULL, task TEXT NOT NULL, energy REAL NOT NULL,
      source TEXT NOT NULL, created INTEGER NOT NULL, packet BLOB NOT NULL
    ) WITHOUT ROWID;
    CREATE INDEX IF NOT EXISTS conditions ON records(digest);
    CREATE INDEX IF NOT EXISTS filters ON records(method,basis,task);
    CREATE TABLE IF NOT EXISTS approved (digest TEXT PRIMARY KEY,record TEXT NOT NULL) WITHOUT ROWID;`);
  const put=db.prepare('INSERT OR IGNORE INTO records VALUES (?,?,?,?,?,?,?,?,?)');
  const fetch=db.prepare('SELECT packet,source,digest FROM records WHERE record=?');
  function record(key){
    check(hex(key),'Specify the full record SHA-256');
    const r=fetch.get(key);
    check(r,'Unknown record');
    const bytes=Buffer.from(r.packet),p=inspect(bytes);
    check(key===p.recordHash&&r.digest===p.digest,'Stored record mismatch');
    return {p,bytes,source:r.source};
  }
  function ingest(files,source){
    check(typeof source==='string'&&source.trim()&&source.length<=200&&!/[\x00-\x1f]/.test(source),'Supply a source or DOI.');
    let added=0,duplicate=0;
    db.exec('BEGIN IMMEDIATE');
    try{
      for(const file of files){
        const stat=fs.lstatSync(file);
        check(stat.isFile()&&stat.size<=1048576&&file.endsWith('.aether-reuse'),'Use a regular .aether-reuse exchange file up to 1 MiB.');
        const bytes=fs.readFileSync(file),p=inspect(bytes);
        const result=put.run(p.recordHash,p.digest,p.spec.method,p.spec.basis,p.spec.task,p.result.energy,source,p.created,bytes);
        if(result.changes)added++;else duplicate++;
      }
      check(added+duplicate>0,'No exchange files');
      db.exec('COMMIT');return {added,duplicate};
    }catch(e){db.exec('ROLLBACK');throw e}
  }
  const columns='r.record,r.digest,r.method,r.basis,r.task,r.energy,r.source,r.created,(a.record IS NOT NULL) AS approved';
  const from=' FROM records r LEFT JOIN approved a ON a.record=r.record AND a.digest=r.digest';
  function list({digest,after='',limit=100}={}){
    check(!after||hex(after),'Invalid cursor');check(!digest||hex(digest),'Invalid SHA-256');
    check(Number.isSafeInteger(limit)&&limit>=1&&limit<=1000,'Limit 1…1000');
    return db.prepare('SELECT '+columns+from+' WHERE r.record > ?'+(digest?' AND r.digest=?':'')+' ORDER BY r.record LIMIT ?').all(after,...(digest?[digest]:[]),limit);
  }
  function approve(key){
    const {p}=record(key);
    db.prepare('INSERT INTO approved VALUES (?,?) ON CONFLICT(digest) DO UPDATE SET record=excluded.record').run(p.digest,key);
    return {digest:p.digest,record:key};
  }
  function lookup(digest){
    check(hex(digest),'Supply a condition SHA-256');
    const a=db.prepare('SELECT record FROM approved WHERE digest=?').get(digest);
    if(!a)return null;
    const {p,source}=record(a.record);
    check(p.digest===digest,'Approval mismatch');
    return {...p,source};
  }
  function materialize(directory){
    // Never silently override a previously reviewed snapshot or a user's files.
    fs.mkdirSync(directory,{mode:0o700});
    let count=0;
    for(const row of db.prepare('SELECT digest,record FROM approved ORDER BY digest').iterate()){
      const {bytes,p}=record(row.record);check(p.digest===row.digest,'Approval mismatch');
      fs.writeFileSync(path.join(directory,p.digest+'.aether-reuse'),bytes,{mode:0o600,flag:'wx'});count++;
    }
    return {count};
  }
  function exportRows(file){
    const fd=fs.openSync(file,'wx',0o600);
    let count=0;
    try{
      for(const row of db.prepare('SELECT '+columns+from+' ORDER BY r.record').iterate()){
        const {p}=record(row.record);
        const data=JSON.stringify({...p,packetFormat:p.format,format:'aether.catalog-row.v1',source:row.source,approved:!!row.approved});
        fs.writeFileSync(fd,data+'\n');count++;
      }
    }finally{fs.closeSync(fd)}
    return {count};
  }
  return {ingest,list,lookup,approve,materialize,exportRows,inspect:id=>record(id).p,close:()=>db.close()};
}
function* inputs(files){
  for(const name of files){
    if(fs.lstatSync(name).isDirectory()){
      for(const entry of fs.readdirSync(name))if(entry.endsWith('.aether-reuse'))yield path.join(name,entry);
    }else yield name;
  }
}
function main([cmd,file,arg,...rest]){
  if(!['ingest','list','show','approve','lookup','library','export'].includes(cmd)||!file)throw Error('catalog.cjs ingest|list|show|approve|lookup|library|export DATABASE [args]');
  const db=open(file);
  try{
    switch(cmd){
      case 'ingest':return db.ingest(inputs(rest),arg);
      case 'list':return db.list({digest:arg||undefined,after:rest[0]});
      case 'show':return db.inspect(arg);
      case 'approve':return db.approve(arg);
      case 'lookup':return db.lookup(arg);
      case 'library':return db.materialize(arg);
      case 'export':return db.exportRows(arg);
    }
  }finally{db.close()}
}
if(require.main===module){
  try{console.log(JSON.stringify(main(process.argv.slice(2)),null,2))}
  catch(e){console.error(e.message);process.exitCode=1}
}
module.exports={open};
