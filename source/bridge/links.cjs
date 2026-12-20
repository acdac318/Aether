#!/usr/bin/env node
'use strict';
// Static loopback link target. No session token, writable routes, or access to jobs.
const http=require('node:http'),fs=require('node:fs'),path=require('node:path');
function server(html,port=4318){
  return http.createServer({maxHeaderSize:16384,headersTimeout:5000,requestTimeout:10000},(req,res)=>{
    const valid=req.method==='GET'&&['/','/index.html'].includes(req.url)&&
      req.headersDistinct.host?.length===1&&req.headers.host==='127.0.0.1:'+port;
    res.writeHead(valid?200:404,{'Content-Type':'text/html; charset=utf-8','Cache-Control':'no-store',
      'X-Frame-Options':'DENY','X-Content-Type-Options':'nosniff','Referrer-Policy':'no-referrer'});
    res.end(valid?html:'');
  });
}
if(require.main===module){
  const host=server(fs.readFileSync(path.join(__dirname,'../dist/index.html')));
  host.on('error',e=>{console.error(e.code==='EADDRINUSE'?'Port 4318 is in use. Check your Aether.exe session.':e.message);process.exitCode=1});
  host.listen(4318,'127.0.0.1',()=>console.log('Aether · http://127.0.0.1:4318/#run=H2/curve · Ctrl+C to stop'));
}
module.exports=server;
