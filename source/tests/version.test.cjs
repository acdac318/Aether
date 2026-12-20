'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const {join,resolve}=require('node:path');
const {execFileSync,spawnSync}=require('node:child_process');
const root=resolve(__dirname,'..');
const read=name=>fs.readFileSync(join(root,name),'utf8').trim();
const version=read('bridge/VERSION');
const cli=join(root,'bridge/aether.cjs');
const python=process.env.AETHER_DOCS_PYTHON||(process.platform==='win32'?'python':'python3');
const options={cwd:__dirname,encoding:'utf8',timeout:20000,windowsHide:true};
const init=JSON.stringify({jsonrpc:'2.0',id:1,method:'initialize',
  params:{protocolVersion:'2025-06-18',capabilities:{},clientInfo:{name:'probe',version:'1'}}})+'\n';

test('version flag reports exactly one line, independent of cwd and stdin',()=>{
  const result=spawnSync(process.execPath,[cli,'--version'],{...options,input:'ignore this'});
  assert.equal(result.status,0,result.stderr);
  assert.equal(result.stderr,'');
  assert.equal(result.stdout,version+'\n');
  const help=JSON.parse(execFileSync(process.execPath,[cli,'--help'],options));
  assert.equal(help.version,version);
  assert.equal(help.versionCommand,'node bridge/aether.cjs --version');
  assert.notEqual(spawnSync(process.execPath,[cli,'--version','extra'],options).status,0);
});

test('both MCP servers use the CLI version',()=>{
  for(const [bin,args] of [[process.execPath,[cli,'mcp']],
    [python,['-I','-B',join(root,'bridge/study_mcp.py'),'--root',__dirname]]]) {
    const raw=execFileSync(bin,args,{...options,input:init});
    const reply=JSON.parse(raw);
    assert.equal(reply.result.serverInfo.version,version);
  }
});

test('a different release number propagates without loading calculation modules',t=>{
  const dir=fs.mkdtempSync(join(require('node:os').tmpdir(),'aether-version-'));
  t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
  const probe=join(dir,'aether.cjs');
  fs.copyFileSync(cli,probe);
  for(const other of ['1.20.3rc4','2.1.0','invalid','1.0.0rc0','','0.1.0\n0.2.0']){
    fs.writeFileSync(join(dir,'VERSION'),other+'\r\n');
    const result=spawnSync(process.execPath,[probe,'--version'],options);
    if(['1.20.3rc4','2.1.0'].includes(other))assert.equal(result.stdout,other+'\n',result.stderr);
    else {assert.notEqual(result.status,0);assert.equal(result.stdout,'')}
  }
});

test('citation metadata, workspace and study records agree with bridge/VERSION',async()=>{
  const {citation,verify}=await import('../tools/citations.mjs');
  verify();
  assert.equal(citation.version,version);
  require('../src/aether-citation.js');
  assert.equal(globalThis.AetherCitation.version,version);
  const check='import runpy,sys; print(runpy.run_path(sys.argv[1])["AETHER_VERSION"]); print(runpy.run_path(sys.argv[2])["CITATION"]["version"])';
  const lines=execFileSync(python,['-I','-B','-c',check,join(root,'bridge/study_api.py'),join(root,'bridge/aether_citation.py')],options);
  assert.deepEqual(lines.trim().split(/\r?\n/),[version,version]);
});
