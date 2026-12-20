// Offline, requires rustc with the wasm32-unknown-unknown target.
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {fileURLToPath} from 'node:url';
process.chdir(fileURLToPath(new URL('../',import.meta.url)));
mkdirSync('work/ci',{recursive:true});
const file='work/ci/ci.wasm';
execFileSync(process.env.RUSTC||'rustc',['rust/ci.rs','--edition=2021','--crate-type=cdylib','--target=wasm32-unknown-unknown',
  '-C','panic=abort','-C','opt-level=3','-C','link-arg=--export=__heap_base','-C','strip=symbols','-o',file],{windowsHide:true,stdio:'inherit'});
const data=readFileSync(file);
const code=new WebAssembly.Module(data);
for(const s of ['ci_matrix','ci_project','ci_lowest','memory','__heap_base'])if(!WebAssembly.Module.exports(code).some(v=>v.name===s))throw Error(s);
const binding='src/rust-ci.js',old=readFileSync(binding,'utf8');
if(!old.match(/atob\('[A-Za-z0-9+/=]+'\)/))throw Error('Missing CI Wasm binding');
writeFileSync(binding,old.replace(/atob\('[A-Za-z0-9+/=]+'\)/,"atob('"+data.toString('base64')+"')"));
console.log('Rust CI ·',data.length,'bytes');
