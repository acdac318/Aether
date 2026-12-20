'use strict';
const fs=require('node:fs'),path=require('node:path');
require('../src/model.js');
require('../src/extensions.js');
require('../src/nitrogen-circuit.js');
require('../src/packages.js');
async function check(root,{strict=false,quiet=false,policyFile}={}){
  if(typeof root!=='string'||!root.trim()||/^[/\\]{2}/.test(root))throw Error('Choose a local package directory');
  root=path.resolve(root);
  if(!fs.lstatSync(root).isDirectory())throw Error('Choose a real package directory');
  const profile=policyFile?require('../bridge/packages.cjs').readPolicy(policyFile):null;
  const read=name=>{
    const cap=(profile&&name==='adapter.py')?profile.adapterKiB*1024:Extensions.maxBytes;
    const file=path.join(root,name),st=fs.lstatSync(file);
    if(!st.isFile()||st.size>cap)throw Error('Expected a plain file up to '+cap/1024+' KiB: '+name);
    return fs.readFileSync(file);
  };
  const raw=await Extensions.read(read('aether.json'),{filename:'aether.json'});
  const p=await AetherPackages.parse(raw,{resolvePolicy:()=>profile,adapter:['circuit','extension'].includes(JSON.parse(raw.text).kind)?null:read('adapter.py')});
  const {category,tags=[]}=p.manifest;
  if(!category&&strict)throw Error('Set category before publishing. Run node tools/check_package.cjs --categories.');
  const licenseFile=path.join(root,'LICENSE');
  const bytes=fs.existsSync(licenseFile)?read('LICENSE'):null;
  p.licenseReview=AetherPackages.licenseReview(p.manifest.license,bytes?bytes.toString('utf8'):'');
  if(bytes)p.licenseReview.sha256=await AetherPackages.hash(bytes);
  if(strict&&p.licenseReview.status!=='matched')throw Error('Check license declaration and LICENSE evidence before publication.');
  if(!quiet){
    console.log([p.key,p.manifest.kind,p.digest,AetherPackages.citation(p),'Category · '+(category||'uncategorized'),'Tags · '+(tags.join(', ')||'—')].join('\n'));
    if(!category)console.error('Legacy package. Choose category before publishing. Run node tools/check_package.cjs --categories.');
  }
  return p;
}
if(require.main===module){
  const args=process.argv.slice(2);
  if(args.length===1&&args[0]==='--categories')console.log(JSON.stringify(AetherPackages.categories,null,2));
  else{
    const pos=args.indexOf('--policy'),policyFile=pos<0?null:args.splice(pos,2)[1];
    const strict=args.includes('--strict'),paths=args.filter(x=>x!=='--strict');
    if((pos>=0&&!policyFile)||paths.length>1||paths[0]?.startsWith('-')||args.length>paths.length+Number(strict)){
      console.error('Usage: node tools/check_package.cjs [FOLDER] [--strict] [--policy FILE] | --categories');process.exitCode=1;
    }else check(paths[0]||'.',{strict,policyFile}).catch(e=>{console.error(e.message);process.exitCode=1});
  }
}
module.exports=check;
