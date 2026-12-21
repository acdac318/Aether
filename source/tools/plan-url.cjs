'use strict';
const fs=require('node:fs');
for(const name of ['model','chem','tuning','chat-plan','quick'])require('../src/'+name+'.js');
try{
  const raw=fs.readFileSync(process.argv[2]||0,'utf8').replace(/^\uFEFF/,'');
  const input=Research.parse(raw);
  const url=QuickRun.link(input);
  const route=QuickRun.parse(decodeURIComponent(new URL(url).hash.slice(5)));
  const local=require('node:path').resolve(__dirname,'../dist/pages/Aether.html');
  const localUrl=fs.existsSync(local)?QuickRun.link(input,require('node:url').pathToFileURL(local).href):undefined;
  console.log(JSON.stringify({url,localUrl,auto:route.auto,plan:route.plan,privacy:'Anyone who receives this URL can read the structure and settings.'}));
}catch(e){
  console.error(JSON.stringify({code:'invalid-plan',message:e.message,recovery:'Use explicit XYZ in angstrom, charge, multiplicity and supported steps. For long inputs import local JSON.'}));
  process.exitCode=2;
}
