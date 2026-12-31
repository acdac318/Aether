import {readFileSync, writeFileSync, mkdirSync} from 'node:fs';
import {googleSans} from './tools/typography.mjs';
import {paint} from './tools/theme.mjs';
import {browserOrbital,browserTrace} from './tools/browser-figures.mjs';
import {Script} from 'node:vm';
import {fileURLToPath} from 'node:url';
import {sync,verify} from './tools/citations.mjs';
process.chdir(fileURLToPath(new URL('.',import.meta.url)));
import {buildCore} from './tools/build-core.mjs';
import {generateValidation} from './tools/build-validation.mjs';
sync();
verify();
buildCore();
generateValidation('dist/pages');
const text=p=>readFileSync(p,'utf8');
const js=names=>names.map(name=>text('src/'+name+'.js')).join('\n;\n');
const translations={en:Object.assign({},...['en-md','en-chem','en-jobs','en-dialogs','en-analysis','en','en-more'].map(n=>JSON.parse(text('src/'+n+'.json')))),other:JSON.parse(text('src/languages.json'))};
for(const name of ['package-host','run-insights','isotope-lab','research-records']){
  const messages=JSON.parse(text('src/'+name+'-locales.json'));
  const keys=Object.keys(messages.fr).sort();
  for(const [code,dict] of Object.entries(translations.other)){
    if(!messages[code]||JSON.stringify(Object.keys(messages[code]).sort())!==JSON.stringify(keys)||
        Object.values(messages[code]).some(x=>typeof x!=='string'||!x.trim()))throw Error(name+' locale '+code);
    Object.assign(dict,messages[code]);
  }
}
const logo=text('art/logo.svg');
const parts={APPEARANCE:text('src/appearance.js'),LOGO:logo,FAVICON:Buffer.from(logo).toString('base64'),STYLE:googleSans+paint(['style','formula','materials','proteins','workbench','lab','packages','plan','experiments','quantum-study','run-insights','task-desk','isotope-lab','package-host'].map(name=>text('src/'+name+'.css')).join('\n'))+'\n'+text('src/theme.css')+['appearance','option-picker','view-switch','energy-view'].map(n=>text('src/'+n+'.css')).join('\n'),
  WORKER:browserOrbital+js(['rust-kernels','rust-ci','scf-rules','molecular-symmetry','model','chem','basis-catalog','aether-core','internal-opt','browser-neo','quantum','active-sqd','en-expression','nitrogen-circuit','sqd','method-comparison','md','excited','dynamics','fields','tuning','chat-plan','pes','pathways','ensemble','pcet','kernel-pes','tutorial-solvers','movie-scan','worker']),
  SCRIPTS:browserTrace+'const materialGallery='+JSON.stringify({...JSON.parse(text('examples/materials-gallery.json')),...JSON.parse(text('examples/tunnelling-preview.json'))}).replace(/</g,'\\u003c')+';\nconst materialExamples='+JSON.stringify(Object.fromEntries(['instanton','instanton-sampling','transfer-routes','tunnel-dynamics','isotope-sweep','mp2-derivatives','gfn2-xtb','overlap-ci','overlap-ci-gamma','quantum-conformers','periodic-neo','local-neo','salmon','vibronic','optical-bulk','solid-transport','solid-defects','solid-topology','solid-magnetism','soc-crystal','lattice-dfpt','nuclear-path','observable-study','wannier-eph','mlp-search','atom-pimd','dmrg','target-minimum','target-gap','porous','ice-rules','phase-diagram','hubbard-ring','symmetric-scan','crystal-symmetry','material-response'].map(key=>[key,JSON.parse(text('examples/'+key+'.json'))]))).replace(/</g,'\\u003c')+';\nconst translations='+JSON.stringify(translations).replace(/</g,'\\u003c')+';\nconst demoExtension='+JSON.stringify(JSON.parse(text('examples/aether.json')))+';\nconst accuracyFiles='+JSON.stringify(Object.fromEntries(['accuracy.py','benchmark.py','reference_sets.py'].map(f=>[f,text('bridge/'+f)]))).replace(/</g,'\\u003c')+';\nconst responsePy='+JSON.stringify(text('bridge/response.py'))+';\nconst adaptiveFiles='+JSON.stringify(Object.fromEntries(['adaptive.py','relax.py','affinity.py'].map(f=>[f,text('bridge/'+f)])))+';\nconst hybridFiles='+JSON.stringify({...Object.fromEntries(['hybrid_run.py','hybrid_sqd.py','ibm_sqd.py','roquo_sqd.py','hybrid_plot.html'].map(f=>[f,text('bridge/'+f)])),'README.md':text('docs/hybrid-sqd.md')}).replace(/</g,'\\u003c')+';\nconst dispatchFiles='+JSON.stringify(Object.fromEntries(['dispatch.py','quantum_adapter.py'].map(f=>[f,text('bridge/'+f)])))+';\nconst packageResources='+JSON.stringify({lessonMatrices:JSON.parse(text('examples/tutorial-matrices.json')),gapDiamond:JSON.parse(text('examples/gap-response-diamond.json')),gapLiH:JSON.parse(text('examples/gap-response-lih.json')),pimdWater:JSON.parse(text('examples/pimd-water-preview.json')),nitrogen:JSON.parse(text('examples/nitrogen-sqd.json')),nitrogenAer:JSON.parse(text('examples/nitrogen-aer.json')),gapSolids:JSON.parse(text('examples/gap-response-solids.json')),gapBenchmark:JSON.parse(text('docs/gap-benchmark.json')).comparison,schema:text('docs/aether-package.schema.json'),starter:readFileSync('docs/aether-package-starter.zip').toString('base64'),runner:text('bridge/model_runner.py'),diamondPreview:JSON.parse(text('examples/diamond-validation.json')),lihStudy:JSON.parse(text('examples/lih-convergence.json')),diamondStudy:JSON.parse(text('examples/target-diamond.json')),lessonPapers:JSON.parse(text('tools/tutorial-papers.json')),kernelLocales:JSON.parse(text('tools/kernel-locales.json')),kernelPES:JSON.parse(text('examples/kernel-pes.json')),check:text('tools/run_package.py'),tutorials:JSON.parse(text('tools/human-locales.json')),home:Buffer.from(text('docs/home.html')).toString('base64'),guide:Buffer.from(text('docs/how-to-make-aether-package.html')).toString('base64'),samples:['angle','morse','ase'].map(id=>({manifest:text('examples/packages/'+id+'/aether.json'),adapter:id==='morse'?null:text('examples/packages/'+id+'/adapter.py')}))}).replace(/</g,'\\u003c')+';\n'+js(['scf-rules','package-registry','research-profile','publication-plot','molecular-symmetry','model','quantum','qpe','cluster','parallel','qe','native-options','formats','extensions','external','render','export-media','browser-reuse','option-picker','view-switch','energy-view','app','dialogs','parallel-ui','mp4','frame-export','energy-book','level-plot','trajectory','studio','builder','formula','drawing','formula-ui','materials','materials-editor','proteins','proteins-ui','cells','sheet','wave','structures','input-deck','input-edit','input-deck-ui','precision','precision-ui','tools','bundle','versions','batch','scan','pes','pathways','ensemble','pes-surface','pes-landscape','pes-ui','pathways-ui','reaction-check','vibronic','vibronic-ui','lab-data','lab-review','response-ui','camera','compare','fields','analysis','dyson-grid','reference-fields','dynamics','logmodes','vibrations','md','excited','photo','simulation','basis-data','basis-catalog','diagnostics','qe-ui','pyscf-options','jobs','layers','layers-ui','orca-native','orca-lab','orca-lab-ui','acquisition','adaptive','method-lab','study-ui','research-ui','packages','package-ui','dispatch','dispatch-ui','figure','figure-ui','specialist','research-tools','migrate','migrate-ui','migration-batch','tuning','sqd','sqd-ui','chat-plan','quick','study-archive','aether-citation','pyscf-study','manuscript','chat-ui','locale','language','workbench','movie-scan','movie','calculation','plan-ui','choice-import','molecules-ui','layer-stack','experimental-theory','experiments','experiments-ui','browser-neo','quantum-study','crystal-analysis','bands-ui','materials-ui','pcet','isotope-lab','isotope-ui','addons','palette','active-sqd','en-expression','nitrogen-circuit','kernel-pes','tutorial-kernel','tutorial-solvers','tutorial-results','tutorial-molecular','tutorial-materials','tutorial-research','tutorial','package-host','research-records','lab-backdrop','run-insights','task-desk'])};
// Home and Movie studio use one share panel. The studio attaches its own export.
parts.STYLE+='\n'+text('tools/share.css')+'\n'+
  '#filmStudio #sharePanel{--bg:#fff;--ink:#17181c;--surface:#f5f6f8;--muted:#e8ebef;--sub:#575d68}'+
  'html[data-theme="dark"] #filmStudio #sharePanel{--bg:#17181c;--ink:#f7f8fa;--surface:#30323a;--muted:#464950;--sub:#c0c3ca}';
parts.SCRIPTS=text('src/resource-bytes.js')+'\n;\n'+parts.SCRIPTS;
parts.SCRIPTS+='\n;(()=>{const shareMarkup='+JSON.stringify(text('tools/share.html'))+
  ',shareLocales='+JSON.stringify(JSON.parse(text('tools/share-locales.json')))+';\n'+
  text('tools/share.js')+'\n'+text('src/movie-share.js')+'\n})();';
const observation=text('bridge/observation_core.cjs')+'\n';
parts.STYLE+='\n'+text('src/observation.css');
parts.WORKER=observation+js(['aether-citation'])+'\n'+parts.WORKER;
parts.SCRIPTS+='\n'+observation+'const observationExample='+JSON.stringify(JSON.parse(text('examples/quantum-observation.json')))+';\n'+text('src/observation-ui.js');
parts.STYLE+='\n'+text('src/method-comparison.css');
parts.SCRIPTS+='\n;(()=>{\nconst benchmarkExample='+JSON.stringify(JSON.parse(text('examples/comparison-benchmark-result.json'))).replace(/</g,'\\u003c')+';\n'+text('src/method-comparison-ui.js')+'\n})();';
for(const key of ['SCRIPTS','WORKER']){
  new Script(parts[key],{filename:key+'.js'});
  if(/<\/script/i.test(parts[key]))throw Error('Embedded script escaped: '+key);
}
const html=text('src/index.html').replace(/%%(\w+)%%/g,(_,key)=>parts[key]);
for(const dir of ['dist/web','dist/pages']) mkdirSync(dir,{recursive:true});
writeFileSync('dist/index.html',html);
writeFileSync('dist/web/index.html',html);
writeFileSync('dist/pages/Aether.html',html);
console.log('Aether • dist/index.html ('+Buffer.byteLength(html)+' B)');
