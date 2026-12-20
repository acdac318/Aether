// Standalone, user-run PySCF response script. Imported JSON is data only.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const node=k=>document.getElementById('response'+k);
  const button=(k,text,cls='btn')=>'<button type="button" class="'+cls+'" id="response'+k+'">'+text+'</button>';
  const check=(v,s)=>{if(!v)throw Error(s)};
  const finite=Number.isFinite;
  const bases=['6-31g**','sto-3g','6-31g','6-31g*','6-31++g**','cc-pvdz','aug-cc-pvdz','def2-svp','def2-svpd'];
  function settings(){
    const read=(k,a,b,integer=false)=>{
      const v=node(k).valueAsNumber;
      check((integer?Number.isSafeInteger(v):finite(v))&&v>=a&&v<=b,k+' · '+a+'–'+b);
      return v;
    };
    const {atoms,charge,multiplicity=1}=state.m,raman=node('Raman').checked;
    check(multiplicity===1&&Molecule.electrons(state.m)>0&&Molecule.electrons(state.m)%2===0&&
      atoms.length<=32&&(!raman||atoms.length>=2)&&atoms.every(a=>Molecule.elements.indexOf(a.el)>=1&&Molecule.elements.indexOf(a.el)<=18),
      t('Use a closed shell, H–Ar, up to 32 atoms. Raman needs at least two atoms.','H～Ar、閉殻、32 原子以内を指定します。ラマンには 2 原子以上必要です。'));
    const wavelengthsNM=node('Wavelengths').value.trim().split(/[,\s]+/).filter(Boolean).map(Number);
    check(wavelengthsNM.length<=30&&wavelengthsNM.every(x=>finite(x)&&x>=100&&x<=10000),'100–10000 nm · max 30');
    const masses=raman&&atoms.some(a=>a.mass)?atoms.map(a=>a.mass||0):[];
    check(bases.includes(node('Basis').value)&&Number.isInteger(charge)&&Math.abs(charge)<=32&&
      masses.every(x=>finite(x)&&(x===0||x>=.5&&x<=350)),t('Check basis, charge and masses.','基底、電荷、質量を確認してください。'));
    return {format:'aether.response.v1',atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),charge,multiplicity,basis:node('Basis').value,
      field:read('Field',.0001,.003),wavelengthsNM,raman,laserNM:read('Laser',200,2500),temperature:read('Temp',1,3000),
      displacement:read('Displacement',.001,.03),width:read('Width',1,100),cores:read('Cores',1,32,true),
      memoryMB:read('Memory',512,65536,true),masses};
  }
  function runner(s){
    check(typeof responsePy==='string'&&responsePy.includes('args=json.load(sys.stdin.buffer)'),
      t('Use the JSON and bridge/response.py from the Kit.','Kit の bridge/response.py と JSON を使用してください。'));
    // A quoted JSON literal is parsed only by json.loads. Source is the bundled, fixed Python runner.
    return responsePy.replace('args=json.load(sys.stdin.buffer)',()=> 'args=json.loads('+JSON.stringify(JSON.stringify(s))+')');
  }
  function spectrum(rows,width,save=false){
    if(!rows.length)return '';
    const max=Math.max(100,Math.ceil((Math.max(...rows.map(r=>r.frequency))+width*3)/100)*100);
    const values=Array.from({length:1101},(_,i)=>rows.reduce((sum,r)=>sum+r.relative*
      Math.exp(-4*Math.LN2*((max*i/1100-r.frequency)/width)**2),0));
    if(save)return AetherPlot.svg({xLabel:'Raman shift (cm⁻¹)',yLabel:'Relative Stokes intensity (arb. units)',zeroY:true,series:[{x:values.map((_,i)=>max*i/1100),y:values}]});
    const top=Math.max(1,...values);
    const d=values.map((v,i)=>(i?'L':'M')+(14+i*.42).toFixed(2)+' '+(123-v*107/top).toFixed(2)).join(' ');
    return '<svg id="responsePlot" viewBox="0 0 490 151" width="100%" role="img" aria-label="Raman spectrum">'+
      '<path d="M14 14V123H476" fill="none" stroke="#90a0b8"/>'+
      rows.filter(r=>r.relative>0).map(r=>{const x=14+462*r.frequency/max;return '<path d="M'+x+' 123v-'+(107*r.relative/top)+'" stroke="#94b4cf"/>'}).join('')+
      '<path d="'+d+'" fill="none" stroke="#168d9e" stroke-width="2"/>'+
      '<g font-size="10" fill="currentColor"><text x="13" y="139">0</text><text x="220" y="139">cm⁻¹</text><text x="473" text-anchor="end" y="139">'+max+'</text></g></svg>';
  }
  function display(r){
    const matrix=m=>Array.isArray(m)&&m.length===3&&m.every(v=>Array.isArray(v)&&v.length===3&&v.every(finite));
    const rows=r?.lines||[],s=r?.settings;
    check(r?.format==='aether.response.result.v1'&&r.method==='RHF'&&s?.format==='aether.response.v1'&&
      bases.includes(s.basis)&&Array.isArray(s.atoms)&&s.atoms.length<=32&&matrix(r.alphaAU)&&
      Array.isArray(r.betaAU)&&r.betaAU.length===3&&r.betaAU.every(matrix)&&
      [r.energyHa,r.isotropicAU,r.alphaRelativeMismatch,r.betaPermutationMismatchAU,s.width,s.laserNM,s.temperature].every(finite)&&
      s.width>=1&&s.width<=100&&Array.isArray(r.dynamic)&&r.dynamic.length<=30&&
      r.dynamic.every(x=>finite(x?.wavelengthNM)&&finite(x?.isotropicAU)&&matrix(x.alphaAU))&&
      Array.isArray(rows)&&rows.length<=96&&rows.every((x,i)=>x?.mode===i+1&&[x.frequency,x.activityA4perU,x.relative].every(finite)&&
        x.relative>=0&&x.relative<=100&&x.activityA4perU>=0&&Math.abs(x.frequency)<1e6)&&
      Array.isArray(r.warnings)&&r.warnings.length<=20&&r.warnings.every(x=>typeof x==='string'&&x.length<512),
      'Expected an Aether RHF response result JSON.');
    const structure=External.request({...s,format:'aether.project.v1',name:'RHF'});
    const grid=m=>'<pre style="overflow:auto">'+m.map(v=>v.map(x=>x.toFixed(6).padStart(14)).join(' ')).join('\n')+'</pre>';
    const showTensor=(name,m)=>'<details><summary>'+name+'</summary>'+grid(m)+'</details>';
    node('Output').innerHTML='<h3>'+esc(Molecule.formula(structure.atoms))+' · RHF / '+esc(PySCFOptions.bases[s.basis])+'</h3>'+
      r.warnings.map(w=>'<div class="note error">'+esc(w)+'</div>').join('')+
      metric('α(0) · '+t('isotropic','等方平均'),r.isotropicAU.toFixed(6),'a.u.')+
      metric('α · '+t('relative TDHF mismatch','TDHF 相対差'),r.alphaRelativeMismatch.toExponential(2))+
      metric('β · '+t('permutation mismatch','置換対称性の差'),r.betaPermutationMismatchAU.toExponential(2),'a.u.')+
      showTensor('α(0) · a.u.',r.alphaAU)+r.betaAU.map((m,i)=>showTensor('β ('+'xyz'[i]+',j,k) · a.u.',m)).join('')+
      r.dynamic.map(x=>showTensor('α('+x.wavelengthNM+' nm) · '+x.isotropicAU.toFixed(6)+' a.u.',x.alphaAU)).join('')+
      (rows.length?'<h3>Raman · '+s.laserNM+' nm · '+s.temperature+' K</h3>'+spectrum(rows,s.width)+
        '<p class="small">'+t('Relative Stokes intensity. Gaussian FWHM','相対ストークス強度。ガウス半値全幅')+' '+s.width+' cm⁻¹</p>'+
        rows.map(x=>metric('#'+x.mode+' · '+x.frequency.toFixed(2)+' cm⁻¹',x.activityA4perU.toFixed(4)+' Å⁴/u · '+x.relative.toFixed(2)+' %')).join('')+
        button('CSV','Raman CSV')+button('SVG','SVG')+button('PNG','PNG'):'');
    if(rows.length){
      node('SVG').onclick=()=>download('aether-raman.svg',spectrum(rows,s.width,true),'image/svg+xml');
      node('PNG').onclick=()=>AetherPlot.downloadPNG(spectrum(rows,s.width,true),'aether-raman.png').catch(e=>notify(e.message));
    }
    if(rows.length)node('CSV').onclick=()=>download('aether-raman.csv',['mode,frequency_cm-1,activity_A4_u,relative_stokes',
      ...rows.map(x=>[x.mode,x.frequency,x.activityA4perU,x.relative].join(','))].join('\r\n'),'text/csv');
  }
  actions.response=()=>{
    const n=(k,title,value,lo,hi)=>field(title,'response'+k,value,'number','min="'+lo+'" max="'+hi+'" step="any"');
    show(t('Raman & optical response','ラマン・光学応答'),'',[
      named(),
      '<p>'+t('Closed-shell RHF in vacuum. Optimize at the same level first. Up to 160 orbitals and 512 occupied–virtual pairs.',
        '真空中の閉殻 RHF 用です。同じ条件で先に構造を最適化してください。上限は 160 軌道、占有・空軌道対 512 組です。')+'</p>',
      '<div class="split">'+select(t('Basis','基底'),'responseBasis',Object.fromEntries(bases.map(b=>[b,PySCFOptions.bases[b]])))+
        n('Field',t('Static field step · a.u.','静電場刻み · 原子単位'),.001,.0001,.003)+
        field('TDHF · λ (nm)','responseWavelengths','532, 1064')+
        '<label style="display:flex;flex-direction:row"><input type="checkbox" checked id="responseRaman">Raman · Placzek</label>'+
        n('Laser','Raman · nm',532,200,2500)+n('Temp','T · K',298.15,1,3000)+n('Width','FWHM · cm⁻¹',15,1,100)+
        n('Displacement','ΔQ · Å√u',.005,.001,.03)+n('Cores','CPU',1,1,32)+n('Memory','RAM · MB',1024,512,65536)+'</div>',
      '<p>'+t('The Python download includes this geometry and settings. Run it locally with Python and PySCF. Only static β and below-resonance α are available.',
        'Python ファイルには座標と設定が含まれます。PySCF を使える環境で実行してください。β は静的応答、α は最低共鳴より低い光子エネルギーに対応します。')+'</p>',
      bar(button('Python',t('Save Python calculation','計算用 Python を保存'),'btn primary')+button('Spec','JSON')),
      '<pre style="white-space:pre-wrap">python -I -X utf8 -B aether-response.py &gt; result.json</pre>',
      button('Load',t('Open result.json','result.json を開く'))+'<input type="file" accept=".json" hidden id="responseFile">',
      '<div id="responseOutput"></div>'
    ].join(''),true);
    globalThis.restoreConditions?.('response');
    const guard=fn=>async()=>{try{await fn()}catch(e){notify(e.message)}};
    node('Python').onclick=guard(()=>download('aether-response.py',runner(settings()),'text/plain'));
    node('Spec').onclick=guard(()=>download('response.json',JSON.stringify(settings(),null,2),'application/json'));
    node('Load').onclick=()=>node('File').click();
    node('File').onchange=guard(async()=>{
      const f=node('File').files[0];node('File').value='';
      if(!f)return;
      check(f.size<=2*1024*1024,'2 MiB max');
      const text=await f.text();
      const value=text.replace(/^\uFEFF/,'').trim();
      display(JSON.parse(value));
    });
  };
})();
