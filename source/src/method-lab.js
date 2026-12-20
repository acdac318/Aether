// Python text is displayed and downloaded only. No browser execution or network access.
;(()=>{
  'use strict';
  const templates=Object.freeze({
    baseline:'',
    shift:'# Test model. Expected energy change = 0.01 Ha per electron.\n'+
      'def configure(ctx):\n    ctx.add_hamiltonian(0.01 * ctx.overlap)\n',
    xc:'import numpy as np\n\n'+
      'def local_x(code, rho, spin=0, deriv=1, **kwargs):\n'+
      '    # Spin-unpolarized Dirac exchange only. RKS reference required.\n'+
      '    assert spin == 0 and deriv <= 2\n'+
      '    c = -0.75 * (3 / np.pi)**(1 / 3)\n'+
      '    u = np.cbrt(np.maximum(rho, 1e-24))\n'+
      '    return c*u, (4*c*u/3,), (4*c/(9*u**2),), None\n\n'+
      'def configure(ctx):\n    ctx.define_xc(local_x)\n',
    mp2:'from pyscf import mp\n\n'+
      'def correction(ctx):\n    assert ctx.case["method"] == "rhf"\n'+
      '    return float(mp.MP2(ctx.mf).kernel(with_t2=False)[0])\n',
    solver:'import numpy as np\n\n'+
      'def solve(ctx, dm):\n    # Damped fixed-point iteration. Designed for small gapped systems.\n'+
      '    for step in range(ctx.settings["maxCycle"]):\n'+
      '        e, c = ctx.mf.eig(ctx.fock(dm), ctx.overlap)\n'+
      '        new = ctx.mf.make_rdm1(c, ctx.mf.get_occ(e, c))\n'+
      '        ctx.cycles = step + 1\n'+
      '        if np.max(abs(dm - new)) < 1e-9:\n            return new\n'+
      '        dm = 0.75*new + 0.25*dm\n    raise ValueError("SCF failed")\n',
    opt:'from scipy.optimize import minimize\n\n'+
      'def optimize(xyz, energy_gradient):\n    # Positions in bohr. Gradient in Ha/bohr.\n'+
      '    def fg(x):\n        e, g = energy_gradient(x.reshape(xyz.shape))\n        return e, g.ravel()\n'+
      '    r = minimize(fg, xyz.ravel(), method="BFGS", jac=True, options={"gtol":1e-6})\n'+
      '    if not r.success:\n        raise ValueError(r.message)\n    return r.x.reshape(xyz.shape)\n'
  });
  function report(r) {
    if (r?.format!=='aether.method-lab.result.v1'||!Array.isArray(r.rows)||!r.rows.length||r.rows.length>48||
        !r.rows.every(x=>typeof x?.name==='string'&&x.name.length<=80&&['cpu','gpu'].includes(x.backend)&&
          [x.energy,x.medianSeconds,x.residual,x.cycles].every(Number.isFinite)&&
          [x.deltaHa,x.t1,x.coldCheck?.deltaHa,x.baseline?.energy].every(v=>v===undefined||Number.isFinite(v))))
      throw Error('Expected a Method Lab result JSON.');
    const flag=v=>v==null?'–':v===true?'✓':'×';
    return r.rows.map(x=>[
      x.name+'  ·  '+x.method+' / '+x.basis+'  ·  '+x.backend.toUpperCase()+(x.device==null?'':' #'+x.device),
      'E = '+x.energy.toFixed(10)+' Ha'+(x.baseline?'  Δ = '+x.deltaHa.toExponential(5)+' Ha':'')+
        (x.differentGeometry?'  (optimized vs input)':''),
      'SCF '+x.cycles+'   |res| '+x.residual.toExponential(3)+'   median '+x.medianSeconds.toFixed(3)+' s',
      'guess '+x.initial?.kind+'  ·  ERI '+x.integralCache+'  ·  stability int/ext '+flag(x.stability?.internal)+' / '+flag(x.stability?.external),
      x.t1===undefined?'':'CCSD T₁ = '+x.t1.toFixed(6),
      x.coldCheck?'cold check '+flag(x.coldCheck.agrees)+'  Δ = '+x.coldCheck.deltaHa.toExponential(3)+' Ha':''
    ].filter(Boolean).join('\n')).join('\n\n');
  }
  globalThis.MethodLab=Object.freeze({templates,report});
  if(typeof document==='undefined')return;
  const t=(a,b)=>globalThis.interfaceLanguage==='ja'?b:a;
  const get=k=>document.getElementById('lab'+k);
  const btn=(k,label,cls='btn')=>'<button type="button" id="lab'+k+'" class="'+cls+'">'+label+'</button>';
  const pre=id=>'<pre id="lab'+id+'" style="white-space:pre-wrap;overflow-wrap:anywhere"></pre>';
  const area=(k,h)=>'<textarea spellcheck="false" id="lab'+k+'" style="font:13px/1.5 monospace;width:100%;min-height:'+h+'px"></textarea>';
  const toggle=(k,label,on=false)=>'<label style="display:flex;flex-direction:row"><input id="lab'+k+'" type="checkbox" '+(on?'checked':'')+'>'+label+'</label>';
  const methods=['rhf','pbe','pbe0','b3lyp','lda'];
  const bases=['sto-3g','6-31g','6-31g**','6-31++g**','cc-pvdz','aug-cc-pvdz','def2-svp','def2-tzvp'];
  const opts=a=>Object.fromEntries(a.map(v=>[v,v.toUpperCase()]));
  const assert=(x,s)=>{if(!x)throw Error(s)};
  function current(){
    const {name,atoms,charge,multiplicity=1}=state.m;
    return {name:(name||'Aether').slice(0,80),charge,multiplicity,method:get('Method').value,basis:get('Basis').value,
      atoms:atoms.map(({el,x,y,z})=>({el,x,y,z}))};
  }
  function batch(){
    const cases=[current(),...JSON.parse(get('Extra').value||'[]')];
    const backend=get('Backend').value,stability=get('Stability').value,diagnostic=get('T1').checked?'t1':'none';
    const devices=get('Devices').value.trim().split(/[,\s]+/).filter(Boolean).map(Number);
    const matrices=get('Matrices').checked;
    assert(cases.length<=(matrices?4:48)&&cases.every(c=>c&&Object.keys(c).every(k=>['name','atoms','method','basis','charge','multiplicity'].includes(k))&&
      Array.isArray(c.atoms)&&c.atoms.length>0&&c.atoms.length<=64&&c.atoms.every(a=>Molecule.elements.indexOf(a.el)>0&&
      Molecule.elements.indexOf(a.el)<=18&&[a.x,a.y,a.z].every(Number.isFinite))&&Number.isInteger(c.charge)&&
      (c.multiplicity??1)===1&&Molecule.electrons(c)>0&&Molecule.electrons(c)%2===0&&bases.includes(c.basis)&&methods.includes(c.method)),
      t('Check each case. Use a closed shell and 1–64 atoms from H to Ar.','各条件を確認してください。H～Ar の閉殻系で 1～64 原子です。'));
    assert((diagnostic==='none'&&stability!=='both')||cases.every(c=>c.method==='rhf'),'Use RHF for external stability or T₁.');
    assert((!devices.length||backend==='gpu')&&devices.length<=Math.min(cases.length,16)&&new Set(devices).size===devices.length&&
      devices.every(i=>Number.isInteger(i)&&i>=0&&i<=255),'Use distinct IDs, one case or more per GPU.');
    assert(backend!=='gpu'||!get('Code').value.trim(),'Python hooks require CPU.');
    const read=(k,a,b)=>{const n=get(k).valueAsNumber;assert(Number.isInteger(n)&&n>=a&&n<=b,k+' · '+a+'–'+b);return n};
    return {format:'aether.method-lab.v1',cases,backend,devices,stability,diagnostic,matrices,cores:read('Cores',1,64),
      repeat:read('Repeat',1,10),cacheMB:read('Cache',0,512),reuse:get('Reuse').checked,verifyWarm:get('Verify').checked};
  }
  actions.methodLab=()=>{
    show(t('Method Lab','手法開発ラボ'),'',[
      named(),'<p>'+t('Edit here and run locally in your own Python environment. Source files run with your account permissions. Review every line before approval.',
        'ここで編集し、手元の Python 環境で実行します。コードはユーザー権限で動くため、承認前に全文を確認してください。')+'</p>',
      select(t('Python example','Python 例'),'labTemplate',{baseline:t('PySCF only','PySCF のみ'),shift:'Hamiltonian · 0.01 S',xc:'LDA exchange · RKS',
        mp2:'MP2 correction · RHF',solver:'SCF · damped',opt:'Optimizer · BFGS'})+
        bar(btn('Insert',t('Replace editor with example','例でエディタを置換'))+btn('Open',t('Open .py as text','テキストとして .py を開く')))+
        '<input type="file" accept=".py,.txt" id="labFile" hidden>'+area('Code',155),
      '<div class="split">'+select(t('Reference','参照計算'),'labMethod',opts(methods))+select(t('Basis','基底'),'labBasis',opts(bases))+
        select(t('Backend','計算環境'),'labBackend',{auto:'Auto',cpu:'CPU',gpu:'GPU4PySCF'})+field('GPU IDs','labDevices','')+
        select(t('Stability','安定性'),'labStability',{internal:'Internal',both:'Internal + external · RHF',none:'Off'})+
        field('CPU','labCores',1,'number','min=1 max=64')+field(t('Trials','試行回数'),'labRepeat',1,'number','min=1 max=10')+
        field('ERI cache · MiB','labCache',64,'number','min=0 max=512')+
        toggle('Reuse',t('Project orbitals','軌道を投影'),true)+toggle('Verify',t('Check vs cold SCF','初期推定と照合'),true)+
        toggle('T1','CCSD T₁ · RHF')+toggle('Matrices',t('Matrices · ≤20 AOs','行列 · AO 数 20 以下'))+'</div>',
      '<details><summary>'+t('Extra cases · JSON array','追加の計算条件 · JSON 配列')+'</summary>'+
        bar(btn('Append',t('Append current case','現在の条件を追加')))+area('Extra',120)+'</details>',
      '<p>'+t('The first case always uses this molecule. Leave the editor empty for plain PySCF or GPU. Use the Kit folder in PowerShell 7.',
        '先頭の条件には現在の分子を使用します。標準 PySCF または GPU ではエディタを空にしてください。Kit のフォルダーで PowerShell 7 を使います。')+'</p>',
      bar(btn('Spec',t('Save batch.json','batch.json を保存'),'btn primary')+btn('Source',t('Save candidate.py + show pin','candidate.py を保存しハッシュを表示'))),
      pre('Command'),btn('Read',t('Open lab-result.json','lab-result.json を開く'))+'<input type="file" id="labResult" accept=".json" hidden>'+pre('Report')
    ].join(''),true);
    get('Extra').value='[]';
    globalThis.restoreConditions?.('methodLab');
    const guard=f=>async()=>{try{await f()}catch(e){notify(e.message)}};
    const command='python -I -X utf8 -B bridge/method_lab.py batch.json';
    const reset=()=>{get('Command').textContent=get('Code').value.trim()?'':command+' > lab-result.json'};
    get('Code').oninput=reset;
    get('Insert').onclick=()=>{
      const key=get('Template').value;
      get('Code').value=templates[key];
      if(key!=='baseline'){get('Method').value=key==='xc'?'pbe':'rhf';get('Backend').value='cpu';get('Devices').value=''}
      reset();
    };
    get('Open').onclick=()=>get('File').click();
    get('File').onchange=guard(async()=>{
      const f=get('File').files[0];get('File').value='';if(!f)return;
      assert(f.size<=1048576,'1 MiB');
      get('Code').value=await f.text();reset();
    });
    get('Append').onclick=guard(()=>{
      const a=JSON.parse(get('Extra').value||'[]');a.push(current());get('Extra').value=JSON.stringify(a,null,2);
    });
    get('Spec').onclick=guard(()=>download('batch.json',JSON.stringify(batch(),null,2),'application/json'));
    get('Source').onclick=guard(async()=>{
      const value=get('Code').value;
      const bytes=new TextEncoder().encode(value);
      assert(value.trim()&&bytes.byteLength<=1048576&&!value.includes('\0'),'Write up to 1 MiB of Python.');
      const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),v=>v.toString(16).padStart(2,'0')).join('');
      if(value!==get('Code').value)return;
      download('candidate.py',new Blob([bytes],{type:'text/plain;charset=utf-8'}));
      get('Command').textContent=t('Only after independent review','コードを確認した後にのみ実行')+'\n'+
        command+' --plugin (Resolve-Path ./candidate.py).Path --sha256 '+hash+' --trust-code > lab-result.json';
    });
    get('Read').onclick=()=>get('Result').click();
    get('Result').onchange=guard(async()=>{
      const f=get('Result').files[0];get('Result').value='';if(!f)return;
      get('Report').textContent='';
      assert(f.size<32*1048576,'32 MiB');
      get('Report').textContent=report(JSON.parse(await f.text()));
    });
    reset();
  };
})();
