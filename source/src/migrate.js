// ORCA -> PySCF. Never resolve files, execute input, or pass unparsed directives to a job.
;(() => {
  'use strict';
  const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const thresholds={sloppy:3e-5,loose:1e-5,medium:1e-6,normal:1e-6,strong:3e-7,tight:1e-8,verytight:1e-9};
  const number=/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[ed][+-]?\d+)?$/i;
  const key=s=>s.toLowerCase().replace(/^ω/,'w');
  const atomic=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' ');
  const fail=msg=>{throw Error(msg)};
  function map(text,filename='input.inp'){
    if(typeof text!=='string'||text.length>1048576||text.includes('\0'))
      fail(tr('Use a plain text ORCA input up to 1 MiB.','1 MiB 以下の ORCA テキスト入力を選んでください。'));
    const {methods,bases,validate}=globalThis.PySCFOptions;
    const input=Formats.parse(text,'input.inp');
    if(input.format!=='orca-input')fail(tr('Expected an ORCA input.','ORCA 入力を選んでください。'));
    const {atoms,charge,multiplicity}=input;
    const file=String(filename).split(/[\\/]/).pop().slice(0,128);
    const name=file.replace(/\.[^.]+$/,'').replace(/[^\p{L}\p{N} ._()-]/gu,'_').trim().slice(0,64)||'Molecule';
    const source={filename:file,route:input.route,atoms:atoms.length,charge,multiplicity};
    const features=[],pyscf={},spec={name,engine:'pyscf',atoms,charge,multiplicity,pyscf};
    function row(src,target,status='mapped',note=''){
      if(features.length>=256)fail(tr('Too many input directives.','入力指定が多すぎます。'));
      features.push({source:String(src).slice(0,128),target,status,note});
    }
    const stop=(s,n)=>row(s,'—','blocked',n||tr('No supported equivalent. Remove or replace this setting deliberately.','対応する設定がありません。意図を確認して元の入力を修正してください。'));
    const review=(s,t,n)=>row(s,t,'review',n);
    const invalid=tr('Invalid or conflicting values.','設定値に矛盾または誤りがあります。');
    const seen=new Set(),tasks=new Set();
    let ref='',method='',basis='',unit='',td=false,tda,unfreeze=false,coreMB,hasOpt=false,coreRule='';
    const once=(k,s)=>{if(seen.has(k)){stop(s,invalid);return false}seen.add(k);return true};
    function frozenCore(s,off){
      if(once('frozen',s)){coreRule=s;unfreeze=off}
    }
    const tol=(s,v)=>{
      if(!once('tol',s))return;
      if(!Number.isFinite(v))return stop(s,invalid);
      pyscf.convTol=v;
      review(s,'conv_tol = '+v,tr('Only the energy threshold transfers. Density, gradients and screening differ.','エネルギー閾値のみ反映します。密度・勾配・積分の判定は異なります。'));
    };
    const cores=(s,n)=>{
      if(!Number.isInteger(n)||n<1||n>1024)return stop(s,invalid);
      if(once('cores',s)){spec.cores=n;review(s,n+' CPU',tr('PySCF uses threads. Check local capacity.','PySCF はスレッドを使います。利用可能な CPU 数を確認してください。'))}
    };
    const setUnit=(s,u)=>{
      const v=/^bohrs?$/i.test(u)?'bohr':/^angs(?:trom)?$/i.test(u)?'angstrom':'';
      if(!v||unit&&unit!==v)return stop(s,invalid);
      unit=v;row(s,v==='bohr'?'bohr → Å':'Å');
    };
    const route=s=>{
      const k=key(s);
      if(Object.hasOwn(bases,k)){
        if(once('basis',s)){basis=k;row(s,bases[k])}
      }else if(['hf','rhf','uhf','rks','uks'].includes(k)){
        if(once('ref',s))ref=k;
      }else if(k==='b3lyp/g'||Object.hasOwn(methods,k)){
        if(once('method',s))method=k;
      }else if(['sp','opt','freq','optfreq'].includes(k)){
        if(k==='optfreq'){tasks.add('opt');tasks.add('freq')}else tasks.add(k);
      }else if(/^pal\d+$/.test(k))cores(s,+k.slice(3));
      else if(k.endsWith('scf')&&Object.hasOwn(thresholds,k.slice(0,-3)))tol(s,thresholds[k.slice(0,-3)]);
      else if(/^scfconv(?:[6-9]|1[012])$/.test(k))tol(s,10**-Number(k.slice(7)));
      else if(/^(bohrs?|angs(?:trom)?)$/.test(k))setUnit(s,k);
      else if(k==='nofrozencore'||k==='frozencore')frozenCore(s,k==='nofrozencore');
      else if(k==='nori'){pyscf.ri=false;row(s,'DF off')}
      else if(k==='nosym'||k==='nosymm')row(s,'C1');
      else if(['normalprint','smallprint','largeprint','miniprint','printbasis','noautostart'].includes(k))
        review(s,'—',tr('Output or restart control omitted. A fresh PySCF calculation is prepared.','出力・再開設定を除外し、新規計算を用意します。'));
      else if(/^(?:ri|cosx|aux|autoaux)|\/(?:j|jk|c)$/i.test(k))
        stop(s,tr('Auxiliary bases and ORCA fitting algorithms do not transfer to PySCF density fitting.','補助基底や ORCA の近似法は PySCF の密度フィッティングに直接変換できません。'));
      else if(/^(?:smd|cpcm|cosmo)/.test(k))stop(s,tr('This solvent model cannot be replaced by ddCOSMO automatically.','この溶媒モデルを ddCOSMO に自動変換できません。'));
      else if(/^(?:d[34]|vv10|nl)/.test(k))stop(s,tr('The dispersion correction is unavailable in this runner.','この実行環境では分散補正を再現できません。'));
      else if(/^(?:def)?grid/.test(k))stop(s,tr('ORCA and PySCF grids use different definitions.','ORCA と PySCF の積分格子は定義が異なります。'));
      else stop(s);
    };
    function block(owner,words){
      if(!words.length)return stop('%'+owner,invalid);
      if(owner==='tddft')td=true;
      if(owner==='geom')hasOpt=true;
      for(let j=0;j<words.length;j+=2){
        const k=key(words[j]),v=words[j+1]||'',s='%'+owner+' '+words[j]+' '+v;
        const n=number.test(v)?Number(v.replace(/d/i,'e')):NaN;
        if(!v){stop(s,invalid);return}
        if(!once(owner+'.'+k,s))continue;
        switch(owner+'.'+k){
          case 'scf.maxiter':case 'geom.maxiter':case 'tddft.nroots':{
            const prop=owner==='scf'?'maxCycle':owner==='geom'?'optSteps':'roots';
            const [min,max]=PySCFOptions.limits[prop];
            if(!Number.isInteger(n)||n<min||n>max)stop(s,prop+' · '+min+'–'+max);
            else {pyscf[prop]=n;row(s,prop+' = '+n)}
            break;
          }
          case 'scf.tole':tol(s,n);break;
          case 'scf.convergence':tol(s,Object.hasOwn(thresholds,key(v))?thresholds[key(v)]:NaN);break;
          case 'pal.nprocs':cores(s,n);break;
          case 'method.frozencore':
            if(!/^fc_(?:none|electrons)$/i.test(v))stop(s);
            else frozenCore(s,key(v)==='fc_none');
            break;
          case 'tddft.tda':
            if(!/^(?:true|false)$/i.test(v))stop(s,invalid);
            else {tda=key(v)==='true';row(s,tda?'TDA':'TDDFT / TDHF')}
            break;
          case 'coords.charge':if(n!==charge)stop(s,invalid);break;
          case 'coords.mult':case 'coords.multiplicity':if(n!==multiplicity)stop(s,invalid);break;
          case 'coords.ctyp':case 'coords.ctype':if(key(v)!=='xyz')stop(s);break;
          case 'coords.units':setUnit(s,v);break;
          default:stop(s);
        }
      }
    }
    const lines=text.replace(/^\uFEFF/,'').split(/\r\n?|\n/).map(s=>s.split('#',1)[0].trim()).filter(Boolean);
    if(lines.length>4096||lines.some(s=>s.length>8192))fail(tr('Too many input directives.','入力指定が多すぎます。'));
    let coords=0;
    for(let i=0;i<lines.length;i++){
      const line=lines[i];
      if(line.startsWith('!')){line.slice(1).trim().split(/\s+/).filter(Boolean).forEach(route);continue}
      if(/^\*\s*xyz\b/i.test(line)||/^%coords\b/i.test(line)){
        coords++;
        const pct=line.startsWith('%');
        if(pct){
          let config=line.slice(7);
          while(++i<lines.length&&!/^coords$/i.test(lines[i]))config+=' '+lines[i];
          block('coords',config.trim().split(/\s+/));
          if(!seen.has('coords.charge')||!(seen.has('coords.mult')||seen.has('coords.multiplicity')))
            stop('%coords',tr('Specify charge and multiplicity explicitly.','電荷と多重度を明記してください。'));
        }
        let count=0;
        while(++i<lines.length&&!(pct?/^end$/i.test(lines[i]):lines[i]==='*')){
          const parts=lines[i].split(/[\s,]+/);
          if(parts.length!==4||!/^([a-z]{1,2}|\d+)$/i.test(parts[0]))
            stop('Atom '+(count+1),tr('Check fragments, isotopes or extra columns.','フラグメント・同位体・追加列を確認してください。'));
          count++;
        }
        if(count!==atoms.length||i>=lines.length||pct&&!/^end$/i.test(lines[++i]||''))stop('XYZ',invalid);
        continue;
      }
      const m=line.match(/^%maxcore\s+(\d+)$/i);
      if(m){if(once('maxcore',line))coreMB=+m[1];continue}
      const start=line.match(/^%(pal|scf|geom|tddft|method)\b/i);
      if(start){
        const owner=key(start[1]),words=line.slice(start[0].length).trim().split(/\s+/).filter(Boolean);
        while(i+1<lines.length&&!/^end$/i.test(words.at(-1))&&!/^[!%*$]/.test(lines[i+1]))words.push(...lines[++i].split(/\s+/));
        if(!/^end$/i.test(words.pop()||'')||words.length>100)stop(start[0],invalid);
        else block(owner,words);
      }else stop(line.split(/\s+/)[0]);
    }
    if(coords!==1)stop('XYZ',invalid);
    const profile=PySCFOptions.profile(atoms);
    if(profile.core){pyscf.ecp='def2';review('ECP','def2-ECP',tr('Verify the original effective core potential.','元の有効内殻ポテンシャルと照合してください。'))}
    const e=atoms.reduce((v,a)=>v+atomic.indexOf(a.el),-charge);
    if(Math.abs(charge)>512||multiplicity>1024||e<1||multiplicity>e+1||(e+multiplicity)%2!==1)
      stop('Charge / spin',tr('Check the electron count and multiplicity.','電子数とスピン多重度を確認してください。'));
    else row('XYZ',atoms.length+' atoms · Å · '+charge+' e · M = '+multiplicity);
    if(coreMB!=null){
      const total=coreMB*(spec.cores||1);
      if(coreMB<256||!Number.isSafeInteger(total)||total>16777216)stop('%maxcore '+coreMB,invalid);
      else {
        spec.cores??=1;spec.memoryMB=total;
        review('%maxcore '+coreMB,total+' MB',tr('Per-core memory × processes. Confirm this total against available RAM.','コアあたりの値にプロセス数を掛けた合計です。搭載 RAM と照合してください。'));
      }
    }
    if(!basis)stop('Basis',tr('Specify one supported orbital basis.','対応する軌道基底を 1 つ指定してください。'));
    spec.basis=basis;
    const post=['mp2','ccsd','ccsd(t)'].includes(method);
    if(coreRule&&!post)stop(coreRule,tr('Frozen-core transfer applies to correlated single points only.','凍結内殻の変換は相関法の一点計算専用です。'));
    if(!method&&['hf','rhf','uhf'].includes(ref)){
      method=ref==='hf'?(multiplicity===1?'rhf':'uhf'):ref;
      row(ref.toUpperCase(),methods[method]);
    }else if(!method)stop('Method',tr('Specify a supported electronic method.','対応する電子状態計算法を指定してください。'));
    else if(post){
      if(ref&&!['hf','rhf'].includes(ref))stop(ref,invalid);
      row((ref?ref+' + ':'')+method,methods[method]);
      // ORCA 6.1 Table 2.69 gives ELECTRONS. PySCF takes doubly occupied ORBITALS.
      if(unfreeze){pyscf.frozen=0;row(coreRule,'frozen = 0')}
      else{
        if(profile.heavy)stop('FrozenCore','Verify the frozen orbital count beyond Ar. Use an explicit all-electron correlation setup only when intended.');
        const n=atoms.reduce((v,a)=>{const z=atomic.indexOf(a.el);return v+(z<=4?0:z<=12?1:5)},0);
        const src=coreRule||'FrozenCore · ORCA 6.1';
        if(n>256||2*n>=e)stop(src,tr('Invalid frozen orbital count.','凍結軌道数が範囲外です。'));
        else{
          pyscf.frozen=n;
          review(src,'frozen = '+n,tr('ORCA 6.1 Table 2.69. Check the lowest occupied orbitals and the frozen count against the original output.','ORCA 6.1 表 2.69 に基づきます。低エネルギー側の占有軌道と凍結数を元の出力で確認してください。'));
        }
      }
    }else{
      if(ref&&ref!==(multiplicity===1?'rks':'uks'))stop(ref,invalid);
      const dft=method==='b3lyp/g'?'b3lyp':method;
      review((ref?ref+' + ':'')+method,(multiplicity===1?'RKS':'UKS')+' · '+methods[dft],
        tr('Verify functional convention, grid and integral approximations. B3LYP variants can differ.','汎関数の定義、格子、積分の近似を確認してください。B3LYP の定義は実装ごとに異なり得ます。'));
      method=dft;
    }
    spec.method=method;
    if(tasks.has('sp')&&tasks.size>1||hasOpt&&!tasks.has('opt')||td&&(tasks.has('opt')||tasks.has('freq')))stop('Task',invalid);
    if(td){
      if(tda==null||!seen.has('tddft.nroots'))stop('%tddft',tr('Specify both TDA true / false and NRoots.','TDA true / false と NRoots を両方明記してください。'));
      spec.task=tda?'tda':'tddft';
      review('%tddft',spec.task.toUpperCase(),tr('Check the excitation window and state ordering.','励起空間と状態の順序を確認してください。'));
    }else{
      spec.task=tasks.has('opt')?(tasks.has('freq')?'optfreq':'opt'):tasks.has('freq')?'freq':'sp';
      if(spec.task==='sp')row(tasks.size?'SP':'Default','SP');
      else review([...tasks].join(' + '),spec.task.toUpperCase(),tr('Optimization, derivatives and convergence thresholds differ.','構造最適化の手順、微分、収束閾値は異なります。'));
    }
    if(method&&basis)try{spec.pyscf=validate(spec)}catch(err){stop('PySCF',err.message)}
    const blocked=features.some(f=>f.status==='blocked');
    const result={source,features,blocked,spec:blocked?null:spec,warnings:[...new Set(features.filter(f=>f.note).map(f=>f.note))]};
    if(blocked && globalThis.OrcaNative){
      const native=inspectNative(text);
      if(native.safe){
        // Keep the raw deck out of batch reports. The executor reparses local bytes.
        result.nativeCandidate={engine:'orca-native',task:native.task,cores:native.cores,
          memoryMB:native.memoryMB,requiredFiles:native.files.map(f=>f.kind)};
        result.warnings.push(tr('ORCA Native can preserve this input. Check local resources and required files.',
          'ORCA Native では元の入力を保持できます。計算資源と必要ファイルを確認してください。'));
      }
    }
    return result;
  }
  function geometryDifference(a,b){
    if(!Array.isArray(b)||a.length!==b.length||a.some((x,i)=>x.el!==b[i]?.el||!['x','y','z'].every(k=>Number.isFinite(b[i][k]))))return null;
    const d=(x,y)=>Math.hypot(x.x-y.x,x.y-y.y,x.z-y.z);
    let diff=0;
    for(let i=0;i<a.length;i++)for(let j=0;j<i;j++)diff=Math.max(diff,Math.abs(d(a[i],a[j])-d(b[i],b[j])));
    return Number.isFinite(diff)?diff:null;
  }
  function compare(mapping,logText,candidate){
    if(!mapping?.spec||mapping.blocked)fail(tr('Resolve the blocked settings first.','未対応の設定を先に解決してください。'));
    if(typeof logText!=='string'||logText.length>32*1024*1024)fail('ORCA log ≤ 32 MiB');
    const log=Formats.parse(logText,'reference.out'),s=mapping.spec;
    if(log.format!=='orca-output')fail(tr('Select an ORCA output log.','ORCA の出力ログを選んでください。'));
    const warnings=[],optimized=s.task.startsWith('opt');
    if(!log.terminated||!log.converged||!Number.isFinite(log.energy))warnings.push(tr('Normal termination and a converged energy are required.','正常終了と収束エネルギーが必要です。'));
    const diff=geometryDifference(s.atoms,log.atoms);
    if(diff===null||s.charge!==log.charge||s.multiplicity!==log.multiplicity||!optimized&&diff>1e-5)
      warnings.push(tr('Geometry, atom order, charge or spin differs.','構造・原子順・電荷・スピンが一致しません。'));
    const input=[];
    try{
      for(const row of logText.matchAll(/^[ \t]*\|[ \t]*(\d+)>[ \t]?([^\n\r]*)/gm)){
        if(input.length>=4096)throw Error();
        input.push(row);
      }
      if(input.filter(m=>+m[1]===1).length!==1||input.length>4096)throw Error();
      const echoedInput=map(input.map(m=>m[2]).filter(s=>!/^\s*\*+END OF INPUT\*+\s*$/i.test(s)).join('\n'));
      const echoed=echoedInput.spec;
      const delta=echoed&&geometryDifference(s.atoms,echoed.atoms);
      const convention=r=>/(?:^|\s)B3LYP\/G(?:\s|$)/i.test(r.source.route);
      if(delta==null||delta>1e-5||['method','basis','charge','multiplicity','task'].some(k=>echoed[k]!==s[k])||
        convention(echoedInput)!==convention(mapping)||JSON.stringify(echoed.pyscf)!==JSON.stringify(s.pyscf))throw Error();
    }catch{warnings.push(tr('The echoed input is missing, ambiguous or different.','ログの入力欄が不明、複数、または設定と一致しません。'))}
    const ref={compatible:!warnings.length,energy:log.energy,deltaHa:null,maxDistanceChange:diff,optimized,warnings};
    return candidate==null?ref:compareResult(mapping,ref,candidate);
  }
  function compareResult(mapping,ref,candidate){
    const s=mapping.spec,warnings=ref.warnings.slice(),optimized=ref.optimized;
    const energy=typeof candidate==='number'?candidate:candidate?.energy;
    if(candidate!=null){
      let ok=Number.isFinite(energy);
      if(typeof candidate==='object'){
        if(candidate.calculation){
          const c=candidate.calculation;
          const fields=['convTol','maxCycle','ri','newton','solvent','frozen','damping','levelShift','x2c','sgx','ecp'];
          if(['pbe','pbe0','b3lyp','cam-b3lyp','wb97x'].includes(s.method))fields.push('grid');
          if(['tddft','tda'].includes(s.task))fields.push('roots');
          if(optimized)fields.push('optSteps');
          if(c.basis!==s.basis||c.method!==s.method||fields.some(k=>c.pyscf?.[k]!==s.pyscf[k])){
            warnings.push(tr('PySCF settings changed after transfer.','転送後に PySCF の計算条件が変更されています。'));
          }
        }
        const label=String(candidate.method).split('·')[1]?.trim().toLowerCase().replace(/^[ru]ks\s+/,'');
        const d=geometryDifference(s.atoms,optimized?candidate.trajectory?.[0]?.atoms:candidate.atoms);
        ok=ok&&d!=null&&d<=1e-5&&geometryDifference(s.atoms,candidate.atoms)!=null&&candidate.converged===true&&candidate.energyUnit==='Ha'&&
           candidate.task===s.task&&candidate.charge===s.charge&&candidate.multiplicity===s.multiplicity&&
           (candidate.frozen??0)===(s.pyscf.frozen??0)&&
           (label===s.method+' / '+s.basis||candidate.method===s.method&&candidate.basis===s.basis)&&
           !/·\s*(?:ddCOSMO|DF|Newton)\b/i.test(candidate.method);
      }
      if(!ok)warnings.push(tr('Check the PySCF result, basis, task, frozen count, spin and structure.','PySCF 結果、基底、計算の種類、凍結数、スピン、構造を確認してください。'));
    }
    return {...ref,compatible:!warnings.length&&ref.compatible,warnings,
      deltaHa:!warnings.length&&ref.compatible&&Number.isFinite(energy)?energy-ref.energy:null};
  }
  const inspectNative=text=>globalThis.OrcaNative?.parse(text) ??
    {safe:false,issues:[tr('The ORCA Native parser is unavailable.','ORCA Native を読み込めません。')],source:null,files:[]};
  globalThis.Migration=Object.freeze({map,inspectNative,compare,compareResult});
})();
