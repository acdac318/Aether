// Advanced job entry points. Never run text supplied by an input file.
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const atom=(el,z=0)=>({el,x:0,y:0,z});
  const examples=[
    ['Cu²⁺','UHF · ²D · def2-SVP',[atom('Cu')],2,2,{}],
    ['Fe²⁺','UHF · quintet · def2-SVP',[atom('Fe')],2,5,{}],
    ['AuH','RHF · 1.52 Å · def2-ECP',[atom('Au'),atom('H',1.52)],0,1,{ecp:'def2'}],
    ['HCl','RHF · 1.275 Å · SFX2C-1e',[atom('Cl'),atom('H',1.275)],0,1,{x2c:true}],
    ['HF','PBE0 · 0.92 Å · DF-J / SGX-K',[atom('F'),atom('H',.92)],0,1,{sgx:true,grid:1}]
  ];
  actions.metals=()=>{
    const p=PySCFOptions.profile(state.m.atoms);
    show(t('Metals & relativity','金属・相対論'),'',
      '<div class="list">'+choice('metalJob','',esc(state.m.name),t('Current structure','現在の構造')+' · def2-SVP · '+(p.core?'def2-ECP · '+p.core+' e⁻':t('All electron','全電子')))+
      '</div><p>'+t('Check charge, spin and competing electronic states. These starting geometries and basis sets are for testing.','電荷・多重度・競合する電子状態を確認してください。以下は動作確認用の初期構造と基底です。')+'</p>'+
      '<div class="list">'+examples.map(([name,desc],i)=>choice('metalJob','',name,desc,'data-id="'+i+'"')).join('')+'</div>'+
      bar(btn('import',t('Open file…','構造を開く…'))+btn('orcaLab','ORCA · Advanced…')));
  };
  actions.metalJob=el=>{
    const m=state.m;
    const [name,,atoms,charge,multiplicity,pyscf]=examples[el.dataset.id]||[m.name,'',m.atoms,m.charge,m.multiplicity||1,{ecp:PySCFOptions.profile(m.atoms).ecp}];
    return openPySCFJob({name,atoms,charge,multiplicity,pyscf,method:pyscf.sgx?'pbe0':multiplicity>1?'uhf':'rhf',basis:'def2-svp',task:'sp',cores:1,memoryMB:1024});
  };
  actions.localCC=async()=>{
    const api=globalThis.orcaJobAPI,data=api.ready()?await api.list():null,online=data?.engines.includes('psi4');
    const methods={'dlpno-ccsd(t0)':'DLPNO-CCSD(T0)','dlpno-ccsd(t)':'DLPNO-CCSD(T) · iterative','dlpno-ccsd':'DLPNO-CCSD',rhf:'RHF',pbe0:'PBE0',b3lyp:'B3LYP'};
    show('Psi4 · DLPNO / COSX','',bar(named()+'<small>'+ (online?'Psi4':t('Offline setup','オフライン設定'))+'</small>')+
      '<p>'+t('Closed-shell singlet · C₁ · H–Ar. Check the triples variant and PNO thresholds before comparing engines.','閉殻一重項 · C₁ · H〜Ar。エンジン間の比較では三重励起補正の種類と PNO 閾値を確認してください。')+'</p>'+
      '<div class="split">'+select(t('Method','手法'),'ccMethod',methods)+select(t('Basis','基底'),'ccBasis',{'cc-pvdz':'cc-pVDZ','cc-pvtz':'cc-pVTZ','def2-svp':'def2-SVP','def2-tzvp':'def2-TZVP'})+
      select('PNO','ccPno',{normal:'Normal',tight:'Tight',loose:'Loose'})+select('SCF','ccCosx',{df:'DF',cosx:'DFDIRJ + COSX'})+
      field('CPU','ccCores',1,'number','min="1" step="1"')+field('RAM · MB','ccMemory',2048,'number','min="256" step="1"')+
      '</div><label class="row" style="flex-direction:row"><input type="checkbox" id="ccFreeze" checked>Frozen core</label>'+
      (!online?'<p>'+t('Set AETHER_PSI4 to the absolute path of a Python with Psi4 installed before starting Aether Research.','Psi4 導入済みの Python の絶対パスを AETHER_PSI4 に設定してから Aether Research を起動します。')+'</p>':'')+
      bar(btn('ccSave',t('Save input','入力を保存'))+(online?primary('ccRun',t('Queue job','キューに追加')):'')));
    $('#ccMethod').onchange=()=>{
      const local=$('#ccMethod').value.startsWith('dlpno');
      $('#ccFreeze').disabled=$('#ccPno').disabled=!local;$('#ccFreeze').checked=local;
      if(!local)$('#ccPno').value='normal';
    };
  };
  function ccSpec(){
    const {atoms,name,charge,multiplicity=1}=state.m,method=$('#ccMethod').value;
    if(multiplicity!==1||Molecule.electrons(state.m)%2||PySCFOptions.profile(atoms).heavy)throw Error('Use an H–Ar closed-shell singlet.');
    if(method.startsWith('dlpno')&&Molecule.electrons(state.m)<4)throw Error('Use at least two occupied pairs.');
    return {engine:'psi4',name,atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),charge,multiplicity,method,task:'sp',basis:$('#ccBasis').value,
      cores:$('#ccCores').valueAsNumber,memoryMB:$('#ccMemory').valueAsNumber,psi4:{pno:$('#ccPno').value,freezeCore:$('#ccFreeze').checked,cosx:$('#ccCosx').value==='cosx'}};
  }
  actions.ccSave=()=>download('psi4-input.json',JSON.stringify(ccSpec(),null,2),'application/json');
  actions.ccRun=async el=>{
    el.disabled=true;
    try{await globalThis.orcaJobAPI.enqueue(ccSpec());TaskDesk.queued(el)}finally{el.disabled=false}
  };
})();
