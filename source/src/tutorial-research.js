// These instructions observe the same forms and completed tasks as unguided studies.
globalThis.researchCoach=function({key,cue,requireAction,tr,live,skipSave,conclude,runStudy}){
  const el=id=>document.getElementById(id);
  function explain(id,text,n,total,next){
    if(live())cue(el(id),text,n,total,next,null,null,null,null,tr('Read the settings and results','設定と結果を確認'));
  }
  function save(id,words,n,result){
    const again=()=>save(id,words,n,result);
    requireAction(el(id),words,n,n,()=>conclude(result,again),{skipSave});
  }
  if(key==='diamond'){
    const read=()=>{
      const r=el('bgResult')?.studyResult;
      if(!r)return false;
      if(!r.converged||!Number.isFinite(r.gapEV)){
        explain('bgResult',tr('The calculation did not converge. Review the input before running again.','計算が収束しませんでした。条件を確認してから再計算します。'),3,4,run);
        return true;
      }
      const value=r.gapEV.toFixed(3)+' eV';
      const result={value,message:tr('This is the calculated gap between occupied and empty bands at the sampled points.','調べた点で、電子が入った帯と空いた帯の間にあるエネルギー差です。'),
        detail:[r.settings.crystalName,r.xc,r.basis,r.mesh.join(' × '),tr('Check a denser mesh before drawing conclusions.','より細かい格子でも値が安定するか確認しましょう。')].join(' · ')};
      explain('bgGraph',tr('Look for the highest filled band and the lowest empty band. Their edges can occur at different points.','電子が入った帯の上端と、空いた帯の下端を見ます。左右の位置は違っていても構いません。'),3,4,
        ()=>save('bgSVG',tr('Save the band plot as SVG or continue.','バンド図を SVG で保存できます。'),4,result));
      return true;
    };
    function run(){
      if(el('bgRun').disabled)return notify(tr('Open this tutorial in Desktop with PySCF.','PySCF が使える Desktop 版で開いてください。'));
      runStudy(el('bgRun'),tr('Run the band calculation. The task list tracks its progress.','「ローカル実行」を押します。進み具合はタスク一覧で確認できます。'),2,4,read);
    }
    return explain('bgMesh',tr('Keep C for diamond. The mesh sets how many points we sample in the crystal. Try 2 2 2 first.','ダイヤモンドは C のままです。格子の数字を大きくすると細かく調べられます。まず 2 2 2 で試します。'),1,4,run);
  }
  const pair=key==='isotope',total=pair?7:4;
  const sites=()=>Array.from(document.querySelectorAll('#qsNuc [data-qh]:checked'),v=>v.dataset.qh);
  function start(){
    explain('qsKind',tr('Choose NEO-HF. We will let one hydrogen nucleus spread out and hold its partner still.','NEO-HF を選びます。片方の原子核の位置を固定して、もう片方がどこまで広がるか計算します。'),1,total,()=>run());
  }
  function run(first){
    const mass=first?'D':'H',site=sites()[0];
    if(el('qsKind').value!=='NEO-HF')return start();
    if(sites().length!==1||first&&site!==String(first.atom)){
      return explain('qsNuc',tr('Check just one atom. Keep the same atom for both runs.','チェックは1個だけにします。2回とも同じ原子を選びます。')+(first?' H'+first.atom:''),first?4:1,total,()=>run(first));
    }
    const iso=el('qsIso'+site);
    if(iso.value!==mass)return requireAction(iso,tr('Choose '+mass+' for this atom. Keep all other settings unchanged.','同じ原子で '+mass+' を選びます。ほかの設定は変えません。'),first?4:1,total,()=>run(first),{event:'change',valid:()=>iso.value===mass});
    runStudy(el('qsRun'),tr('Run the calculation for '+mass+'. Watch the task list for the result.',mass+' の「ローカル計算」を押します。タスク一覧で計算の進み具合を確認できます。'),first?5:2,total,()=>read(first,mass));
  }
  function read(first,mass){
    const box=el('qsResult'),r=box?.studyResult,job=box?.studyInput;
    if(!r||!job)return false;
    const p=r.nuclei?.[0];
    const signature=JSON.stringify({...job,nuclei:job.nuclei?.map(v=>v.atom)});
    if(job.kind!=='NEO-HF'||!r.converged||r.nuclei?.length!==1||p.isotope!==mass||!Number.isFinite(p.rmsA)||
      !Number.isFinite(p.normalization)||Math.abs(p.normalization-1)>1e-5||first&&signature!==first.signature){
      explain('qsResult',tr('Check convergence, the atom and the settings. Start another matched pair before comparing.','収束と原子、計算条件を確認します。同じ条件で最初から計算し直しましょう。'),1,total,start);
      return true;
    }
    const width=p.rmsA.toFixed(5)+' Å',about=job.kind+' · '+job.basis+' · '+mass+p.atom;
    if(pair&&!first){
      explain('qsDensity',tr('The peak marks where H is most likely along this line. Its 3D spread (RMS) is ','山の高い所ほど、この線上で水素核が見つかりやすい場所です。立体的な広がり（RMS）は ')+width,3,total,()=>run({atom:p.atom,width:p.rmsA,signature}));
      return true;
    }
    const result=pair?{
      value:'H '+first.width.toFixed(5)+' → D '+width,
      message:Math.abs(first.width-p.rmsA)<1e-5?tr('The widths agree at this precision.','この精度では広がりは同じです。'):
        (first.width>p.rmsA?'D':'H')+tr(' has the smaller spread in this calculation.',' の方が狭く分布しました。'),
      detail:about+' · '+tr('One mobile nucleus, same geometry and basis.','動く核は1個。構造と基底は共通です。')
    }:{value:width,message:tr('RMS describes how widely this nucleus spreads around its mean position.','中心からどれくらい離れて分布するかを表す値です。'),
      detail:about+' · ∫ρ = '+p.normalization.toFixed(6)};
    explain('qsDensity',pair?tr('Read RMS above the plot. Smaller values mean a narrower distribution.','図の上の RMS を見ます。値が小さいほど狭く分布します。'):
      tr('This graph cuts through the nuclear cloud. The integral ∫ρ in the table counts the whole cloud. It should be 1 for one nucleus.','図は原子核の広がりの断面です。表の ∫ρ は全体を足した値で、原子核1個なら 1 になります。'),total-1,total,
      ()=>save('qsJSON',tr('Save the numerical result as JSON or continue.','JSON で計算結果を保存できます。'),total,result));
    return true;
  }
  start();
};
