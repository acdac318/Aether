'use strict';
// Session tasks own their input and result even when a different tab or
// calculator occupies the editor. Desktop jobs remain owned by Job Center.
;(()=>{
  const live=new Map(),rows=new Map();
  const t=RunInsights.text;
  let serial=0, pending=0, clock, request, offline=false, watched;
  const labels={
    running:['Running','計算中'],queued:['Queued','待機中'],stopping:['Stopping','停止処理中'],
    done:['Complete','完了'],warning:['Check result','要確認'],failed:['Failed','失敗'],stopped:['Stopped','中止']
  };
  const active=r=>['running','queued','stopping'].includes(r.status);
  const visible=()=>studio.tab==='taskPanel'&&!document.body.classList.contains('closedDock')&&!document.hidden;
  const elapsed=r=>Math.max(0,((r.end??performance.now())-r.start)/1000);
  const list=()=>$('#taskDesk');
  const isDyn=r=>r.kind==='dynamics';
  function badge(){
    const n=[...rows.values()].filter(active).length;
    for(const tab of $$('[data-action="taskPanel"]')){
      const text=t('Tasks','タスク');
      if(tab.textContent!==text)tab.textContent=text;
      tab.dataset.count=n||'';
      tab.title=text+(n?' · '+n+' '+t('running or queued','件を処理中'):'');
      tab.setAttribute('aria-label',tab.title);
    }
  }
  function steps(r){
    if(r.stages)return r.stages;
    if(r.kind==='desktop')return [t('Queue','待機'),t('Calculation','計算'),t('Output','出力')];
    if(isDyn(r)){
      if(r.task==='opt')return [t('Energy','エネルギー'),t('Relaxation','構造最適化'),t('Geometry','最終構造')];
      return [r.task==='freq'?t('Energy','エネルギー'):t('Relaxation','構造最適化'),t('Vibrations','振動解析'),t('Spectrum','IR 作図')];
    }
    return [t('Setup','準備'),r.method==='custom'?t('Evaluation','計算'):'SCF',t('Output','出力')];
  }
  function title(r){
    if(r.title)return r.title;
    if(r.kind==='desktop')return r.level||r.name;
    if(!isDyn(r))return r.method+' · '+t('Energy','エネルギー');
    return r.task==='opt'?t('Geometry optimization','構造最適化'):r.task==='freq'?t('Vibrations & IR','振動解析・IR描画'):t('Optimize & IR','構造最適化・IR描画');
  }
  function describe(r){
    const trace=r.trace||{},p=trace.scf?.at(-1),last=trace.scf?.at(-2),q=trace.opt?.at(-1),f=trace.freq?.at(-1);
    const out=[];
    if(r.progress)out.push(r.progress);
    if(r.status==='queued')out.push(r.waitingFor||t('Waiting for a worker','実行待ち'));
    if(q)out.push(t('Optimization','構造最適化')+' '+q[0]+(r.maxSteps?' / '+t('limit ','上限 ')+r.maxSteps:'')+' · '+t('max gradient','最大勾配')+' '+q[1].toExponential(3)+' '+(trace.unit||'Ha/Bohr'));
    if(f)out.push((trace.analytic?t('Hessian stage','ヘッセ行列の処理'):t('Displacements','変位点'))+' '+f[1]+' / '+trace.total+' · '+Math.floor(100*f[1]/trace.total)+'%');
    if(p){
      const diff=last&&last[0]<p[0]?' · |ΔE| '+Math.abs(p[1]-last[1]).toExponential(2)+' Ha':'';
      out.push((trace.evaluation?t('Evaluation ','電子状態計算 ')+trace.evaluation+' · ':'')+'SCF '+p[0]+' · '+num(p[1],9)+' Ha'+diff);
    }
    if(trace.device)out.push(trace.device.toUpperCase()+(trace.peakMiB?' · '+Math.round(trace.peakMiB)+' MiB':''));
    if(active(r)&&!out.length)out.push(r.kind==='desktop'||r.kind==='study'?t('Waiting for solver output','計算エンジンの出力待ち'):t('Preparing integrals','分子積分を準備中'));
    if(r.summary)out.push(r.summary);
    if(r.error)out.push(r.error);
    return out.join('\n');
  }
  function detail(r,node){
    if(!node.open)return;
    const f=r.trace?.freq?.at(-1),meter=node.querySelector('progress');
    meter.hidden=!f&&!r.total;
    if(f){meter.max=r.trace.total;meter.value=f[1]}
    else if(r.total){meter.max=r.total;meter.value=r.done}
    const info=node.querySelector('.tdStep'),body=node.querySelector('.tdTraces');
    const msg=describe(r);
    if(info.textContent!==msg)info.textContent=msg;
    const sec=elapsed(r),key=r.rev+'-'+(active(r)?Math.floor(sec):'end');
    if(body.dataset.rev===key)return;
    body.dataset.rev=key;
    body.innerHTML=(active(r)?'':'<div class="tdTime">'+t('Elapsed','経過')+' '+sec.toFixed(2)+' s</div>')+
      RunInsights.traces(r.trace||{},sec,r.estimate,active(r)&&r.status!=='queued')+
      (r.curve?RunInsights.plot(r.curve.points,r.curve.title,r.curve.x,r.curve.y):'');
  }
  function control(r,node){
    const host=node.querySelector('.tdButtons');
    host.replaceChildren();
    function button(text,click,css=''){
      const el=document.createElement('button');
      el.type='button';el.className='btn '+css;el.textContent=text;
      el.onclick=async()=>{
        try{el.disabled=true;await click(el)}
        catch(e){notify(e.message)}
        finally{el.disabled=false}
      };
      host.append(el);
    }
    if(r.kind==='desktop'){
      const act=name=>el=>{el.dataset.id=String(r.serverId);return actions[name](el)};
      if(r.status==='done')button(t('Open result','結果を見る'),act('jobsOpen'),'primary');
      if(active(r)&&r.status!=='stopping')button(t('Stop','中止'),act('jobsStop'),'tdStop');
      if(r.started)button(t('Log','ログ'),act('jobsLog'));
    }else{
      if(active(r)&&r.stop)button(t('Stop','中止'),r.stop,'tdStop');
      if(r.open)button(t('Open result','結果を見る'),r.open,'primary');
      if(!active(r))button(t('Remove from list','一覧から外す'),()=>{
        rows.delete(r.key);node.remove();render();
      },'tdForget');
    }
  }
  function card(r){
    const node=document.createElement('details');
    node.className='tdCard';
    node.dataset.key=r.key;
    node.innerHTML='<summary><span class="tdTitle"></span></summary><div class="tdContent"><div class="tdLine"><span class="tdTrack" role="img"><i></i><i></i><i></i></span>'+
      '<span class="tdName"></span><span class="tdStatus"></span></div>'+
      '<div class="tdStages"></div><div class="tdMeta"></div>'+
      '<progress hidden></progress><div class="tdStep"></div><div class="tdTraces"></div><div class="tdButtons"></div></div>';
    node.querySelector('.tdTitle').textContent=r.id+'. '+title(r);
    node.querySelector('.tdName').textContent=r.kind==='desktop'?'#'+r.serverId+' · '+r.name:r.name||r.level;
    node.querySelector('.tdMeta').textContent=[r.level,r.resources].filter(Boolean).join(' · ');
    node.querySelector('.tdStages').innerHTML=steps(r).map(v=>'<span>'+esc(v)+'</span>').join('');
    node.open=r.expanded===true;
    node.ontoggle=()=>{r.expanded=node.open;if(!r.expanded&&watched===r)watched=null;detail(r,node)};
    return node;
  }
  function paint(r,node){
    const n=r.phase;
    if(node.dataset.status!==r.status){
      node.dataset.status=r.status;
      control(r,node);
    }
    if(node.dataset.phase!==n+'-'+r.status){
      node.dataset.phase=n+'-'+r.status;
      const stage=steps(r)[n],label=t(...labels[r.status]);
      node.querySelector('.tdStatus').textContent=active(r)&&r.status==='running'?stage:label;
      node.querySelector('.tdTrack').setAttribute('aria-label',label+' · '+(n+1)+' / 3 · '+stage);
      for(const selector of ['.tdTrack i','.tdStages span'])node.querySelectorAll(selector).forEach((e,i)=>{
        e.className=i<n||r.status==='done'?'passed':i===n?'current':'';
      });
    }
    detail(r,node);
  }
  function render(){
    pending=0;
    const root=list();
    if(!root||!visible())return;
    const running=$('#tdActive'),history=$('#tdPast');
    let count=0,previous=0,first=true;
    const stops=new Set();
    const sorted=[...rows.values()].sort((a,b)=>b.order-a.order||b.id-a.id);
    const nodes=new Map([...root.querySelectorAll('.tdCard')].map(n=>[n.dataset.key,n]));
    for(const r of sorted){
      const now=active(r),dest=now?running:history;
      if(now)count++;
      let node=nodes.get(r.key);
      nodes.delete(r.key);
      if(!node)node=card(r);
      node.title=[r.name,r.level].filter(Boolean).join(' · ');
      const index=now?count-1:previous++;
      if(dest.children[index]!==node)dest.insertBefore(node,dest.children[index]||null);
      paint(r,node);
      if(r.stopId){
        const stop=node.querySelector('.tdStop');
        if(stop)stop.id=stops.has(r.stopId)?'':r.stopId;
        stops.add(r.stopId);
      }
      if(isDyn(r)){
        const lead=now&&first;
        if(lead)first=false;
        for(const [selector,id] of [['.tdStatus','dynStage'],['progress','dynProgress'],['.tdStep','dynStep'],['.tdTraces','dynInsights'],['.tdStop','dynCancel']]){
          const el=node.querySelector(selector);
          if(el&&el.id!==(lead?id:''))el.id=lead?id:'';
        }
      }
    }
    for(const stale of nodes.values())stale.remove();
    $('#tdCount').textContent=count+' '+t('active','件を処理中');
    $('#tdIdle').hidden=sorted.length>0;
    $('#tdOffline').hidden=!offline;
  }
  function schedule(){
    if(!pending&&visible()&&list())pending=setTimeout(render,80);
  }
  function update(){
    clearTimeout(pending);badge();render();
  }
  function panel(){
    if(!list()||list().lang!==globalThis.interfaceLanguage){
      toolBody.innerHTML='<section id="taskDesk"><div class="tdHeading"><strong>'+t('Tasks','タスク一覧')+'</strong><span id="tdCount"></span></div>'+
        '<p id="tdOffline" hidden>'+t('Job Center disconnected. Last known state shown.','ジョブ管理と未接続です。最後に取得した状態を表示しています。')+'</p>'+
        '<div id="tdActive"></div><p id="tdIdle">'+t('No active tasks','実行中のタスクはありません')+'</p>'+
        '<div id="tdPast"></div></section>';
      list().lang=globalThis.interfaceLanguage;
    }
    if($('#riFloating'))$('#riFloating').hidden=true;
    update();
    if(!clock){
      clock=setInterval(()=>{
        if(!visible()){clearInterval(clock);clock=null;return}
        render();poll();
      },1000);
      poll();
    }
  }
  async function poll(){
    if(request||!globalThis.orcaJobAPI?.ready()||$('#panel').open&&$('#localJobs'))return;
    request=true;
    try{await orcaJobAPI.list()}
    catch{offline=true}
    finally{request=false}
  }
  function jobs(jobs){
    offline=false;
    const keys=new Set();
    for(const j of jobs){
      if(!Number.isSafeInteger(j.id)||!Object.hasOwn(labels,j.status))continue;
      const key='job-'+j.id;
      keys.add(key);
      const r=rows.get(key)||{key,id:++serial,kind:'desktop',serverId:j.id,rev:0};
      const order=j.created||j.started||r.order||Date.now();
      Object.assign(r,{order,started:j.started,status:j.status,name:j.name,level:[j.engine,j.method,j.basis].filter(Boolean).join(' · '),
        resources:j.cores+' CPU · '+j.memoryMB+' MB',trace:j.progress||j.measurement?.trace||r.trace||{},estimate:j.prediction,
        phase:j.status==='queued'?0:j.status==='done'?2:1,waitingFor:j.waitingFor,error:j.error,
        summary:Number.isFinite(j.energy)?num(j.energy,10)+' Ha':'',
        start:performance.now()-Math.max(0,(j.ended||Date.now())-(j.started||order)),end:performance.now()});
      r.rev++;
      rows.set(key,r);
    }
    for(const [key,r] of rows)if(r.kind==='desktop'&&!keys.has(key))rows.delete(key);
    badge();schedule();
  }
  // Remember even a short completed density calculation. Only discard
  // transient previews superseded immediately by another slider position.
  function field(worker,title,iso,count,mode){
    const molecule=structuredClone(state.m),method=state.method,result=state.result;
    const mo=state.mo,quality=view.surface?.quality;
    begin(worker,{kind:'field',title,name:molecule.name,level:t('Isovalue','等値')+' '+iso,phase:1,
      start:performance.now(),total:count,done:0,progress:t('Computing grid','格子を計算中'),
      stages:[t('Setup','準備'),t('Grid','格子'),t('Surface','等値面')],
      present:mode!=='cube'&&result?()=>{
        if(state.result!==result&&!globalThis.MoleculeTabs?.showResult(result))
          openMolecule(molecule,{method,result,run:false,record:false});
        if(quality&&view.surface)view.surface.quality=quality;
        if(mode==='orbital'){state.iso=iso;setMode(mode,mo)}
        else showStudySurface(mode,iso);
      }:undefined,
      stop(){
        if(state.grid!==worker)return;
        stopGrid();
        const info=$('#fieldStatus')||$('#meshStatus');
        if(info)info.textContent=t('Stopped','中止');
      }});
  }
  function fieldStep(worker,done){
    const r=live.get(worker);
    if(r){r.done=done;r.progress=t('Grid blocks','格子の分割領域')+' '+done+' / '+r.total;schedule()}
  }
  function begin(worker,options){
    const id=++serial,key='web-'+id;
    const r={id,key,order:Date.now(),rev:0,status:'running',phase:0,trace:{},...options,expanded:false};
    live.set(worker,r);rows.set(key,r);update();
    return r;
  }
  function electronic(worker,run,start){
    const {m,method,label}=run;
    return begin(worker,{kind:'electronic',method:run.definition?'custom':method.toUpperCase(),start,name:m.name,level:label,
      stop(){
        if(state.job===worker){cancel();refresh();results();save();return}
        worker.onmessage=worker.onerror=null;worker.terminate();
        RunInsights.end(worker);
        globalThis.MoleculeTabs?.updateJob(worker,{job:null,progress:null,failed:''});
      },
      present:result=>{
        if(state.result!==result&&!globalThis.MoleculeTabs?.showResult(result))openMolecule(m,{method,result,run:false,record:false});
        actions.reportView();
      }
    });
  }
  function cycle(w,p){
    const r=live.get(w);
    if(!r)return;
    if(p.workers>1&&p.stage==='freq')r.progress=t('Parallel workers','並列計算')+' × '+p.workers;
    if(r.method==='custom')RunInsights.point(r.trace,'scf',p.iteration,p.energy);
    r.phase=1;r.rev++;schedule();
  }
  function step(w,p){
    const r=live.get(w);
    if(!r)return;
    if(p.stage==='freq'||p.stage==='opt'&&r.task==='opt')r.phase=1;
    r.rev++;
    if(r.lastStage!==p.stage&&p.stage!=='scf'){
      r.lastStage=p.stage;clearTimeout(pending);render();
    }else schedule();
  }
  // Shared runner for native algorithms with their own progress events.
  // No dialog node or mutable method setting is used to route worker replies.
  // Preserve scientific options across repeated opens without retaining
  // the live modal or a mutable input shared with the next calculation.
  function options(prefix){
    const fields=[...$('#panel').querySelectorAll('input[id],select[id],textarea[id]')]
      .filter(e=>e.id.startsWith(prefix)&&!['password','file','hidden'].includes(e.type))
      .map(e=>[e.id,e.value,e.checked]);
    return ()=>{
      for(const [id,value,checked] of fields){
        const el=document.getElementById(id);
        if(!el||!$('#panel').contains(el))continue;
        el.value=value;
        if(checked!=null)el.checked=checked;
      }
    };
  }
  // Jobs sent to a local calculation service can outlive their form. The
  // service owns cancellation, so never offer a fake Stop button for it.
  async function submit({title,level,name,compute,present,stop,configure,background=false,stages,summary}){
    const owner=state.m,token={},start=performance.now();
    const signature=()=>JSON.stringify([owner.atoms,owner.charge,owner.multiplicity,state.method]);
    const key=signature();
    if(!background){close();$('#panel').replaceChildren()}
    let cancelled=false;
    const task=begin(token,{kind:'study',title,level:level||'',name:name||owner.name,start,phase:1,present,stages,
      stop:stop&&(()=>{
        cancelled=true;stop();finish(token);
      })});
    if(!background)watch(task);
    else signal(task);
    function report(label,done,total,p){
      if(cancelled)return;
      Object.assign(task,{progress:label,done,total});task.rev++;
      if(p?.iteration&&Number.isFinite(p.energy)){
        if(p.iteration<=task.trace.scf?.at(-1)?.[0])task.trace.scf=[];
        RunInsights.point(task.trace,'scf',p.iteration,p.energy);
      }
      if(p?.gradient!=null)RunInsights.point(task.trace,'opt',p.iteration,p.gradient);
      schedule();
    }
    let result,error;
    try{result=await compute(report)}
    catch(e){if(e?.name==='AbortError'&&background){finish(token);throw e}error=e?.message||String(e)}
    if(cancelled)return;
    const follow=watching(task)&&owner===state.m&&signature()===key;
    if(result&&summary)task.progress=summary(result);
    finish(token,result,error);
    if(error){
      if(follow)configure?.(error);
      notify(title+' · '+error);
      if(background)throw Error(error);
    }else if(task.open&&follow){
      try{await task.open()}catch(e){notify(e.message)}
    }else if(!background)notify(title+' · '+t('Ready in Tasks','タスクで結果を確認できます'));
    return result;
  }
  function launch({title,level,input,source,stopId,configure,present,progress,receive,stages,curve}){
    const owner=state.m,original=structuredClone(owner),method=state.method;
    const fingerprint=m=>JSON.stringify([m.atoms,m.charge,m.multiplicity||1]);
    const key=fingerprint(original);
    const url=source?URL.createObjectURL(new Blob([source],{type:'text/javascript'})):workerURL;
    let w;
    try{w=new Worker(url)}
    catch(e){notify(e.message);return}
    finally{if(source)URL.revokeObjectURL(url)}
    close();$('#panel').replaceChildren();
    const task=begin(w,{kind:'native',title,name:original.name,level,start:performance.now(),stopId,expanded:true,
      stages:stages||[t('Setup','準備'),t('Calculation','計算'),t('Output','出力')],
      present(result){
        if(fingerprint(state.m)!==key)openMolecule(original,{method,run:false,record:false});
        present(result);
      },
      stop(){
        done();
        if(owner===state.m&&!document.querySelector('dialog[open]'))configure?.();
      }});
    function done(result,error){
      if(!live.has(w))return;
      const follow=watching(task)&&state.m===owner&&fingerprint(state.m)===key;
      w.onmessage=w.onerror=null;w.terminate();
      finish(w,result,error);
      if(result&&follow)task.open();
      else if(error){if(follow)configure?.();notify(error)}
      else if(result)notify(title+' · '+t('Ready in Tasks','タスクで結果を確認できます'));
    }
    function report(p){
      task.phase=1;task.rev++;
      if(curve){
        const [x,y]=curve.value(p);
        if(Number.isFinite(x)&&Number.isFinite(y)){
          task.curve??={...curve,points:[]};
          task.curve.points.push([x,y]);
          if(task.curve.points.length>160)task.curve.points.shift();
        }
      }
      if(Number.isFinite(p.step)&&(p.steps||p.total)>0){task.done=p.step;task.total=p.steps||p.total}
      if(p.iteration!=null&&p.total>0){task.done=p.iteration;task.total=p.total}
      if(p.phase==='field')task.phase=2;
      if(p.gradient!=null)RunInsights.point(task.trace,'opt',p.iteration,p.gradient);
      if(p.iteration!=null&&Number.isFinite(p.energy)){
        if(p.iteration<=task.trace.cycles)task.trace.scf=[];
        RunInsights.point(task.trace,'scf',p.iteration,p.energy);
      }else{
        if(p.total>0&&p.done>=0){task.done=p.done;task.total=p.total}
        task.progress=p.label||progress?.(p)||'';
      }
      schedule();
    }
    watch(task);
    w.onerror=e=>done(null,e.message||t('Worker error','計算を開始できません。'));
    w.onmessage=({data})=>{
      try{
        if(data.progress)report(data.progress);
        else if(receive)receive(w,data,report,done);
        else done(data.result,data.error);
      }catch(e){done(null,e.message)}
    };
    try{w.postMessage(input)}catch(e){done(null,e.message)}
  }
  function finish(w,result,error){
    const r=live.get(w);
    if(!r)return;
    live.delete(w);delete r.stop;
    if(!result&&!error&&r.kind==='field'&&elapsed(r)<.15){rows.delete(r.key);update();return}
    if(!result)delete r.present;
    if(result&&r.kind==='field'){r.done=r.total;r.progress=t('Surface generated','等値面を作成しました')}
    r.end=performance.now();r.error=error;
    r.status=error?'failed':!result?'stopped':result.converged===false?'warning':'done';
    if(result){
      if(r.status==='done')r.phase=2;
      r.summary=[Number.isFinite(result.energyHa)?num(result.energyHa,10)+' Ha':'',Number.isFinite(result.energy)?num(result.energy,10)+' Ha':'',result.modes?.length?result.modes.length+' '+t('modes','振動モード'):'',...(Array.isArray(result.warnings)?result.warnings:[])].filter(Boolean).join('\n');
      if(r.present)r.open=()=>r.present(result);
    }
    if(watched===r)watched=null;
    update();
    signal(r);
  }
  function queued(button){
    // A delayed acknowledgement must never close a newer dialog.
    if(!button?.isConnected||!$('#panel').open)return;
    close();actions.taskPanel();
  }
  function watch(r){
    watched=r;switchTool('taskPanel');toolBody.scrollTop=0;
    signal(r);
  }
  // Observers can follow one job across panel changes without owning its
  // controls or gaining access to the structure, input or calculated data.
  function signal({key,id,kind,status,open}){
    document.dispatchEvent(new CustomEvent('aether-task',{detail:{key,id,kind,status,ready:!!open}}));
  }
  // Never open a result over another task, molecule, or unfinished settings.
  for(const type of ['pointerdown','keydown','input','wheel'])document.addEventListener(type,event=>{
    if(watched&&event.target.closest?.('.tdCard')?.dataset.key!==watched.key)watched=null;
  },{capture:true,passive:true});
  const watching=r=>watched===r&&visible()&&!document.querySelector('dialog[open]')&&!$('#menu')?.offsetHeight;
  globalThis.TaskDesk=Object.freeze({panel,queued,field,fieldStep,launch,submit,options,jobs,electronic,begin,cycle,step,finish,busy:()=>live.size>0,count:()=>live.size,has:w=>live.has(w),watch,watching});
  badge();
})();
