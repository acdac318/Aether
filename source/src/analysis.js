'use strict';
(()=>{
  const titles={density:'電子密度',esp:'静電ポテンシャル',spin:'スピン密度',cube:'Cube',orbital:'分子軌道'};
  function display(kind,iso){
    const r=state.result;
    const site=kind==='cube'?studio.cube?.quantumSite:null;
    const nuclear=Number.isInteger(site)&&site>=0&&site<state.m.atoms.length;
    const ref=kind==='cube'&&ReferenceFields.current();
    const title=ref?ref.title():nuclear?'ρ · '+(studio.cube.isotope==='D'?'D':'H')+' #'+(site+1)+' (bohr⁻³)':titles[kind];
    if(kind==='cube'?!studio.cube:!r?.basis)throw Error('電子状態を計算するか、対応するファイルを開いてください。');
    if(!Number.isFinite(iso)||iso<=0)throw Error('正の等値を入力してください。');
    if(kind==='cube'){
      if(iso<studio.cube.minIso)throw Error('Minimum |ψ| = '+studio.cube.minIso+' a.u. · Zenodo → '+ref.source);
      studio.cubeIso=iso;
    }
    stopGrid();view.mode='orbital';if(view.surface)view.surface.density=kind==='density';view.vector=null;studio.field=kind;studio.grid=null;
    $('#overlay').innerHTML='<div class="popover"><b>'+title+'</b><div class="row"><span id="fieldStatus">描画中…</span><input id="fieldIso" style="width:95px" type="number" min="0.000001" step="any" value="'+iso+'"></div>'+row(btn('slice','断面','','chip')+btn('cube','Cube 保存','','chip'))+'</div>';
    const control=$('#fieldIso');
    if(ref){control.min=studio.cube.minIso;control.step=.0001;control.setAttribute('aria-label','|ψ| (a.u.)')}
    control.onchange=e=>{
      const x=e.target.valueAsNumber;
      if(x>0&&(!ref||x>=studio.cube.minIso))display(kind,x);
      else {e.target.value=iso;if(ref)notify('Minimum |ψ| = '+studio.cube.minIso+' a.u. · Zenodo → '+ref.source)}
    };
    scene.update();refresh();
    // Density and ESP have identical scalar grids. Key the numerical inputs,
    // including the actual coefficients, so edited imports cannot reuse a stale surface.
    const options={kind:kind==='esp'?'density':kind,quality:view.surface?.quality,atoms:state.m.atoms,center:view.center,
      basis:r?.basis,orbitals:r?.orbitals?.filter(o=>o.occupation)};
    const key=kind==='cube'?null:JSON.stringify(options),entry=key&&orbitalSamples.get(key),slot=kind+':'+iso;
    const present=(item,mesh)=>{
      if(key)rememberOrbital(key,item,slot,mesh);
      view.mesh=mesh;studio.grid=item.grid;
      if(ref)view.mesh.surfaceStyle=studio.cube.style;
      if(nuclear&&view.mesh)view.mesh.quantumSite=site;
      $('#fieldStatus').textContent=kind==='esp'?'ρ (a.u.)':'等値 (a.u.)';scene.update();globalThis.Workbench?.sync();
    };
    const cached=entry?.surfaces.get(slot);
    if(cached?.points.byteLength&&entry.grid.field.byteLength){present(entry,cached);return}
    const cube=kind==='cube'?studio.cube:entry?.grid.field.byteLength?entry.grid:undefined;
    const [nx,ny,nz]=cube?.counts||Fields.layout(options).counts;
    const load=nx*ny*nz*(options.basis?.length||0);
    const capacity=Math.max(1,(navigator.hardwareConcurrency||2)-1);
    const count=kind==='cube'||state.job||load<3000000||nz<18||cube&&kind!=='esp'?1:
      Math.min(4,capacity,Math.floor((nz-3)/8),Math.ceil(load/5000000));
    const workers=[],parts=new Array(count);
    let remaining=count;
    const task=state.grid={terminate:()=>workers.forEach(w=>w.terminate())};
    globalThis.TaskDesk?.field(task,title,iso,count,kind);
    function failed(msg){if(task!==state.grid)return;stopGrid(null,msg);$('#fieldStatus').textContent='等値を変更';notify(msg)}
    try{
      for(let i=0;i<count;i++){
        const w=new Worker(workerURL);
        workers.push(w);
        w.onerror=()=>failed('格子データの作成に失敗しました。');
        w.onmessage=({data})=>{
          if(task!==state.grid)return;
          if(data.error)return failed(data.error);
          parts[i]=data;
          --remaining;
          globalThis.TaskDesk?.fieldStep(task,count-remaining);
          if(remaining)return;
          try{
            const {grid,mesh}=count===1?data:Fields.join(parts,cube);
            stopGrid({});present(entry?.grid.field.byteLength?entry:{grid,surfaces:new Map()},mesh);
          }catch(e){failed(e.message)}
        };
        const job={...options,kind,iso,cube};
        if(count>1){
          const start=Math.floor(i*(nz-3)/count),end=Math.floor((i+1)*(nz-3)/count);
          job.slab={start,end};
          if(cube)job.cube={...cube,slab:job.slab,counts:[nx,ny,end-start+3],field:cube.field.slice(start*nx*ny,(end+3)*nx*ny)};
        }
        w.postMessage({grid:job},count>1&&cube?[job.cube.field.buffer]:[]);
      }
    }catch(e){failed(e.message)}
  }
  globalThis.displayField=display;
  actions.fieldView=()=>{
    const r=state.result,items=[];
    if(r?.basis){
      if(r.format==='wave')items.push(choice('waveData','','FCHK / Molden · MO',r.orbitals.length+' MO · '+(r.excitations?.length||0)+' transitions'));
      items.push(choice('surfaceView','','電子密度','占有軌道の密度の和','data-id="density"'),
        choice('surfaceView','','静電ポテンシャル','電子密度面に電位を表示　負は赤、正は青','data-id="esp"'));
      if(r.orbitals.some(o=>o.spin==='beta'))items.push(choice('surfaceView','','スピン密度','α − β の密度差','data-id="spin"'));
    }
    if(r?.dipole&&r.dipoleDebye>1e-7)items.push(choice('dipoleView','','双極子ベクトル',num(r.dipoleDebye,3)+' D　負側から正側への向き'));
    if(studio.cube)items.push(choice('surfaceView','','読み込んだ Cube','等値面を再表示','data-id="cube"'));
    if(studio.grid)items.unshift(choice('slice','','断面の等高線','XY・XZ・YZ 断面を移動'),choice('cube','','Cube を保存',studio.field==='esp'?'表示に使った電子密度':'表示した 3D 格子'));
    show('密度・電位・断面','',named()+'<div class="list">'+(items.join('')||choice('configure','','電子状態を計算','内蔵の計算手法を選択'))+
      choice('import','','格子・軌道を開く','Cube・Molden・FCHK')+'</div><p>MP2 系は RHF 参照軌道を使用します。等値面の「断面」から格子上の等高線を確認できます。</p>');
  };
  actions.dipoleView=()=>{close();setMode('structure');view.vector=[...state.result.dipole];scene.update()};
  globalThis.showStudySurface=display;
  actions.surfaceView=el=>{close();const k=el.dataset.id;display(k,k==='spin'?.002:k==='cube'?studio.cubeIso:.01)};
  actions.cube=()=>{
    const g=studio.grid;if(!g)throw Error('先に等値面を表示してください。');
    download(state.m.name+'-'+g.kind+'.cube',Fields.write(g));
  };
  actions.slice=()=>{
    const g=studio.grid;
    if(!g)throw Error('等値面の描画をお待ちください。');
    show('格子の断面','',named()+select('断面','plane',{xy:'XY',xz:'XZ',yz:'YZ'})+'<div class="row"><label id="sliceValue"></label><input id="cut" type="range" min="0" aria-label="断面位置"></div><canvas width="1200" height="860" id="map" style="width:100%;border-radius:12px"></canvas><p id="rangeDesc"></p>'+bar(btn('cube','Cube 保存')+primary('mapPng','断面を PNG に保存')),true);
    const draw=(reset=false)=>{
      const [a,b,c]=({xy:[0,1,2],xz:[0,2,1],yz:[1,2,0]})[$('#plane').value];
      const slider=$('#cut'),[nx,ny]=g.counts;
      slider.max=g.counts[c]-1;if(reset)slider.value=Math.round(+slider.max/2);
      const k=+slider.value,at=g.origin[c]+k*g.delta[c],axis='XYZ';
      $('#sliceValue').textContent=axis[c]+' = '+at.toFixed(4)+' Å';
      const w=g.counts[a],h=g.counts[b],strides=[1,nx,nx*ny],sample=(x,y)=>g.field[x*strides[a]+y*strides[b]+k*strides[c]];
      const cvs=$('#map'),ctx=cvs.getContext('2d');ctx.fillStyle='#fff';ctx.fillRect(0,0,cvs.width,cvs.height);
      const scale=Math.min(1050/((w-1)*g.delta[a]),690/((h-1)*g.delta[b])),dx=g.delta[a]*scale,dy=g.delta[b]*scale;
      const x0=(1200-(w-1)*dx)/2,y0=425+(h-1)*dy/2;
      let max=1e-12;
      for(let j=0;j<h;j++)for(let i=0;i<w;i++)max=Math.max(max,Math.abs(sample(i,j)));
      const lim=Math.min(g.kind==='density'?.1:max,max);
      const tint=(v,f)=>v>=0?'rgb('+(242-201*f)+','+(248-140*f)+',251)':'rgb(251,'+(244-184*f)+','+(242-166*f)+')';
      for(let j=0;j<h-1;j++)for(let i=0;i<w-1;i++){
        const vals=[sample(i,j),sample(i+1,j),sample(i+1,j+1),sample(i,j+1)],v=vals.reduce((s,x)=>s+x,0)/4;
        const x=x0+dx*i,y=y0-dy*j;
        ctx.fillStyle=tint(v,Math.sqrt(Math.min(1,Math.abs(v)/lim)));ctx.fillRect(x,y-dy,dx+.5,dy+.5);
      }
      for(const level of [-.8,-.4,-.2,-.1,-.05,-.02,.02,.05,.1,.2,.4,.8]){
        const iso=lim*level;ctx.strokeStyle=level>0?'#163f84':'#941f33';ctx.lineWidth=1.75;ctx.beginPath();
        for(let j=0;j<h-1;j++)for(let i=0;i<w-1;i++){
          const values=[sample(i,j),sample(i+1,j),sample(i+1,j+1),sample(i,j+1)];
          const X=[0,1,1,0],Y=[0,0,1,1],hits=[];
          for(let q=0;q<4;q++){
            const r=(q+1)%4;if((values[q]<iso)===(values[r]<iso))continue;
            const t=(iso-values[q])/(values[r]-values[q]);
            hits.push([x0+(i+X[q]+t*(X[r]-X[q]))*dx,y0-(j+Y[q]+t*(Y[r]-Y[q]))*dy]);
          }
          if(hits.length===4&&(values.reduce((s,x)=>s+x,0)/4<iso)===(values[1]<iso))hits.push(hits.shift());
          for(let t=0;t+1<hits.length;t+=2){ctx.moveTo(...hits[t]);ctx.lineTo(...hits[t+1])}
        }
        ctx.stroke();
      }
      ctx.fillStyle='#25344d';ctx.font='26px Segoe UI';ctx.textAlign='center';
      ctx.fillText(titles[g.kind]+'     '+$('#sliceValue').textContent+'     max |f| = '+max.toPrecision(4)+' a.u.',600,49);
      ctx.fillText(axis[a]+'  →    '+g.origin[a].toFixed(2)+' … '+(g.origin[a]+(w-1)*g.delta[a]).toFixed(2)+' Å',600,823);
      ctx.save();ctx.translate(44,430);ctx.rotate(-Math.PI/2);ctx.fillText(axis[b]+'  →    '+g.origin[b].toFixed(2)+' … '+(g.origin[b]+(h-1)*g.delta[b]).toFixed(2)+' Å',0,0);ctx.restore();
      $('#rangeDesc').textContent='青は正、赤は負。等高線は ± '+lim.toPrecision(4)+' × {0.02, 0.05, 0.1, 0.2, 0.4, 0.8} a.u.';
    };
    $('#cut').oninput=()=>draw();$('#plane').onchange=()=>draw(true);draw(true);
  };
  actions.mapPng=()=>$('#map').toBlob(blob=>download(state.m.name+'-slice.png',blob));
  actions.molden=()=>download(state.m.name+'.molden',Wave.molden(state.m,state.result));
  actions.waveData=()=>{
    const r=state.result,t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
    const q=r.excitations||[];
    const lines=['state,spin,excitation_eV,wavelength_nm,oscillator_strength,mu_x_au,mu_y_au,mu_z_au',
      ...q.map(s=>[s.state,s.spin,s.energyEV,s.wavelengthNM,s.oscillatorStrength,...s.transitionDipole].join(','))];
    const occupations=['MO,spin,energy_Ha,occupation',...r.orbitals.map((o,i)=>[i+1,o.spin||'',o.energy,o.occupation].join(','))];
    show('FCHK / Molden','',named()+
      '<p>'+t('Occupation source','占有数の出典')+' · '+esc(r.occupationSource||'Molden Occup')+'</p>'+
      '<div class="mono" style="white-space:pre;overflow:auto;max-height:230px">'+esc(occupations.join('\n'))+'</div>'+
      btn('waveOccCSV','MO · CSV')+
      (q.length?'<h3>ETran · '+t('Length gauge','長さゲージ')+'</h3><div class="mono" style="white-space:pre;overflow:auto;max-height:230px">'+esc(lines.join('\n'))+'</div>'+btn('waveExcCSV','ETran · CSV')+btn('waveExcSVG','SVG')+btn('waveExcPNG','PNG'):'')+
      (r.etran?btn('waveEtran','ETran · JSON'):'')+'<p>'+esc(r.warnings.join(' '))+'</p>',true);
    actions.waveOccCSV=()=>download(state.m.name+'-occupations.csv',occupations.join('\r\n'),'text/csv');
    const transitionChart=()=>AetherPlot.svg({xLabel:'Excitation energy (eV)',yLabel:'Oscillator strength',series:[{type:'sticks',
      x:q.map(d=>d.energyEV),y:q.map(d=>d.oscillatorStrength)}]});
    actions.waveExcSVG=()=>download(state.m.name+'-transitions.svg',transitionChart(),'image/svg+xml');
    actions.waveExcPNG=()=>AetherPlot.downloadPNG(transitionChart(),state.m.name+'-transitions.png').catch(e=>notify(e.message));
    actions.waveExcCSV=()=>download(state.m.name+'-transitions.csv',lines.join('\r\n'),'text/csv');
    actions.waveEtran=()=>download(state.m.name+'-etran.json',JSON.stringify(r.etran),'application/json');
  };
  actions.structureFile=el=>{const f=el.dataset.id;download(state.m.name+'.'+f,Structures.write(state.m,f))};
  actions.recordFile=el=>{const m=studio.records[+el.dataset.i];close();openMolecule(m,{run:false,method:m.multiplicity>1?'uhf':'rhf'});if(m.warnings?.length)notify(m.warnings.join(' '))};
  globalThis.openCube=(cube,name,{angle,iso}={})=>{
    if(!iso){
      let max=0;for(const v of cube.field)max=Math.max(max,Math.abs(v));
      iso=Math.max(1e-10,Math.min(.02,max*.15));
    }
    openMolecule({name,charge:0,atoms:cube.atoms,...(angle?{angle}:{})},{run:false});
    studio.cube=cube;close();display('cube',iso);
  };
  globalThis.importScience=(text,file)=>{
    if(/\.(?:cube|cub)$/i.test(file)){
      openCube(Fields.read(text),cleanTitle(file.replace(/\.[^.]+$/,'')));return true;
    }
    if(/\.(?:molden(?:\.input)?|fch[k]?)$/i.test(file)||/^\s*\[Molden Format\]/i.test(text)){
      const {m,result,warnings}=Wave.read(text,file);
      close();openMolecule(m,{result,run:false,record:false});
      if(result?.basis&&result.orbitals?.length)setMode('orbital');
      if(warnings?.length)notify(warnings.join(' '));return true;
    }
    if(/\.(?:mol|mol2|rxn|sdf|pdb|cif|zmat)$/i.test(file)){
      studio.records=Structures.read(text,file);
      if(studio.records.length===1)actions.recordFile({dataset:{i:0}});
      else show('構造を選ぶ','','<div class="list">'+studio.records.map((m,i)=>choice('recordFile','',esc((m.reactionRole?m.reactionRole+' · ':'')+m.name),Molecule.formula(m.atoms),'data-i="'+i+'"')).join('')+'</div>'+
        (studio.records.every(m=>m.reactionRole)?btn('saveRxn','RXN · V2000'):''));
      actions.saveRxn=()=>download('reaction.rxn',Structures.write(studio.records,'rxn'));
      return true;
    }
    return false;
  };
})();
