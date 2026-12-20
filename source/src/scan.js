'use strict';
(()=>{
  let last=null;
  const labels=(m,pair)=>pair.slice(0,2).map(i=>m.atoms[i].el+(i+1)).join(' – ');
  const title=()=>state.m.name+' · '+level();
  actions.scan=()=>{
    const atoms=state.m.atoms;
    if(atoms.length<2)throw Error('2 原子以上の構造を開いてください。');
    if(custom()||state.method==='lda')throw Error('スキャンには RHF・UHF・MP2・SCS-MP2 を指定してください。');
    const pairs=[...view.bonds];
    if(view.selected.length===2&&!pairs.some(([a,b])=>view.selected.includes(a)&&view.selected.includes(b)))pairs.unshift([...view.selected]);
    if(!pairs.length)pairs.push([0,1]);
    const options=Object.fromEntries(pairs.map((p,i)=>[i,labels(state.m,p)]));
    const span=i=>'<div class="split">'+select('距離 '+(i+1),'pair'+i,options)+
      field('点数','steps'+i,5,'number','min="2" max="21"')+
      field('始点（Å）','lo'+i,0,'number','step="0.01"')+field('終点（Å）','hi'+i,0,'number','step="0.01"')+'</div>';
    show('距離スキャン・拘束付き最適化','',named()+
      '<div class="split">'+select('操作','scanMode',{one:'距離を 1 つ変える',...(pairs.length>1?{two:'2 つの距離で曲面を描く'}:{}),fixed:'選択原子を固定して最適化'})+
      select('各点の計算','scanTask',{sp:'一点計算',relax:'拘束付き最適化'})+'</div><div id="span0">'+span(0)+'</div><div hidden id="span1">'+span(1)+'</div>'+
      '<div id="scanStatus" class="note"></div>'+bar((last?btn('scanLast','前回の結果'):btn('configure','計算条件'))+primary('scanGo','実行')),true);
    function update(){
      const mode=$('#scanMode').value;
      $('#span0').hidden=mode==='fixed';$('#span1').hidden=mode!=='two';
      $('#scanTask').disabled=mode==='fixed';if(mode==='fixed')$('#scanTask').value='relax';
      $('#scanStatus').textContent=level()+'　'+(mode==='fixed'?'固定する原子　'+(view.selected.map(i=>atoms[i].el+(i+1)).join('、')||'編集中に選択してください。'):($('#steps0').valueAsNumber*(mode==='two'?$('#steps1').valueAsNumber:1))+' 点。各点を同じ入力構造から計算します。');
    }
    for(let i=0;i<2;i++){
      const input=$('#pair'+i);
      input.value=i===1?Math.min(1,pairs.length-1):Math.max(0,pairs.findIndex(([a,b])=>view.selected.length===2&&view.selected.includes(a)&&view.selected.includes(b)));
      input.onchange=()=>{
        const [a,b]=pairs[+input.value],d=Molecule.distance(atoms[a],atoms[b]);
        $('#lo'+i).value=(d*.85).toFixed(3);$('#hi'+i).value=(d*1.15).toFixed(3);update();
      };input.onchange();
      $('#steps'+i).oninput=update;
    }
    $('#scanMode').onchange=update;
    restoreConditions('scan');
    actions.scanGo=()=>{
      const mode=$('#scanMode').value,relax=$('#scanTask').value==='relax';
      const axes=[];
      for(let i=0;i<(mode==='fixed'?0:mode==='two'?2:1);i++){
        const lo=$('#lo'+i).valueAsNumber,hi=$('#hi'+i).valueAsNumber,n=$('#steps'+i).valueAsNumber;
        if(!(lo>=.15&&hi>lo&&hi<=100&&Number.isInteger(n)&&n>=2&&n<=21))throw Error('距離は 0.15〜100 Å の昇順、点数は 2〜21 です。');
        const pair=pairs[+$('#pair'+i).value];
        if(i&&pair===axes[0].pair)throw Error('別の結合を選択してください。');
        axes.push({pair,label:labels(state.m,pair),values:Array.from({length:n},(_,k)=>lo+k*(hi-lo)/(n-1))});
      }
      const fixed=mode==='fixed'?[...view.selected]:[];
      if(mode==='fixed'&&(!fixed.length||fixed.length===atoms.length))throw Error('固定する原子を一部選んでください。');
      const options={charge:state.m.charge,multiplicity:state.m.multiplicity||1,basisSet:state.m.basisSet||'sto-3g',method:state.method,frozenCore:!!state.m.frozenCore};
      const points=[],nx=axes[0]?.values.length||1,ny=axes[1]?.values.length||1;
      const input=Builder.prepare(state.m);delete input.source;
      for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
        const m=structuredClone(input);
        const distances=axes.map(({pair,values},k)=>({i:pair[0],j:pair[1],value:values[k?j:i]}));
        if(!relax){
          for(const d of distances)Builder.adjust(m,[d.i,d.j],d.value);
          if(distances.some(d=>Math.abs(Molecule.distance(m.atoms[d.i],m.atoms[d.j])-d.value)>1e-6))throw Error('2 つの距離を同時に設定できません。拘束付き最適化を選んでください。');
        }
        points.push({atoms:m.atoms,distances});
      }
      const data={title:title(),options,axes,fixed,relax,nx,ny,points,m:input};
      const at=i=>({scan:{...options,atoms:points[i].atoms,task:'opt',distances:points[i].distances,fixed,relax}});
      let k=0;
      TaskDesk.launch({title:RunInsights.text('Distance scan','距離スキャン'),level:level(),input:at(0),configure:actions.scan,
        curve:{title:RunInsights.text('Scan energy','各点のエネルギー'),x:RunInsights.text('Point','点'),y:'Ha',value:p=>[p.done,p.energy]},
        receive(w,r,report,done){
          const point=points[k++];
          if(r.error)point.error=r.error;
          else if(r.result.converged===false)point.error='最適化未収束';
          else{point.energy=r.result.energy;point.atoms=r.result.atoms||point.atoms}
          report({energy:point.energy,done:k,total:points.length,label:k+' / '+points.length+' · '+(point.error||num(point.energy,9)+' Ha')});
          if(k<points.length)w.postMessage(at(k));
          else{
            const errors=points.filter(p=>p.error).length;
            if(errors){data.converged=false;data.warnings=[errors+' / '+points.length+' '+RunInsights.text('points excluded','点を除外')]}
            done(data);
          }
        },
        present:result=>{last=result;present(result)}});

    };
  };
  function present(r){
    const {nx,ny,axes,points}=r,valid=points.filter(t=>Number.isFinite(t.energy)),min=Math.min(...valid.map(t=>t.energy)),max=Math.max(...valid.map(t=>t.energy));
    const best=points.findIndex(t=>t.energy===min),axis=axes.map(t=>t.label).join(' × ');
    const values=t=>t.distances.map(d=>d.value.toFixed(4)).join(' / ');
    show('スキャン結果','', '<p>'+esc(r.title)+'　'+(r.relax?'拘束付き最適化':'一点計算')+'</p>'+
      (valid.length&&nx>1?'<canvas id="scanChart" width="1240" height="750" style="width:100%"></canvas>'+(ny>1?'<input type="range" id="scanAngle" aria-label="曲面の回転" value="32" min="-180" max="180">':''):'')+
      '<div class="note">'+(best>=0?'最小値　'+num(min,9)+' Ha　'+values(points[best])+(axes.length?' Å':''):'収束した点がありません。')+'</div>'+
      '<div class="tableWrap"><table><thead><tr><th>番号</th><th>'+esc(axis||'固定原子')+'</th><th>エネルギー（Ha）</th></tr></thead><tbody>'+
      points.map((t,i)=>'<tr><td>'+(i+1)+'</td><td>'+esc(values(t)||r.fixed.map(j=>j+1).join(', '))+'</td><td>'+(t.error?esc(t.error):btn('scanPoint',num(t.energy,9),'','link','data-id="'+i+'"'))+'</td></tr>').join('')+'</tbody></table></div>'+
      bar(btn('scan','設定へ')+(valid.length&&nx>1?btn('scanSVG','PES · SVG')+btn('scanImage','PES · PNG')+(ny>1?btn('scanSurface','3D · PNG'):''):'')+primary('scanCSV','CSV を保存')),true);
    if($('#scanChart'))Object.assign($('#scanChart').dataset,{
      valid:valid.length,count:points.length,minimum:values(points[best]),minimumHa:min,boundary:best===0||best===points.length-1
    });
    function plot(){
      const c=$('#scanChart');if(!c)return;
      const ctx=c.getContext('2d'),angle=(+$('#scanAngle')?.value||0)*Math.PI/180,s=Math.sin(angle),co=Math.cos(angle);
      const z=k=>(points[k].energy-min)/Math.max(1e-12,max-min);
      ctx.fillStyle='#fff';ctx.fillRect(0,0,1240,750);
      ctx.font='26px Segoe UI';ctx.fillStyle='#17244b';ctx.textAlign='center';
      ctx.fillText(axis+'  (Å)      ΔE = 0 … '+((max-min)*2625.5).toFixed(2)+' kJ/mol',620,48);
      if(ny===1){
        for(let j=0;j<=4;j++){
          ctx.fillStyle='#e4ebf3';ctx.fillRect(154,630-j*125,1010,2);
          ctx.fillStyle='#364464';ctx.fillText((j*(max-min)*2625.5/4).toFixed(2),78,640-j*125);
        }
        let prev;
        for(let i=0;i<nx;i++){
          const x=154+i*1010/(nx-1),y=630-500*z(i);
          if(i%Math.ceil(nx/9)===0)ctx.fillText(axes[0].values[i].toFixed(3),x,690);
          if(!Number.isFinite(y)){prev=null;continue}
          ctx.strokeStyle='#3464d9';ctx.lineWidth=4;
          if(prev){ctx.beginPath();ctx.moveTo(...prev);ctx.lineTo(x,y);ctx.stroke()}
          ctx.beginPath();ctx.arc(x,y,9,0,Math.PI*2);ctx.fillStyle='#3464d9';ctx.fill();prev=[x,y];
        }
      }else{
        function project(i,j,z){
          const x=i/(nx-1)-.5,y=j/(ny-1)-.5,b=x*s+y*co;
          return [620+660*(x*co-y*s),510+230*b-260*z,b];
        }
        const faces=[];
        for(let j=0;j<ny-1;j++)for(let i=0;i<nx-1;i++){
          const ix=i+j*nx,vs=[z(ix),z(ix+1),z(ix+nx+1),z(ix+nx)];
          if(!vs.every(Number.isFinite))continue;
          const v=[project(i,j,vs[0]),project(i+1,j,vs[1]),project(i+1,j+1,vs[2]),project(i,j+1,vs[3])];
          faces.push({v,d:v.reduce((s,p)=>s+p[2],0),h:vs.reduce((s,x)=>s+x,0)/4});
        }
        for(const {v,h} of faces.sort((a,b)=>a.d-b.d)){
          ctx.fillStyle='hsl('+(222-205*h)+' 70% 54%)';ctx.beginPath();
          v.forEach(([x,y],i)=>{if(i)ctx.lineTo(x,y);else ctx.moveTo(x,y)});ctx.closePath();ctx.fill();ctx.strokeStyle='#13234588';ctx.stroke();
        }
        ctx.fillStyle='#17244b';ctx.font='21px Segoe UI';
        [[0,0],[nx-1,0],[0,ny-1],[nx-1,ny-1]].forEach(([i,j])=>{const [x,y]=project(i,j,0);ctx.fillText(axes[0].values[i].toFixed(2)+', '+axes[1].values[j].toFixed(2),x,y+40)});
      }
    }
    if($('#scanAngle'))$('#scanAngle').oninput=plot;plot();
  }
  actions.scanLast=()=>present(last);
  actions.scanPoint=el=>{const r=last,p=r.points[+el.dataset.id];close();openMolecule({...r.m,...r.options,atoms:p.atoms,name:r.m.name+' · '+(+el.dataset.id+1)},{method:r.options.method,run:true})};
  actions.scanSVG=()=>download('Aether-scan.svg',AetherPlot.pes(last),'image/svg+xml');
  actions.scanImage=()=>AetherPlot.downloadPNG(AetherPlot.pes(last),'Aether-scan.png').catch(e=>notify(e.message));
  actions.scanSurface=()=>$('#scanChart').toBlob(blob=>download('Aether-scan.png',blob));
  actions.scanCSV=()=>download('Aether-scan.csv',['point,r1_A,r2_A,energy_Ha,converged',...last.points.map((p,i)=>[i+1,p.distances[0]?.value,p.distances[1]?.value,p.energy,!p.error].join(','))].join('\r\n'),'text/csv');
})();
