'use strict';
(()=>{
  let renderers=[],list=[];
  function end(){
    renderers.forEach(r=>r.dispose());renderers=[];list=[];
  }
  function current(){return [0,1].map(i=>list[+$('#pick'+i).value])}
  function change(){
    const [a,b]=current(),same=Molecule.formula(a.m.atoms)===Molecule.formula(b.m.atoms)&&a.m.charge===b.m.charge;
    const ls=renderers.map(r=>({...r.state}));
    for(const [i,s] of [a,b].entries()){
      const r=renderers[i];r.load(Builder.prepare(s.m),false);
      Object.assign(r.state,{m:ls[0].m||view.m,zoom:ls[0].zoom||1,dx:ls[0].dx||0,dy:ls[0].dy||0,style:view.style,finish:view.finish});
      const info=$('#cmp'+i);
      info.textContent=Molecule.formula(s.m.atoms)+'　'+(s.label||'構造のみ')+(Number.isFinite(s.energy)?'　'+num(s.energy,8)+' Ha':'');
    }
    const fw=Math.max(...renderers.map(r=>r.state.fw)),fh=Math.max(...renderers.map(r=>r.state.fh));
    renderers.forEach(r=>{r.state.fw=fw;r.state.fh=fh;r.update()});
    $('#compNote').textContent=!same?'組成または電荷が異なるため、エネルギー差は表示しません。':
      [a.energy,b.energy].every(Number.isFinite)?'右 − 左　'+num(b.energy-a.energy,9)+' Ha　'+num((b.energy-a.energy)*2625.49964,3)+' kJ/mol'+(a.label!==b.label?'　計算条件が異なります。':''):'両方の計算値があるときにエネルギー差を表示します。';
  }
  // A draw callback copies one pose to both views. Do not schedule a second roundtrip.
  function sync(i){
    const r=renderers[i],other=renderers[1-i];if(!r||!other)return;
    const {m,zoom,dx,dy}=r.state;
    if(m===other.state.m&&zoom===other.state.zoom&&dx===other.state.dx&&dy===other.state.dy)return;
    Object.assign(other.state,{m,dx,dy,zoom});other.update();
  }
  actions.compare=()=>{
    end();
    list=[{m:state.m,energy:state.result?.energy??state.m.source?.energy,label:state.result?.method||state.m.source?.method},...store.history,...(studio.records||[]).map(m=>({m})),...samples().map(m=>({m}))];
    const opts=list.map((s,i)=>opt(i,(i===0?'現在　':i<=store.history.length?'履歴 '+i+'　':'')+s.m.name+'　'+(s.label||Molecule.formula(s.m.atoms)))).join('');
    show('構造と結果の比較','', '<div id="comparePair">'+[0,1].map(i=>'<div><select aria-label="'+(i?'右':'左')+'の分子" id="pick'+i+'">'+opts+'</select><canvas id="pair'+i+'"></canvas><p class="valueBox" id="cmp'+i+'"></p></div>').join('')+'</div><div id="compNote" class="note"></div><p>左右の回転・移動・縮尺が連動します。各分子の表示中心を揃え、入力座標の向きは維持します。</p>'+bar(btn('cmpReset','視点を戻す')+primary('cmpPNG','比較画像を保存')),true);
    const j=list.findIndex((x,i)=>i>0&&(x.m.name!==state.m.name||x.energy!==list[0].energy||x.label!==list[0].label));
    $('#pick1').value=Math.max(1,j);
    renderers=[0,1].map(i=>{const r=Renderer.create($('#pair'+i),null,null,()=>sync(i));r.state.m=view.m;r.state.zoom=1;$('#pick'+i).onchange=change;return r});
    change();
  };
  actions.cmpReset=()=>{Object.assign(renderers[0].state,{m:view.m,zoom:1,dx:0,dy:0});change()};
  actions.cmpPNG=async()=>{
    const elems=current(),out=document.createElement('canvas');out.width=4800;out.height=2000;
    const ctx=out.getContext('2d');ctx.fillStyle='white';ctx.fillRect(0,0,out.width,out.height);
    const states=renderers.map(r=>structuredClone(r.state)),s=states[0],v=s.viewport;
    if(!v)throw Error('描画をお待ちください。');
    const scale=v.scale/Math.max(v.width/1.5,v.height),x=(v.cx-v.width*.5)/v.width,y=(v.cy-v.height*.5)/v.height;
    for(let i=0;i<2;i++){
      const f=await MediaExport.png(states[i],{width:2400,height:1600,frame:{scale,x,y,aspect:1.5}});
      const bitmap=await createImageBitmap(f);ctx.drawImage(bitmap,i*2400,0);bitmap.close();
      const item=elems[i];ctx.fillStyle='#121518';ctx.font='600 78px Segoe UI';ctx.textAlign='center';
      ctx.fillText(item.m.name,1200+i*2400,1735,2250);ctx.font='52px Segoe UI';ctx.fillText((item.label||Molecule.formula(item.m.atoms))+(Number.isFinite(item.energy)?'     '+item.energy.toFixed(8)+' Ha':''),1200+i*2400,1840,2250);
    }
    out.toBlob(blob=>{if(blob)download('Aether-comparison.png',blob);else notify('画像の作成に失敗しました。')});
  };
  panel.addEventListener('close',end);
})();
