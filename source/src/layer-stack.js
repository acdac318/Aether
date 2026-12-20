// A captured layer owns the mesh already sampled from the active structure.
// Keep the buffers out of localStorage. Never reuse them after an edit.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const control=(key,label,i)=>'<button type="button" class="btn" data-stack="'+key+'" data-n="'+i+'">'+label+'</button>';
  const hex=s=>typeof s==='string'&&/^#[a-f0-9]{6}$/i.test(s);
  const clear=()=>{view.layers=[];view.layerStructure=true;view.layerEnabled=false;view.annotations=[]};
  const saveLayer=(mesh,name,settings={})=>{
    if(!mesh?.points?.length)throw Error(t('Display an isosurface first.','先に等値面を表示してください。'));
    const rows=view.layers??=[];
    if(rows.length>=12||rows.reduce((sum,x)=>sum+x.mesh.points.byteLength,mesh.points.byteLength)>64000000)throw Error('Layer memory limit · 64 MB');
    rows.push({name,mesh,visible:true,settings:{...settings,skin:'surface',opacity:.62,positive:settings.density?'#ba2383':'#008337',negative:'#ba241d'}});
    view.layerEnabled=true;
    setMode('structure');scene.update();
  };
  const spec=()=>({visible:!!view.layerEnabled,structure:view.layerStructure!==false,notes:view.annotations||[],layers:(view.layers||[]).map(({mesh,...s})=>s)});
  function pack(){
    const v=spec();
    if(!v.layers.length&&!v.notes.length)return;
    v.layers=v.layers.map((l,i)=>{
      const mesh=view.layers[i].mesh;
      const array=a=>{if(!a)return;const b=new Uint8Array(new Float32Array(a).buffer);let s='';for(let j=0;j<b.length;j+=8192)s+=String.fromCharCode(...b.subarray(j,j+8192));return btoa(s)};
      return {...l,mesh:{points:array(mesh.points),potential:array(mesh.potential),offset:mesh.offset,step:mesh.step,delta:mesh.delta}};
    });
    return v;
  }
  function restore(x){
    clear();if(!x)return;
    const check=b=>{if(!b)throw Error('Malformed layer data')};
    check(Array.isArray(x.layers)&&x.layers.length<=12&&Array.isArray(x.notes)&&x.notes.length<=64);
    const array=s=>{check(typeof s==='string');const v=new Float32Array(Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer);check(v.every(n=>Number.isFinite(n)&&Math.abs(n)<1e7));return v};
    const vec=a=>Array.isArray(a)&&a.length===3&&a.every(n=>Number.isFinite(n)&&Math.abs(n)<1e6);
    const layers=x.layers.map(({name,visible,settings:o,mesh:g})=>{
      check(typeof name==='string'&&name.length<=128&&hex(o.positive)&&hex(o.negative)&&Number.isFinite(o.opacity)&&o.opacity>=0&&o.opacity<=1);
      const points=array(g.points),potential=g.potential?array(g.potential):[];
      check(points.length%7===0&&(!potential.length||potential.length===points.length/7)&&vec(g.offset)&&vec(g.delta)&&g.delta.every(n=>n>0));
      return {name,visible:!!visible,settings:{density:!!o.density,positive:o.positive,negative:o.negative,opacity:o.opacity,skin:'surface'},
        mesh:{points,potential,delta:g.delta,offset:g.offset}};
    });
    view.annotations=x.notes.map(({x,y,text,color})=>{check(typeof text==='string'&&text.length<=140&&hex(color)&&[x,y].every(v=>Number.isFinite(v)&&v>=0&&v<=1));return {x,y,text,color}});
    view.layers=layers;view.layerStructure=x.structure!==false;view.layerEnabled=x.visible===true;
  }
  function shell(rows,el,k,column){
    const atom=state.m.atoms.find((a,i)=>a.el===el&&view.selected.includes(i))||state.m.atoms.find(a=>a.el===el);
    const shell=rows[el]?.[k];
    if(!atom||!shell||!Number.isInteger(column)||column<1||column>=shell[1].length)throw Error('Check element, shell and contraction');
    const [l,...items]=shell;
    const a=items.filter(row=>row[column]!==0);
    const radius=Math.sqrt((4+l)/Math.min(...a.map(row=>row[0])))*.529177210903;
    const n=83,step=2*radius/(n-1),field=new Float32Array(n**3);
    const origin=['x','y','z'].map(axis=>atom[axis]-radius);
    // Primitive normalization varies with exponent as alpha^(l/2+3/4). A common
    // angular factor cancels in a relative isovalue. Use the real m=0 component.
    const prim=a.map(row=>[row[0],row[column]*row[0]**(.5*l+.75)]);
    let peak=0,i=0;
    for(let z=0;z<n;z++)for(let y=0;y<n;y++)for(let x=0;x<n;x++){
      const zz=z*step-radius,r=Math.hypot(x*step-radius,y*step-radius,zz),u=r?zz/r:0,b=r/.529177210903;
      let p=1,q=u;
      for(let j=2;j<=l;j++){const next=((2*j-1)*u*q-(j-1)*p)/j;p=q;q=next}
      let sum=0;for(const [ex,c] of prim)sum+=c*Math.exp(-ex*b*b);
      const v=sum*b**l*(l?q:1);
      field[i++]=v;peak=Math.max(peak,Math.abs(v));
    }
    if(!Number.isFinite(peak)||!peak)throw Error('No finite shell amplitude');
    for(let k=0;k<field.length;k++)field[k]/=peak;
    const grid={counts:[n,n,n],origin,delta:[step,step,step],field};
    saveLayer(Fields.isoSurface(grid,view.center,.15),el+' · '+'SPDFGHI'[l]+' · m=0 · 15%');
    close();notify(t('Relative amplitude · m = 0 · 15% of peak','相対振幅 · m = 0 · 最大値の15%'));
  }
  actions.layerStack=()=>{
    const layers=view.layers||[],notes=view.annotations||[];
    const color=(key,c,i)=>'<input aria-label="'+key+'" type="color" data-stack="'+key+'" data-n="'+i+'" value="'+c+'" style="width:42px">';
    const button=(key,s,i)=>control(key,esc(s),i);
    show(t('Layers','レイヤー'),'',bar(button('toggle',view.layerEnabled?t('Hide stack','非表示'):t('Show stack','表示'))+button('capture',t('Add visible surface','表示中の等値面を追加'))+button('structure',(view.layerStructure===false?'○ ':'● ')+t('Structure','分子')))+
      '<p>'+t('Display a surface, add it, then repeat for another orbital or property. Saved surfaces are cleared when the structure changes.','等値面を表示して追加し、次の軌道や物性で繰り返します。構造を変更すると保存した面は解除されます。')+'</p>'+
      layers.map((row,i)=>bar(button('visible',(row.visible?'● ':'○ ')+row.name,i)+color('positive',row.settings.positive,i)+color('negative',row.settings.negative,i)+
        '<input type="range" aria-label="Opacity" data-stack="opacity" data-n="'+i+'" style="width:100px" min="0" max="1" step=".01" value="'+row.settings.opacity+'">'+button('up','↑',i)+button('down','↓',i)+button('remove','×',i))).join('')+
      '<details class="labFold"><summary>'+t('Annotations','注釈')+'</summary>'+field(t('Label','注釈'),'layerCaption','','text','maxlength="140"')+
      bar(field('X (%)','layerX',50,'number')+field('Y (%)','layerY',15,'number')+button('addNote','＋'))+
      notes.map((r,i)=>bar(esc(r.text)+button('removeNote','×',i))).join('')+'</details>',true);
    const refresh=()=>{scene.update();actions.layerStack()};
    for(const e of $$('[data-stack]')){
      const i=+e.dataset.n,k=e.dataset.stack;
      if(e.tagName==='INPUT')e.oninput=()=>{layers[i].settings[k]=k==='opacity'?e.valueAsNumber:e.value;scene.update()};
      else e.onclick=()=>{try{
        if(k==='toggle')view.layerEnabled=!view.layerEnabled;
        if(k==='structure'){view.layerStructure=view.layerStructure===false;view.layerEnabled=true}
        if(k==='capture')saveLayer(view.mesh,studio.field||'MO '+(state.mo+1),view.surface);
        if(k==='visible')layers[i].visible=!layers[i].visible;
        if(k==='up'&&i>0)layers.splice(i-1,0,...layers.splice(i,1));
        if(k==='down'&&i<layers.length-1)layers.splice(i+1,0,...layers.splice(i,1));
        if(k==='remove')layers.splice(i,1);
        if(k==='removeNote')notes.splice(i,1);
        if(k==='addNote'){
          const x=$('#layerX').valueAsNumber/100,y=$('#layerY').valueAsNumber/100,text=$('#layerCaption').value.trim();
          if(notes.length>=64||!text||![x,y].every(v=>v>=0&&v<=1))throw Error('Enter a label and position (0–100%)');
          notes.push({x,y,text,color:'#17283b'});view.annotations=notes;view.layerEnabled=true;
        }
        refresh();
      }catch(err){notify(err.message)}}
    }
  };
  globalThis.LayerStack={clear,pack,restore,shell};
})();
