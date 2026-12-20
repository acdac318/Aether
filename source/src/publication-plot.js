;(()=>{
'use strict';
// Export is regenerated from numerical data. No scene, DOM snapshots, cursors or selections.
const palette=['#143f80','#b63443','#00796a','#7650a1','#b06409','#406275'];
const esc=v=>String(v??'').replace(/[\u0000-\u0008\u000b\u000c\u000e-\u001f]/g,'').replace(/[<>&"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&apos;'})[c]);
const n=x=>Math.round(x*100)/100;
const finite=Number.isFinite;
const colour=(v,i)=>/^#(?:[0-9a-f]{3}|[0-9a-f]{6})$/i.test(v)?v:palette[i%palette.length];
const length=s=>Array.from(String(s)).reduce((l,c)=>l+(/[^\x00-\xff]/.test(c)?1.02:/[il.,' ]/.test(c)?.33:.64),0);
function ticks(lo,hi,target){
 const delta=(hi-lo)/target,base=10**Math.floor(Math.log10(delta));
 const step=[1,2,2.5,5,10].find(f=>f*base>=delta*.95)*base||base*10;
 const digits=Math.max(0,Math.ceil(-Math.log10(step))+1);
 const first=Math.ceil(lo/step-1e-8),last=Math.floor(hi/step+1e-8);
 const list=[];
 for(let i=0;i<100&&i<=last-first;i++){
   const v=(i+first)*step;
   const label=digits<16?String(+v.toFixed(digits)):v.toPrecision(15);
   list.push([v,label.replace(/-/g,'−')]);
 }
 return {list,step};
}
function span(a,b,zero,pad){
 if(zero){a=Math.min(a,0);b=Math.max(b,0)}
 if(a===b){const e=Math.max(.5,Math.abs(a)*.05);return [a-e,b+e]}
 const p=(b-a)*pad;
 return [zero&&a===0?a-p*.47:a-p,zero&&b===0?b+p*.47:b+p];
}
function svg({title='',xLabel='',yLabel='',series=[],reverseX=false,reverseY=false,width=1200,height=720,
 xRange,yRange,xTicks,zeroY=false,guideY,guideX,gapMark,markers=false,map,legend=true,viewport}={}){
 let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
 const monochrome=!map&&series.length===1;
 if(!finite(width)||!finite(height)||width<300||height<240||width>16384||height>16384)throw Error('Invalid chart size');
 series=series.map(({x,y,label='',type='line',color,dash,base},i)=>{
   if(!x||!y||x.length!==y.length)throw Error('Plot series requires paired x and y values');
   for(let j=0;j<x.length;j++)if(finite(x[j])&&finite(y[j])){
     xmin=Math.min(xmin,x[j]);xmax=Math.max(xmax,x[j]);
     ymin=Math.min(ymin,y[j]);ymax=Math.max(ymax,y[j]);
     if(finite(base?.[j])){ymin=Math.min(ymin,base[j]);ymax=Math.max(ymax,base[j])}
   }
   if(type==='sticks'||type==='bars')zeroY=true;
   return {x,y,label:String(label),type,color:monochrome?'#111111':colour(color,i),dash:dash===true,base};
 });
 if(!map&&!finite(xmin))throw Error('No finite data to plot');
 const stick=markers||series.some(s=>s.type==='sticks'||s.type==='points');
 const [xl,xh]=xRange||span(xmin,xmax,false,stick?.027:0);
 const [yl,yh]=yRange||span(ymin,ymax,zeroY,.065);
 if(![xl,xh,yl,yh].every(finite)||xl>=xh||yl>=yh)throw Error('Invalid axis limits');
 const k=viewport ? .9 : Math.min(width/1200,height/720),W=width/k,H=height/k;
 const yt=ticks(yl,yh,Math.min(11,Math.floor(H/80)));
 const left=Math.max(124,Math.max(...yt.list.map(([v,s])=>length(s)))*21+78),right=W-(map?245:66),bottom=H-101;
 const xt=xTicks?.length?{list:xTicks}:ticks(xl,xh,Math.min(14,Math.floor((right-left)/88)));
 if(!xTicks?.length&&xt.list.length>1&&Math.max(...xt.list.map(([v,s])=>length(s)))*22+16>(right-left)*xt.step/(xh-xl))
   Object.assign(xt,ticks(xl,xh,Math.max(3,Math.floor((right-left)/162))));
 let out='<svg xmlns="http://www.w3.org/2000/svg" width="'+width+'" height="'+height+'" viewBox="0 0 '+W+' '+H+'" role="img"><title>'+esc(title||[yLabel,xLabel].filter(Boolean).join(' / '))+'</title><rect width="100%" height="100%" fill="#fff"/><g fill="#121921" font-family="Arial, Helvetica, sans-serif" font-size="21" font-variant-numeric="tabular-nums">';
 function text(x,y,s,anchor='middle',size=21,extra='',limit=Infinity){
    const fit=Math.min(1,limit/Math.max(1,length(s)*size));
    out+='<text x="'+n(x)+'" y="'+n(y)+'" text-anchor="'+anchor+'" font-size="'+n(size*fit)+'" '+extra+'>'+esc(s)+'</text>';
 }
 function path(d,c='#17202a',sw=1.7,dash=false){
   if(d)out+='<path d="'+d+'" stroke="'+c+'" stroke-width="'+sw+'" fill="none"'+(dash?' stroke-dasharray="9 6"':'')+'/>';
 }
 let top=42;
 if(title){text(W/2,44,title,'middle',30,'font-weight="600"',W-110);top=77}
 const tags=legend?series.filter((s,i)=>s.label&&series.findIndex(q=>q.label===s.label)===i):[];
 let lx=left;
 for(const {color,label,type,dash} of tags){
   const space=Math.min(right-left,84+length(label)*19);
   if(lx>left&&lx+space>right+.1){top+=31;lx=left}
   if(type==='points')out+='<circle cx="'+(lx+19)+'" cy="'+(top-5)+'" r="5" fill="'+color+'"/>';
   else path('M'+lx+' '+(top-5)+'h38',color,type==='bars'?13:3,dash);
   text(lx+48,top+2,label,'start',19,'',space-65);lx+=space;
 }
 if(tags.length)top+=33;
 if(top>bottom-185)throw Error('Too many legend entries for this chart height');
 const X=v=>n(left+(reverseX?xh-v:v-xl)*(right-left)/(xh-xl));
 const Y=v=>n(top+(reverseY?v-yl:yh-v)*(bottom-top)/(yh-yl));
 if(viewport)Object.assign(viewport,{X,Y,W,H,top,bottom,left,right,xl,xh});
 // Keep large magnitudes and extreme aspect ratios outside the frame.
 const box='x="'+left+'" y="'+top+'" width="'+(right-left)+'" height="'+(bottom-top)+'"';
 out+='<defs><clipPath id="plot-clip"><rect '+box+'/></clipPath></defs>';
 if(map){
   const {values,label='',diverging=false}=map;
   let low=Infinity,high=-Infinity;
   for(const a of values)for(const z of a)if(finite(z)){low=Math.min(low,z);high=Math.max(high,z)}
   if(!finite(low))throw Error('No finite map values');
   if(diverging){high=Math.max(Math.abs(low),Math.abs(high));low=-high}
   const stops=diverging?[[31,70,128],[244,246,250],[174,39,65]]:[[36,32,89],[36,92,139],[39,147,138],[143,202,90],[253,230,62]];
   const fill=q=>{
    const f=Math.max(0,Math.min(1,q))*(stops.length-1),i=Math.min(stops.length-2,Math.floor(f));
    return 'rgb('+stops[i].map((v,j)=>Math.round(v+(stops[i+1][j]-v)*(f-i))).join(',')+')';
   };
   out+='<g shape-rendering="crispEdges">';
   const cols=values.length,rows=values[0].length;
   for(let i=0;i<cols;i++)for(let j=0;j<rows;j++){
     const v=values[i][j];
     if(!finite(v))continue;
     const a=left+(right-left)*i/cols,b=bottom-(bottom-top)*(j+1)/rows;
     out+='<rect x="'+n(a)+'" y="'+n(b)+'" width="'+n((right-left)/cols+.01)+'" height="'+n((bottom-top)/rows+.01)+'" fill="'+fill(high===low?.5:(v-low)/(high-low))+'"/>';
   }
   for(let i=0;i<256;i++)out+='<rect x="'+(right+32)+'" y="'+n(top+(bottom-top)*i/256)+'" width="26" height="'+n((bottom-top)/256+.05)+'" fill="'+fill(high===low?.5:1-i/255)+'"/>';
   out+='</g>';
   if(map.contours&&high>low){
     // March through triangles, with missing cells left blank and no extrapolation.
     let d='';
     for(let q=1;q<=9;q++){
       const z=low+q*(high-low)/10;
       for(let i=0;i<cols-1;i++)for(let j=0;j<rows-1;j++){
         const square=[[i,j],[i+1,j],[i+1,j+1],[i,j+1]];
         for(const triangle of [[0,1,2],[0,2,3]]){
           if(!triangle.every(k=>finite(values[square[k][0]][square[k][1]])))continue;
           let first=true;
           for(let k=0;k<3;k++){
             const [a,b]=square[triangle[k]],[c,e]=square[triangle[(k+1)%3]],va=values[a][b],vb=values[c][e];
             if((va<z)===(vb<z))continue;
             const f=(z-va)/(vb-va);
             d+=(first?'M':'L')+n(left+(a+.5+(c-a)*f)*(right-left)/cols)+' '+n(bottom-(b+.5+(e-b)*f)*(bottom-top)/rows);
             first=false;
           }
         }
       }
     }
     path(d,'#fff',1.45);
   }
   text(right+29,top-16,label,'start',19,'',204);
   for(const t of high===low?[.5]:[0,.25,.5,.75,1])text(right+71,bottom-(bottom-top)*t+6,String(+(low+(high-low)*t).toPrecision(6)),'start',18,'',157);
 }
 out+='<g clip-path="url(#plot-clip)" stroke-linejoin="round">';
 if(finite(guideY))path('M'+left+' '+Y(guideY)+'H'+right,'#667281',1.45,true);
 if(finite(guideX))path('M'+X(guideX)+' '+top+'V'+bottom,'#667281',1.45,true);
 if(xTicks?.length&&!series.some(s=>s.type==='bars'))for(const [v] of xTicks)path('M'+X(v)+' '+top+'V'+bottom,'#bcc2cb',1.28);
 for(const {x,y,color,type,dash,base} of series){
    let d='',pen=false;
    for(let i=0;i<x.length;i++){
       if(!finite(x[i])||!finite(y[i])){pen=false;continue}
       const a=X(x[i]),b=Y(y[i]);
       if(type==='bars'){
          const w=(right-left)/(xh-xl)*.55,b0=Y(base?.[i]??0);
          out+='<rect x="'+n(a-w/2)+'" y="'+Math.min(b,b0)+'" width="'+n(w)+'" height="'+n(Math.abs(b-b0))+'" fill="'+color+'"/>';continue;
       }
       if(type==='sticks')d+='M'+a+' '+Y(0)+'V'+b;
       else if(type!=='points')d+=(pen?'L':'M')+a+' '+b;
       if(type==='points'||x.length===1||markers)out+='<circle cx="'+a+'" cy="'+b+'" r="4.3" fill="'+color+'"/>';
       pen=true;
    }
    path(d,color,type==='sticks'?2.1:series.length>8?1.95:2.65,dash);
 }
 if(gapMark&&finite(gapMark.x)&&finite(gapMark.ev)){
    const a=X(gapMark.x),b=Y(gapMark.ev),c=Y(0),toLeft=a>(left+right)/2;
    path('M'+left+' '+c+'H'+a+'V'+b,'#394253',2,true);
    out+='<circle cx="'+a+'" cy="'+b+'" r="7" stroke="#181d26" stroke-width="2.5" fill="#fff"/>';
    text(a+(toLeft?-15:15),(b+c)/2+6,'KS   '+(+gapMark.ev.toPrecision(5))+' eV',toLeft?'end':'start',21,'font-weight="600" stroke="white" stroke-width="6" paint-order="stroke"');
 }
 out+='</g><rect '+box+' fill="none" stroke="#17202a" stroke-width="2"/>';
 for(const horizontal of [true,false]){
   const {list,step}=horizontal?xt:yt,lo=horizontal?xl:yl,hi=horizontal?xh:yh;
   const tick=(v,l)=>{
     const t=horizontal?X(v):Y(v);
     path(horizontal?'M'+t+' '+bottom+'v-'+l+'M'+t+' '+top+'v'+l:'M'+left+' '+t+'h'+l+'M'+right+' '+t+'h-'+l,'#17202a',l===6?1.1:1.75);
   };
   if(step&&list.length)for(let i=-5;i<list.length*5;i++){
      const v=list[0][0]+i*step/5;
      if(i%5&&v>lo&&v<hi)tick(v,6);
   }
   for(const [v,s] of list){
     if(v<lo-1e-9||v>hi+1e-9)continue;
     tick(v,11);
     if(horizontal)text(X(v),bottom+34,s,'middle',21,'',xTicks?.length?(right-left)/list.length*.92:Infinity);
     else text(left-15,Y(v)+7,s,'end');
   }
 }
 text((left+right)/2,H-26,xLabel,'middle',25,'',right-left);
 text(0,0,yLabel,'middle',25,'transform="translate(35 '+n((top+bottom)/2)+') rotate(-90)"',bottom-top);
 out+='</g></svg>';
 return monochrome?out.replaceAll('#17202a','#111111').replaceAll('#121921','#111111').replaceAll('#667281','#666666'):out;
}
// A cursor for inspection only. Exports call svg() on the untouched numbers.
let plotId=0;
function inspect(root,spec,{x,y,reference}={}){
 const viewport={};
 const compact=root.clientWidth<470;
 const body=svg({...spec,title:'',legend:false,width:compact?580:900,height:compact?462:460,viewport});
 const {W,top,bottom,X,Y}=viewport;
 const id='inspect-clip-'+(++plotId);
 root.innerHTML=body.replaceAll('plot-clip',id);
 const chart=root.firstElementChild;
 chart.style.cssText='display:block;width:100%;height:auto;background:white;touch-action:pan-y';
 const line=(u,from,to,gray)=>'<path d="M'+u+' '+from+'V'+to+'" fill="none" stroke="'+gray+'" stroke-width="2" stroke-dasharray="7 7"/>';
 chart.insertAdjacentHTML('beforeend','<g pointer-events="none" clip-path="url(#'+id+')"></g>');
 const marker=chart.lastElementChild;
 function highlight({x,y,reference}={}){
   const draw=[];
   if(finite(reference))draw.push(line(X(reference),top,bottom,'#696969'));
   if(finite(x)&&finite(y)){
     const u=X(x),v=Y(y);
     draw.push(line(u,top,v,'#888888'),
       '<circle cx="'+u+'" cy="'+v+'" r="9" stroke="#111" stroke-width="3.5" fill="#fff"/>');
   }
   marker.innerHTML=draw.join('');
   root.parentNode.style.setProperty('--plot-focus',(finite(x)?Math.max(3,Math.min(97,X(x)*100/W)):50)+'%');
 }
 highlight({x,y,reference});
 return {point:X,highlight,nearest(e,values){
   const matrix=chart.getScreenCTM();
   if(!matrix)return -1;
   const u=new DOMPoint(e.clientX,e.clientY).matrixTransform(matrix.inverse()).x;
   let best=-1,dist=Infinity;
   for(let i=0;i<values.length;i++)if(finite(values[i])){
     const d=Math.abs(u-X(values[i]));
     if(d<dist){dist=d;best=i}
   }
   return best;
 }};
}
function pairs(data,options={}){
 return {x:data.map(p=>p[0]),y:data.map(p=>p[1]),...options};
}
async function png(source,{scale=3}={}){
 const img=new Image(),url=URL.createObjectURL(new Blob([source],{type:'image/svg+xml;charset=utf-8'}));
 try{
   await new Promise((ok,fail)=>{img.onload=ok;img.onerror=()=>fail(Error('Cannot load chart'));img.src=url});
   const canvas=document.createElement('canvas'),w=Math.round(img.naturalWidth*scale),h=Math.round(img.naturalHeight*scale);
   if(!finite(scale)||w<1||h<1||w*h>6.4e7)throw Error('Invalid plot resolution');
   canvas.width=w;canvas.height=h;
   const g=canvas.getContext('2d');g.fillStyle='white';g.fillRect(0,0,w,h);g.drawImage(img,0,0,w,h);
   return await new Promise((ok,fail)=>canvas.toBlob(b=>b?ok(b):fail(Error('Cannot encode PNG')),'image/png'));
 } finally {URL.revokeObjectURL(url)}
}
async function downloadPNG(source,fileName){
 const blob=await png(source),name=fileName.replace(/(?:\.svg|\.png)?$/i,'.png');
 if(typeof download==='function')return download(name,blob,'image/png');
 const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
function pes({nx,ny,axes,points}){
 const xLabel=axes[0].label+' (Å)',energy='ΔE (kJ mol⁻¹)';
 const low=Math.min(...points.filter(p=>Number.isFinite(p.energy)).map(p=>p.energy));
 const values=points.map(p=>finite(p.delta)?p.delta:finite(p.energy)?(p.energy-low)*2625.4996394799:null);
 if(ny===1)return svg({xLabel,yLabel:energy,markers:nx<=40,series:[{x:axes[0].values,y:values}]});
 const outer=({values:v})=>{const h=(v[1]-v[0])/2;return [v[0]-h,v.at(-1)+h]};
 const grid=Array.from({length:nx},(_,i)=>Array.from({length:ny},(_,j)=>values[i+j*nx]));
 return svg({xLabel,yLabel:axes[1].label+' (Å)',width:1100,height:940,xRange:outer(axes[0]),yRange:outer(axes[1]),
   map:{values:grid,label:energy,contours:true}});
}
globalThis.AetherPlot=Object.freeze({svg,inspect,png,pairs,pes,downloadPNG});
})();
