// Standalone figures are derived from numbers, never from the lesson DOM.
;(()=>{
  const column=(rows,i)=>rows.map(r=>r[i]);
  function surface(rows){
    const max=Math.max(...column(rows,3)), low=Math.min(...column(rows,3));
    const swatches=['#312359','#404187','#346a9c','#198795','#139d89','#43b576','#9cce59','#e7de45','#ffd751'];
    const color=i=>swatches[Math.min(swatches.length-1,Math.floor(i*(swatches.length-1)+.5))];
    const parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1180" height="960" viewBox="0 0 1180 960" font-family="Arial, sans-serif" font-size="24" fill="#141820"><rect width="1180" height="960" fill="white"/>'];
    const side=18,offset=135,top=86,w=41*side;
    const label=(x,y,s)=>parts.push('<text x="'+x+'" y="'+y+'" text-anchor="middle">'+s+'</text>');
    const E=Array.from({length:41},()=>[]);
    for(const [x,y,,v] of rows){
      const i=Math.round((x-.8)*100),j=Math.round((1.2-y)*100);
      if(!Number.isFinite(v))throw Error('Missing energy');
      E[i][j]=v;
      parts.push('<rect x="'+(offset+i*side)+'" y="'+(top+j*side)+'" width="18.2" height="18.2" fill="'+color((v-low)/(max-low||1))+'"/>');
    }
    // Linear contour interpolation on the calculated grid, split saddle cells on a diagonal.
    let lines='';
    for(let n=1;n<9;n++)for(let i=0;i<40;i++)for(let j=0;j<40;j++){
      const e=low+(max-low)*n/9;
      const corners=[[i,j],[i+1,j],[i+1,j+1],[i,j+1]];
      for(const tri of [[0,1,2],[0,2,3]]){
        let first=true;
        for(let l=0;l<3;l++){
          const [a,b]=corners[tri[l]],[c,d]=corners[tri[(l+1)%3]],va=E[a][b],vb=E[c][d];
          if((va<e)===(vb<e))continue;
          const f=(e-va)/(vb-va);
          lines+=(first?'M':'L')+(offset+side*(a+.5+(c-a)*f)).toFixed(2)+' '+(top+side*(b+.5+(d-b)*f)).toFixed(2);
          first=false;
        }
      }
    }
    parts.push('<path d="'+lines+'" fill="none" stroke="#fff" opacity=".8" stroke-width="1.6"/>',
      '<rect x="'+offset+'" y="'+top+'" width="'+w+'" height="'+w+'" fill="none" stroke="#151b29" stroke-width="2"/>');
    for(let k=0;k<=4;k++){
      label(offset+9+180*k,861,(.8+.1*k).toFixed(2));label(87,top+18+180*k,(1.2-.1*k).toFixed(2));
    }
    for(let n=0;n<9;n++){
      parts.push('<rect x="938" y="'+(top+n*82)+'" width="40" height="82" fill="'+color((8-n)/8)+'"/>');
      label(1045,top+n*82+49,(low+(8-n)*(max-low)/8).toFixed(1));
    }
    label(1006,57,'ΔE / kJ mol⁻¹');label(504,915,'r₁ (O–H) / Å');
    label(504,57,'H₂O    ∠HOH = 104.5°');
    parts.push('<text transform="translate(36 455) rotate(-90)" text-anchor="middle">r₂ (O–H) / Å</text></svg>');
    return parts.join('');
  }
  function spec(key,rows){
    const [names,...data]=rows||[];
    if(!data.length)throw Error('No data to plot');
    const col=i=>column(data,i);
    if(key==='kernel'||key==='assqd'){
      const kernel=key==='kernel';
      return {xLabel:kernel?'Distance / Å':'Iteration',yLabel:kernel?'Energy / cm⁻¹':'Energy / '+data[0][11],
        series:(kernel?[6,7,8]:[7,8,9,10]).map(i=>({x:col(kernel?4:3),y:col(i),label:names[i].split('_cm')[0].replaceAll('_',' ')}))};
    }
    if(key==='diamond'){
      // The grid stars off the symmetry line have no path coordinate.
      const path=data.filter(a=>typeof a[1]==='number').sort((a,b)=>a[1]-b[1]);
      const use=path.length>1?path:data;
      const j=use.reduce((a,r,i)=>r[5]<use[a][5]?i:a,0);
      return {gapMark:{x:use===path?use[j][1]:j+1,ev:use[j][5]},xTicks:use===path?[[0,'Γ'],[1,'X']]:undefined,xLabel:path.length>1?'Γ → X  (fraction)':'Sample index',yLabel:'E − Eᵥ / eV',
        series:[4,5].map(i=>({label:i===4?'Valence':'Conduction',x:use.map((r,j)=>use===path?r[1]:j+1),y:column(use,i),type:use===path?'line':'points'}))};
    }
    if(key==='interface')return {xLabel:'Strain / %',yLabel:'Offset after 14 periods / Å',series:[{x:col(3),y:col(5)}]};
    if(key==='ether'||key==='ethanol')return {title:data[0][1],xLabel:'Structure index',yLabel:'Dipole moment / D',series:[{x:[1],y:[data[0][3]],type:'sticks'}]};
    throw Error('Unknown figure data');
  }
  globalThis.lessonFigure=(key,result)=>{
    const fromPlot=result.plot?.();
    if(fromPlot)return AetherPlot.svg(fromPlot);
    const rows=result.csv?.();
    if(key==='curve'&&rows[0][0]==='OH1_A')return surface(rows.slice(1));
    return AetherPlot.svg(spec(key,rows));
  };
})();

