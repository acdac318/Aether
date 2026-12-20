// Single-coordinate vibronic and anharmonic models. All energies in cm⁻¹ unless indicated.
;(() => {
  'use strict';
  const {PI,max,min,sqrt,exp,abs,ceil,round,hypot}=Math;
  const finite=Number.isFinite;
  const seq=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const check=(ok,en,ja)=>{if(!ok)throw Error(t(en,ja||en))};
  const range=(v,a,b)=>finite(v)&&v>=a&&v<=b;
  const whole=(v,a,b)=>Number.isInteger(v)&&range(v,a,b);
  const h=6.62607015e-34,c=29979245800,amu=1.66053906892e-27,kB=1.380649e-23;
  const ha=4.359744722206e-18/(h*c),kin=h/(8*PI*PI*c*amu*1e-20);
  const masses={H:1.008,He:4.0026,Li:6.94,Be:9.0122,B:10.81,C:12.011,N:14.007,O:15.999,F:18.998,Ne:20.180,
    Na:22.990,Mg:24.305,Al:26.982,Si:28.085,P:30.974,S:32.06,Cl:35.45,Ar:39.95};
  const reducedMass=(a,b)=>a*b/(a+b);
  const displacement=(dr,mass,frequency)=>dr*sqrt(mass*frequency/(2*kin));
  // Normalized Gaussian profiles. Each line's area is its transition strength.
  function broaden(lines,fwhm){
    check(range(fwhm,.1,5000), 'Use FWHM 0.1–5000 cm⁻¹.','半値幅は 0.1〜5000 cm⁻¹ です。');
    const strongest=max(...lines.map(l=>l.strength),0),sigma=fwhm/sqrt(8*Math.log(2));
    const active=lines.filter(l=>l.strength>strongest*1e-10);
    check(active.length,'No positive transition strength. Check the dipole and energy range.','正の遷移強度がありません。双極子とエネルギー範囲を確認してください。');
    const centers=active.map(l=>l.wavenumber),lo=max(0,min(...centers)-6*sigma),hi=max(...centers)+6*sigma;
    const count=min(8193,max(1201,ceil((hi-lo)/fwhm*6)+1)),dx=(hi-lo)/(count-1);
    const y=new Float64Array(count);
    for(const l of active){
      const center=l.wavenumber,factor=l.strength/(sigma*sqrt(2*PI)),j0=max(0,Math.floor((center-8*sigma-lo)/dx)),j1=min(count-1,ceil((center+8*sigma-lo)/dx));
      for(let j=j0;j<=j1;j++)y[j]+=factor*exp(-.5*((lo+dx*j-center)/sigma)**2);
    }
    const peak=max(...y);
    check(peak>0,'Increase the Gaussian bandwidth for this range.','この範囲では半値幅を広げてください。');
    return {spectrum:seq(count,i=>[lo+i*dx,y[i]/peak,y[i]]),fwhm,underresolved:dx>fwhm/3,lo,hi};
  }
  function wave(out,x,scale){
    out[0]=scale*exp(-x*x/2);
    if(out.length>1)out[1]=sqrt(2)*x*out[0];
    for(let n=2;n<out.length;n++)out[n]=sqrt(2/n)*x*out[n-1]-sqrt((n-1)/n)*out[n-2];
  }
  function harmonic(input={}){
    const {origin=22000,initial=1350,final=1150,offset=1.65,dipole=1,derivative=.12,levels=20,
      temperature=298.15,fwhm=180,emission=false}=input;
    check(range(origin,1,1e6)&&range(initial,10,10000)&&range(final,10,10000)&&range(final/initial,1/16,16),
      'Check origin and frequencies (10–10000 cm⁻¹, ratio 1/16–16).','0–0 エネルギーと振動数を確認してください。周波数比は 1/16〜16 です。');
    check(range(offset,-12,12)&&range(dipole,-1000,1000)&&range(derivative,-1000,1000)&&range(temperature,0,5000)&&whole(levels,2,64),
      'Use |Δq| ≤ 12, 0–5000 K, 2–64 final levels and finite dipole terms.','|Δq| は 12 以下、温度は 0〜5000 K、終準位数は 2〜64 です。');
    const exponent=temperature?h*c*initial/(kB*temperature):Infinity,ratio=exp(-exponent);
    const n=max(1,min(32,ceil(25/exponent)));
    const qMax=sqrt(2*n+1)+10,alpha=sqrt(final/initial);
    const steps=ceil(qMax*2*max(1,alpha)/.038),dq=2*qMax/steps;
    const fc=new Float64Array(n*levels),qfc=fc.slice(),a=new Float64Array(n),b=new Float64Array(levels);
    const norm=PI**(-.25);
    for(let i=0;i<steps;i++){
      const q=(i+.5)*dq-qMax;
      wave(a,q,norm);wave(b,(q-offset)*alpha,norm*sqrt(alpha));
      for(let j=0,k=0;j<n;j++)for(let m=0;m<levels;m++,k++){
        const weight=a[j]*b[m]*dq;
        fc[k]+=weight;qfc[k]+=q*weight;
      }
    }
    const lines=[];
    let total=0,closure=0;
    for(let j=0;j<n;j++){
      const population=(1-ratio)*ratio**j;
      for(let m=0;m<levels;m++){
        const k=j*levels+m,overlap=fc[k],qOverlap=qfc[k];
        const fcMoment=dipole*overlap,htMoment=derivative*qOverlap;
        const wavenumber=origin+(emission?-1:1)*(m*final-j*initial);
        const strength=population*(fcMoment+htMoment)**2;
        closure+=population*overlap**2;
        if(wavenumber<=0)continue;
        total+=strength;
        lines.push({from:j,to:m,wavenumber,population,overlap,qOverlap,factor:overlap**2,fcMoment,htMoment,
          interference:population*2*fcMoment*htMoment,strength});
      }
    }
    const expected=dipole**2+derivative**2*(.5+ratio/(1-ratio));
    return {model:'harmonic',lines,origin,initial,final,offset,temperature,dipole,derivative,emission,
      thermalTail:ratio**n,initialLevels:n,levels,total,expected,captured:total/expected,closure,...broaden(lines,fwhm)};
  }
  function parse(text){
    check(typeof text==='string'&&text.length<2e6,'Read a CSV file under 2 MB.','2 MB 未満の CSV を指定してください。');
    const rows=text.trim().split(/\r?\n/).map(s=>s.trim()).filter(s=>s&&!s.startsWith('#')).map(s=>s.split(/\s*[,;\t]\s*|\s+/));
    check(rows.length>=9&&rows.length<=4097,'Use 9–4096 distance and energy pairs.','距離とエネルギーを 9〜4096 組入力してください。');
    let x=0,y=1,m=-1;
    if(!finite(+rows[0][0])){
      const header=rows.shift().map(s=>s.toLowerCase());
      x=header.findIndex(s=>['r1_a','r_a','distance_a','r','distance','coordinate'].includes(s));
      y=header.findIndex(s=>['energy_ha','e_ha','energy','ha'].includes(s));m=header.indexOf('mu_d');
      const j=header.indexOf('r2_a'),ok=header.indexOf('converged');
      check(x>=0&&y>=0&&(j<0||rows.every(r=>!r[j]))&&(ok<0||rows.every(r=>r[ok]?.toLowerCase()==='true')),
        'Use converged 1D data with r1_A and energy_Ha columns.','収束した 1D データの r1_A と energy_Ha 列を使用してください。');
    }else{
      check(rows.every(a=>a.length===rows[0].length)&&[2,3].includes(rows[0].length),'Expected r, energy and optional dipole columns.','距離、エネルギー、任意で双極子の列を指定してください。');
      m=rows[0].length===3?2:-1;
    }
    return rows.map(r=>{
      const number=i=>r[i]?Number(r[i].replace(/[dD]/g,'e')):NaN;
      return {r:number(x),energy:number(y),...(m>=0?{dipole:number(m)}:{})};
    });
  }
  // Natural cubic spline inside the sampled interval, with no extrapolation.
  function spline(points,key){
    const n=points.length,v=points.map(p=>p[key]),u=points.map(p=>p.r);
    const e=new Float64Array(n),s=new Float64Array(n);
    for(let i=1;i<n-1;i++){
      const a=u[i]-u[i-1],b=u[i+1]-u[i],k=a/(a+b),f=2+k*e[i-1];
      e[i]=(k-1)/f;
      s[i]=(6*((v[i+1]-v[i])/b-(v[i]-v[i-1])/a)/(a+b)-k*s[i-1])/f;
    }
    for(let i=n-2;i>=0;i--)s[i]+=e[i]*s[i+1];
    return x=>{
      let i=0,j=n-1;
      while(j-i>1){const k=(i+j)>>1;if(u[k]>x)j=k;else i=k}
      const d=u[j]-u[i],a=(u[j]-x)/d,b=1-a;
      return a*v[i]+b*v[j]+d*d*((a*a*a-a)*s[i]+(b*b*b-b)*s[j])/6;
    };
  }
  // Symmetric tridiagonal Hamiltonian with zero wavefunction at both endpoints.
  function solve(v,kinetic,limit,nmax,vector){
    const n=v.length,k2=kinetic**2,diag=Float64Array.from(v,x=>x+2*kinetic);
    const floor=max(kinetic*1e-14,1e-15),safe=p=>abs(p)<floor?-floor:p;
    const count=x=>{
      let a=0,p=1;
      for(let i=0;i<n;i++){
        p=safe(diag[i]-x-(i?k2/p:0));if(p<0)a++;
      }
      return a;
    };
    const roots=[],vecs=[],num=min(nmax,count(limit));
    for(let j=0;j<num;j++){
      let lo=min(...v),hi=limit;
      for(let i=0;i<65;i++){
        const mid=(lo+hi)/2;
        if(count(mid)>j)hi=mid;else lo=mid;
      }
      const energy=(lo+hi)/2;
      roots.push(energy);
      if(!vector)continue;
      // Inverse iteration at a nearby shift, with orthogonalization.
      const p=new Float64Array(n),y=Float64Array.from(v,(_,i)=>Math.sin((i+1)*(j+1)*PI/(n+1))+.07*Math.cos(1+i*i));
      const shift=energy+max(1e-6,abs(energy)*1e-9);
      p[0]=safe(diag[0]-shift);
      for(let i=1;i<n;i++)p[i]=safe(diag[i]-shift-k2/p[i-1]);
      for(let pass=0;pass<4;pass++){
        for(let i=1;i<n;i++)y[i]+=kinetic*y[i-1]/p[i-1];
        for(let i=n-1;i>=0;i--)y[i]=(y[i]+kinetic*(i+1<n?y[i+1]:0))/p[i];
        for(const other of vecs){
          let dot=0;
          for(let i=0;i<n;i++)dot+=other[i]*y[i];
          for(let i=0;i<n;i++)y[i]-=dot*other[i];
        }
        const l=hypot(...y);
        for(let i=0;i<n;i++)y[i]/=l;
      }
      let residual=0;
      for(let i=0;i<n;i++)residual=max(residual,abs((diag[i]-energy)*y[i]-kinetic*((i?y[i-1]:0)+(i+1<n?y[i+1]:0))));
      check(residual<.002,'Unresolved or degenerate levels. Refine the distance scan.','縮退または分解できない準位があります。走査を細かくしてください。');
      vecs.push(y);
    }
    return {roots,vecs};
  }
  function stretch(input){
    const {mass=.504,levels=7,grid=1024,points,fwhm=60,slope=0}=input;
    check(range(mass,.01,300)&&whole(levels,2,24)&&whole(grid,128,4096)&&grid%2===0&&range(slope,-100,100),
      'Check reduced mass (u), 2–24 levels and an even grid of 128–4096 intervals.','換算質量、準位数 2〜24、差分区間数 128〜4096 の偶数を確認してください。');
    check(Array.isArray(points)&&whole(points.length,9,4096)&&points.every(p=>range(p.r,.01,100)&&range(p.energy,-1e7,1e7)),
      'Enter 9–4096 distances (Å) and energies (Ha).','距離 (Å) とエネルギー (Ha) を 9〜4096 組入力してください。');
    const data=points.slice().sort((a,b)=>a.r-b.r),withDipole=data.some(p=>p.dipole!=null);
    check(data.every((p,i)=>!i||p.r-data[i-1].r>=1e-6),'Distances must be distinct.','同じ距離の点が重複しています。');
    check(!withDipole||data.every(p=>range(p.dipole,-1e4,1e4)),
      'Enter signed dipole components for every point.','各点の符号付き双極子成分を指定してください。');
    const left=data[0].r,right=data.at(-1).r,dx=(right-left)/grid;
    const eMin=min(...data.map(p=>p.energy));
    const v=spline(data.map(p=>({...p,V:(p.energy-eMin)*ha})),'V');
    const xs=seq(grid+1,i=>left+dx*i),potential=xs.map(v),offset=min(...potential),rMin=xs[potential.indexOf(offset)];
    const energy=potential.map(e=>e-offset),cutoff=min(energy[0],energy.at(-1));
    check(cutoff>0&&rMin>left&&rMin<right,'The scan needs an interior potential well.','走査範囲にポテンシャルの極小を含めてください。');
    const dipole=withDipole?spline(data,'dipole'):r=>slope*(r-rMin);
    const kinetic=kin/(mass*dx**2),vInner=energy.slice(1,-1);
    const {roots,vecs}=solve(vInner,kinetic,cutoff,levels,true);
    const coarse=solve(vInner.filter((_,i)=>i%2),kinetic/4,cutoff,levels,false).roots;
    check(roots.length>=2,'Fewer than two states below both boundaries. Extend the scan.','両端より低い準位が 2 つ未満です。走査範囲を広げてください。');
    const states=roots.map((e,j)=>{
      const correction=finite(coarse[j])?(e-coarse[j])/3:0;
      const edge=vecs[j].reduce((s,a,i)=>s+((i+1<grid*.05||i+1>grid*.95)?a*a:0),0);
      return {index:j,energy:e+correction,correction,edge,nearEdge:edge>1e-4||e+correction>=cutoff,
        psi:[0,...vecs[j].map(x=>x/sqrt(dx)),0]};
    });
    const lines=states.slice(1).map((s,j)=>{
      const moment=vecs[0].reduce((u,p,i)=>u+p*vecs[j+1][i]*dipole(xs[i+1]),0);
      return {from:0,to:j+1,wavenumber:s.energy-states[0].energy,level:s.energy,spacing:s.energy-states[j].energy,
        strength:withDipole||slope!==0?moment**2:null,edge:max(s.edge,states[0].edge),nearEdge:s.nearEdge||states[0].nearEdge};
    });
    check(lines.every(l=>l.spacing>0),'Increase the finite difference grid.','差分区間数を増やしてください。');
    return {model:'stretch',states,lines,grid,mass,rMin,potential:energy,xs,cutoff,withDipole,slope,points:data.length,
      coarseSampling:abs(offset)>states[0].energy*.15||data.filter(p=>(p.energy-eMin)*ha-offset<states[1].energy).length<5,
      ...(lines.some(l=>l.strength>1e-24)?broaden(lines,fwhm):{})};
  }
  function example(){
    return seq(136,i=>{
      const r=.12+.018*i,energy=-1.15+36500*(1-exp(-1.95*(r-.74)))**2/ha;
      return {r,energy};
    });
  }
  function table(r){
    const keys=Object.keys(r.lines[0]);
    const labels={wavenumber:'wavenumber_cm-1',strength:'line_strength_D2',factor:'FC_factor',level:'level_cm-1',
      spacing:'spacing_cm-1',edge:'edge_probability',nearEdge:'edge_warning',fcMoment:'FC_D',htMoment:'HT_D',interference:'interference_D2'};
    return {headers:keys.map(k=>labels[k]||k),rows:r.lines.map(l=>keys.map(k=>l[k]))};
  }
  globalThis.Vibronic=Object.freeze({harmonic,stretch,parse,broaden,example,table,displacement,reducedMass,masses,ha,kin});
})();
