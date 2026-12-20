;(function(){
  'use strict';
  // BEGIN GENERATED HAMILTONIANS
  const DATA={"format":"aether.active-sqd.v1","settings":{"model":"h4","shots":64,"seed":42,"initial":4,"batch":2,"steps":8,"contamination":0.2},"h4":{"zA":[0.0,1.35,2.85,4.55],"basis":"STO-3G","electrons":[2,2],"labels":["00110011","00110101","00110110","00111001","00111010","00111100","01010011","01010101","01010110","01011001","01011010","01011100","01100011","01100101","01100110","01101001","01101010","01101100","10010011","10010101","10010110","10011001","10011010","10011100","10100011","10100101","10100110","10101001","10101010","10101100","11000011","11000101","11000110","11001001","11001010","11001100"],"upper":[-1.81931984396027,-1.9788e-10,-3.8576e-10,-6.0811e-10,1.5871e-10,0.03371135376202,-1.9788e-10,0.16510405475698,-0.03728383989681,0.04081313453456,-0.06021963523208,0.0,-3.8576e-10,-0.03728383989681,0.09557618027271,-0.09393098899411,-0.03798694953144,0.0,-6.0811e-10,0.04081313453456,-0.09393098899411,0.09813392572021,0.03591632730601,0.0,1.5871e-10,-0.06021963523208,-0.03798694953144,0.03591632730601,0.12755545791792,0.0,0.03371135376202,0.0,0.0,0.0,0.0,0.0,-1.65078013466459,0.01679547891076,-0.01933454987451,0.06824278408166,-0.00160556042561,0.16510405475698,0.00040722093384,0.0590644812911,0.06315248670907,0.0,-0.06021963523208,-0.03728383989681,0.0028449460787,0.04105178818942,0.03975646965908,0.0,-0.03798694953144,0.04081313453456,0.00300548485744,-0.03951515995598,-0.04133688126827,0.0,0.03591632730601,-0.06021963523208,-0.00136425072251,0.01897590967404,0.01913631492883,0.0,0.12755545791792,0.0,0.03371135376202,0.0,0.0,0.0,0.0,-1.50229947045364,0.03453143031963,0.02477845737391,0.03924058880441,-0.03728383989681,0.0590644812911,0.11055873586714,0.0,0.06315248670907,-0.04081313453456,0.09557618027271,0.04105178818942,-0.0388645242299,0.0,0.03975646965908,0.09393098899411,-0.09393098899411,-0.03951515995598,0.0428878075787,0.0,-0.04133688126827,-0.09813392572021,-0.03798694953144,0.01897590967404,0.0582331100179,0.0,0.01913631492883,-0.03591632730601,0.0,0.0,0.03371135376202,0.0,0.0,0.0,-1.40687676390676,-0.02441218496654,0.03297586731888,0.04081313453456,0.06315248670907,0.0,-0.11277425071182,0.0590644812911,0.03728383989681,-0.09393098899411,0.03975646965908,0.0,0.04522492890105,0.04105178818942,-0.09557618027271,0.09813392572021,-0.04133688126827,0.0,-0.04462204163595,-0.03951515995598,0.09393098899411,0.03591632730601,0.01913631492883,0.0,-0.05957616122657,0.01897590967404,0.03798694953144,0.0,0.0,0.0,0.03371135376202,0.0,0.0,-1.34070894583699,-0.00233764269967,-0.06021963523208,0.0,0.06315248670907,0.0590644812911,-0.00262273577853,0.16510405475698,-0.03798694953144,0.0,0.03975646965908,0.04105178818942,0.00351545859246,-0.03728383989681,0.03591632730601,0.0,-0.04133688126827,-0.03951515995598,-0.00473971891469,0.04081313453456,0.12755545791792,0.0,0.01913631492883,0.01897590967404,2.119951384e-05,-0.06021963523208,0.0,0.0,0.0,0.0,0.03371135376202,0.0,-1.24063705599164,0.0,-0.06021963523208,-0.04081313453456,0.03728383989681,0.16510405475698,-0.0022155146468,0.0,-0.03798694953144,0.09393098899411,-0.09557618027271,-0.03728383989681,0.00636040505691,0.0,0.03591632730601,-0.09813392572021,0.09393098899411,0.04081313453456,-0.00173423344914,0.0,0.12755545791792,-0.03591632730601,0.03798694953144,-0.06021963523208,-0.00134305136738,0.0,0.0,0.0,0.0,0.0,0.03371135376202,-1.65078013466459,0.00040722093384,0.0028449460787,0.00300548485744,-0.00136425072251,0.03371135376202,0.01679547891076,0.0590644812911,0.04105178818942,-0.03951515995598,0.01897590967404,0.0,-0.01933454987451,0.06315248670907,0.03975646965908,-0.04133688126827,0.01913631492883,0.0,0.06824278408166,0.0,0.0,0.0,0.0,0.0,-0.00160556042561,-0.06021963523208,-0.03798694953144,0.03591632730601,0.12755545791792,0.0,-1.47296809011447,0.01644333187806,-0.02032831682754,0.06824278408166,-0.00296981130683,0.0590644812911,0.01644333187806,0.12692229652151,0.12846241931374,0.0,0.01897590967404,0.06315248670907,-0.02032831682754,0.12846241931374,0.13779584904398,0.0,0.01913631492883,0.0,0.06824278408166,0.0,0.0,0.0,0.0,-0.06021963523208,-0.00296981130683,0.01897590967404,0.01913631492883,0.0,0.12755545791792,-1.32879707454511,0.03453143031963,0.02378469042088,0.03623510333886,0.04105178818942,0.12692229652151,0.13473999813623,0.0,0.12846241931374,0.03951515995598,0.03975646965908,0.12846241931374,0.10258477448689,0.0,0.13779584904398,0.04133688126827,0.0,0.0,0.06824278408166,0.0,0.0,0.0,-0.03798694953144,0.01897590967404,0.05662754943358,0.0,0.01913631492883,-0.03591632730601,-1.23148718584723,-0.02476433199924,0.03013092085442,-0.03951515995598,0.12846241931374,0.0,-0.09796449920206,0.12692229652151,-0.04105178818942,-0.04133688126827,0.13779584904398,0.0,-0.14194122477773,0.12846241931374,-0.03975646965908,0.0,0.0,0.0,0.06824278408166,0.0,0.0,0.03591632730601,0.01913631492883,0.0,-0.06118172181089,0.01897590967404,0.03798694953144,-1.16962901641906,-0.00193042156795,0.01897590967404,0.0,0.12846241931374,0.12692229652151,0.02033216705611,0.0590644812911,0.01913631492883,0.0,0.13779584904398,0.12846241931374,-0.01902813346331,0.06315248670907,0.0,0.0,0.0,0.0,0.06824278408166,0.0,0.12755545791792,0.0,0.01913631492883,0.01897590967404,-0.00158436107048,-0.06021963523208,-1.06028479131926,0.0,0.01897590967404,0.03951515995598,-0.04105178818942,0.0590644812911,0.01998002002341,0.0,0.01913631492883,0.04133688126827,-0.03975646965908,0.06315248670907,-0.02002190041634,0.0,0.0,0.0,0.0,0.0,0.06824278408166,0.0,0.12755545791792,-0.03591632730601,0.03798694953144,-0.06021963523208,-0.00294861195171,-1.50229947045364,0.11055873586714,-0.0388645242299,0.0428878075787,0.0582331100179,0.03371135376202,0.03453143031963,0.0,0.0,0.0,0.0,0.0,0.02477845737391,0.06315248670907,0.03975646965908,-0.04133688126827,0.01913631492883,0.0,0.03924058880441,-0.04081313453456,0.09393098899411,-0.09813392572021,-0.03591632730601,0.0,-1.32879707454511,0.13473999813623,0.10258477448689,0.06824278408166,0.05662754943358,0.0,0.03453143031963,0.0,0.0,0.0,0.0,0.06315248670907,0.02378469042088,0.12846241931374,0.13779584904398,0.0,0.01913631492883,-0.04081313453456,0.03623510333886,0.03951515995598,0.04133688126827,0.0,-0.03591632730601,-0.99541537457746,0.03453143031963,0.14669778173531,-0.0036472193824,0.0,0.0,0.03453143031963,0.0,0.0,0.0,0.03975646965908,0.12846241931374,0.14669778173531,0.0,0.13779584904398,0.04133688126827,0.09393098899411,0.03951515995598,-0.0036472193824,0.0,0.04133688126827,0.09813392572021,-1.26857842310104,0.09353233425893,0.07184039116302,0.0,0.0,0.0,0.03453143031963,0.0,0.0,-0.04133688126827,0.13779584904398,0.0,-0.09782821752931,0.12846241931374,-0.03975646965908,-0.09813392572021,0.04133688126827,0.0,0.08386262983225,0.03951515995598,-0.09393098899411,-1.01750956927457,0.10822109336535,0.0,0.0,0.0,0.0,0.03453143031963,0.0,0.01913631492883,0.0,0.13779584904398,0.12846241931374,0.02508487378511,0.06315248670907,-0.03591632730601,0.0,0.04133688126827,0.03951515995598,0.04398030711099,-0.04081313453456,-0.91247499281637,0.0,0.0,0.0,0.0,0.0,0.03453143031963,0.0,0.01913631492883,0.04133688126827,-0.03975646965908,0.06315248670907,0.02409110683209,0.0,-0.03591632730601,0.09813392572021,-0.09393098899411,-0.04081313453456,0.04097482164544,-1.40687676390676,-0.11277425071182,0.04522492890105,-0.04462204163595,-0.05957616122657,0.03371135376202,-0.02441218496654,0.0590644812911,0.04105178818942,-0.03951515995598,0.01897590967404,0.0,0.03297586731888,0.03728383989681,-0.09557618027271,0.09393098899411,0.03798694953144,0.0,-1.23148718584723,-0.09796449920206,-0.14194122477773,0.06824278408166,-0.06118172181089,0.0590644812911,-0.02476433199924,0.12692229652151,0.12846241931374,0.0,0.01897590967404,0.03728383989681,0.03013092085442,-0.04105178818942,-0.03975646965908,0.0,0.03798694953144,-1.26857842310104,0.03453143031963,-0.09782821752931,0.08386262983225,0.04105178818942,0.12692229652151,0.09353233425893,0.0,0.12846241931374,0.03951515995598,-0.09557618027271,-0.04105178818942,0.07184039116302,0.0,-0.03975646965908,-0.09393098899411,-0.79620869893159,-0.13917216307936,-0.01224906196793,-0.03951515995598,0.12846241931374,0.0,-0.13917216307936,0.12692229652151,-0.04105178818942,0.09393098899411,-0.03975646965908,0.0,-0.01224906196793,-0.04105178818942,0.09557618027271,-0.91561278232659,-0.11511189321361,0.01897590967404,0.0,0.12846241931374,0.12692229652151,-0.02087549682119,0.0590644812911,0.03798694953144,0.0,-0.03975646965908,-0.04105178818942,0.02946040834066,0.03728383989681,-0.80869102371739,0.0,0.01897590967404,0.03951515995598,-0.04105178818942,0.0590644812911,-0.02122764385389,0.0,0.03798694953144,-0.09393098899411,0.09557618027271,0.03728383989681,0.02661546187621,-1.34070894583699,-0.00262273577853,0.00351545859246,-0.00473971891469,2.119951384e-05,0.03371135376202,-0.00233764269967,0.16510405475698,-0.03728383989681,0.04081313453456,-0.06021963523208,0.0,-1.16962901641906,0.02033216705611,-0.01902813346331,0.06824278408166,-0.00158436107048,0.16510405475698,-0.00193042156795,0.0590644812911,0.06315248670907,0.0,-0.06021963523208,-1.01750956927457,0.03453143031963,0.02508487378511,0.04398030711099,-0.03728383989681,0.0590644812911,0.10822109336535,0.0,0.06315248670907,-0.04081313453456,-0.91561278232659,-0.02087549682119,0.02946040834066,0.04081313453456,0.06315248670907,0.0,-0.11511189321361,0.0590644812911,0.03728383989681,-0.84580618132329,-0.00496037828032,-0.06021963523208,0.0,0.06315248670907,0.0590644812911,-0.00496037828032,0.16510405475698,-0.74319407135568,0.0,-0.06021963523208,-0.04081313453456,0.03728383989681,0.16510405475698,-0.00455315714859,-1.24063705599164,-0.0022155146468,0.00636040505691,-0.00173423344914,-0.00134305136738,0.03371135376202,-1.06028479131926,0.01998002002341,-0.02002190041634,0.06824278408166,-0.00294861195171,-0.91247499281637,0.03453143031963,0.02409110683209,0.04097482164544,-0.80869102371739,-0.02122764385389,0.02661546187621,-0.74319407135568,-0.00455315714859,-0.63130962613363],"referenceHa":[-1.99591437683417,-1.9439780232626154],"nuclearRepulsionHa":1.5233954152749583,"rhfHa":-1.819319843960272,"pyscf":"2.15.1"},"spins":{"0":{"fields":[0.06286511054669665,-0.06605243164565094,0.32021132522164103,0.052450058576519853,-0.2678346865805555,0.18079752745474237,0.6520000225650686,0.4735404815646211],"reference":{"6":{"heisenberg":[-11.238696220896864,-8.635125549292308],"tfim":[-7.879071594102264,-7.353742581347358]},"8":{"heisenberg":[-14.660706120413701,-12.94541140994745],"tfim":[-11.367663274778579,-9.724780901616692]}}},"1":{"fields":[0.172792096032393,0.4108090717505792,0.16521853809169357,-0.6515786158021805,0.45267793333655887,0.22318728618200565,-0.2684766176801426,0.29055905209817656],"reference":{"6":{"heisenberg":[-11.402997628228132,-8.963335248611482],"tfim":[-8.324918173100876,-7.109545497565005]},"8":{"heisenberg":[-14.764955911773557,-13.049329542602935],"tfim":[-10.889717022275544,-9.734685662180722]}}},"2":{"fields":[0.09452669089676653,-0.2613742207403737,-0.20653177169594672,-1.2207336913199278,0.899853691360451,0.5720829360186144,-0.16271141843391218,0.3869032933638307],"reference":{"6":{"heisenberg":[-11.853439335691288,-9.088397066038517],"tfim":[-8.371758211621742,-7.667170371802127]},"8":{"heisenberg":[-15.16745093177974,-13.417859712343098],"tfim":[-11.074538174558297,-10.363752684051086]}}},"3":{"fields":[1.0204595606925912,-1.2778325156570909,0.20904942336288942,-0.2838848030639649,-0.22632464605522293,-0.10779858154488295,-1.0099930645736255,-0.11596618882209474],"reference":{"6":{"heisenberg":[-12.361850462682266,-9.391126843861642],"tfim":[-8.384099169982534,-7.384823483360721]},"8":{"heisenberg":[-15.548620151726587,-14.07374944725777],"tfim":[-11.881559025277939,-10.185410924423454]}}},"4":{"fields":[-0.3258955763058448,-0.08735864616288858,0.8318619956955984,0.3295738749161275,-0.8206986472923233,-0.0026016320859659887,-0.3117318704941967,0.07431576162601317],"reference":{"6":{"heisenberg":[-11.426092876014106,-8.862156088322257],"tfim":[-8.04908202218406,-7.556550969817572]},"8":{"heisenberg":[-14.936660950324095,-12.914698371328722],"tfim":[-10.743607223657088,-10.122900717132522]}}},"42":{"fields":[0.15235853987721568,-0.5199920531202478,0.3752255979032286,0.47028235819560693,-0.9755175943269182,-0.651089753431159,0.06392020158364269,-0.1581212961717911],"reference":{"6":{"heisenberg":[-11.444521447730917,-9.316128660055654],"tfim":[-8.707281890078587,-7.332268700291789]},"8":{"heisenberg":[-14.890120341769034,-13.262123222114338],"tfim":[-11.326643150994489,-10.083847255658926]}}}}};
  // END GENERATED HAMILTONIANS
  // Seeded Mulberry32. Shot noise and blind expansion have separate streams.
  function rng(seed){
    return ()=>{
      seed=(seed+0x6d2b79f5)>>>0;
      let x=Math.imul(seed^(seed>>>15),1|seed);
      x^=x+Math.imul(x^(x>>>7),61|x);
      return ((x^(x>>>14))>>>0)/4294967296;
    };
  }
  function check(condition,message){if(!condition)throw Error(message)}
  function number(value,lo,hi,name){
    check(Number.isFinite(value)&&value>=lo&&value<=hi,'Invalid '+name);return value;
  }
  function integer(value,lo,hi,name){
    check(Number.isInteger(value),'Expected integer '+name);return number(value,lo,hi,name);
  }
  const range=(n,fn=i=>i)=>Array.from({length:n},(_,i)=>fn(i));
  const matrix=n=>range(n,()=>new Float64Array(n));

  // Real symmetric cyclic Jacobi. Vectors are stored as rows, not columns.
  function lowest(a){
    const n=a.length,v=matrix(n);
    for(let i=0;i<n;i++)v[i][i]=1;
    let converged=false;
    for(let sweep=0;sweep<60;sweep++){
      let maximum=0;
      for(let i=0;i<n;i++){
        const ai=a[i],vi=v[i];
        for(let j=i+1;j<n;j++){
          const b=ai[j];
          if(Math.abs(b)<=2e-14)continue;
          maximum=Math.max(maximum,Math.abs(b));
          const aj=a[j],vj=v[j],tau=(aj[j]-ai[i])/(2*b);
          const tangent=(tau>=0?1:-1)/(Math.abs(tau)+Math.sqrt(1+tau*tau));
          const c=1/Math.sqrt(1+tangent*tangent),s=tangent*c;
          ai[i]-=tangent*b;aj[j]+=tangent*b;
          ai[j]=aj[i]=0;
          for(let k=0;k<n;k++){
            if(k!==i&&k!==j){
              const aik=ai[k],ajk=aj[k];
              ai[k]=a[k][i]=c*aik-s*ajk;
              aj[k]=a[k][j]=s*aik+c*ajk;
            }
            const vik=vi[k],vjk=vj[k];
            vi[k]=c*vik-s*vjk;vj[k]=s*vik+c*vjk;
          }
        }
      }
      if(maximum===0){converged=true;break}
    }
    check(converged,'Restricted diagonalization failed to converge');
    return range(n).sort((i,j)=>a[i][i]-a[j][j]).slice(0,2).map(i=>({energy:a[i][i],vector:v[i]}));
  }

  function build(opts){
    const {model,qubits,fieldSeed}=opts;
    if(model==='h4'){
      const d=DATA.h4,dimension=d.labels.length,H=matrix(dimension);
      let k=0;
      for(let i=0;i<dimension;i++)for(let j=i;j<dimension;j++)H[i][j]=H[j][i]=d.upper[k++];
      return {model,title:'H₄ · STO-3G',unit:'Ha',labels:d.labels,dimension,H,reference:d.referenceHa};
    }
    const dimension=2**qubits,H=matrix(dimension),fields=DATA.spins[fieldSeed].fields;
    for(let state=0;state<dimension;state++){
      for(let i=0;i<qubits;i++){
        const j=(i+1)%qubits,zi=(state>>i)&1?-1:1,zj=(state>>j)&1?-1:1;
        H[state][state]+=fields[i]*zi;
        if(model==='heisenberg'){
          H[state][state]+=zi*zj;
          if(zi!==zj)H[state][state^(1<<i)^(1<<j)]+=2;
        }else{
          H[state][state]-=zi*zj;
          H[state][state^(1<<i)]-=1;
        }
      }
    }
    return {model,title:(model==='tfim'?'TFIM':'Heisenberg')+' · '+qubits,dimension,H,
      labels:range(dimension,i=>i.toString(2).padStart(qubits,'0')),unit:'J',
      reference:DATA.spins[fieldSeed].reference[qubits][model]};
  }
  // At most one benchmark spectrum is retained. The restricted solver below
  // receives only H, bitstrings and integer counts. It cannot access this cache.
  let last;
  function benchmark(opts){
    const key=[opts.model,opts.qubits,opts.fieldSeed].join('/');
    if(last?.key===key)return last;
    const problem=build(opts);
    const levels=lowest(problem.H.map(row=>row.slice()));
    const discrepancies=levels.map((level,i)=>Math.abs(level.energy-problem.reference[i]));
    check(Math.max(...discrepancies)<2e-10,'Hamiltonian mismatch against independent reference');
    return last={key,problem,levels,discrepancies};
  }
  function sample(levels,o){
    const [ground,excited]=levels,n=ground.vector.length,u=rng(o.seed);
    const cumulative=new Float64Array(n),counts=new Uint32Array(n);
    let sum=0;
    for(let i=0;i<n;i++){
      sum+=(1-o.contamination)*ground.vector[i]**2+o.contamination*excited.vector[i]**2;
      cumulative[i]=sum;
    }
    for(let shot=0;shot<o.shots;shot++){
      const target=u()*sum;
      let a=0,b=n-1;
      while(a<b){
        const m=(a+b)>>>1;
        if(target<cumulative[m])b=m;else a=m+1;
      }
      counts[a]++;
    }
    return range(n).filter(i=>counts[i]>0).map(index=>({index,count:counts[index]}));
  }
  function validateCounts(list,labels){
    check(Array.isArray(list)&&list.length>=1&&list.length<=labels.length,'Supply distinct {bits,count} rows');
    const seen=new Set();
    const rows=list.map(row=>{
      const index=labels.indexOf(row?.bits);
      check(index>=0&&!seen.has(index),'Invalid or duplicate bitstring');
      seen.add(index);return {index,count:integer(row.count,1,1e7,'count')};
    });
    check(rows.reduce((n,r)=>n+r.count,0)<=1e7,'Too many samples');
    return rows;
  }
  function diagonalize(H,basis){
    const n=basis.length,a=matrix(n);
    for(let i=0;i<n;i++){
      const row=H[basis[i]];
      for(let j=0;j<n;j++)a[i][j]=row[basis[j]];
    }
    const {energy,vector}=lowest(a)[0];
    const residual=new Float64Array(H.length);
    for(let i=0;i<n;i++){
      const state=basis[i],row=H[state];
      residual[state]-=energy*vector[i];
      for(let j=0;j<H.length;j++)residual[j]+=row[j]*vector[i];
    }
    return {basis,energy,vector,residual:Math.hypot(...residual)};
  }
  function candidates(H,state,o,active){
    const {basis,energy,vector}=state;
    const inBasis=new Set(basis),ranked=[];
    for(let k=0;k<H.length;k++){
      if(inBasis.has(k))continue;
      let coupling=0,connected=false;
      for(let i=0;i<basis.length;i++){
        if(active&&vector[i]**2<=o.threshold)continue;
        const h=H[k][basis[i]];
        if(h!==0){connected=true;coupling+=vector[i]*h}
      }
      if(!connected)continue;
      const denominator=Math.max(Math.abs(energy-H[k][k]),o.epsilon);
      const score=active&&o.metric?o.metric(coupling,energy,H[k][k]):coupling*coupling/denominator;
      check(Number.isFinite(score),'Non-finite score');
      ranked.push({index:k,score,coupling,denominator});
    }
    return ranked;
  }
  function solve(H,labels,counts,o){
    const initial=counts.slice(0,o.initial).map(c=>c.index);
    const standard=diagonalize(H,initial);
    let active=standard,blind=standard;
    const random=rng(o.seed^0x7ae1de77);
    const history=[];
    for(let step=0;step<=o.steps;step++){
      let pool=[],unranked=[],added=[],randomAdded=[];
      if(step){
        pool=candidates(H,active,o,true).sort((a,b)=>b.score-a.score||a.index-b.index);
        unranked=candidates(H,blind,o,false);
        for(let i=unranked.length-1;i>0;i--){
          const j=Math.floor(random()*(i+1));
          [unranked[i],unranked[j]]=[unranked[j],unranked[i]];
        }
        added=pool.slice(0,o.batch);
        randomAdded=unranked.slice(0,o.batch);
        if(!added.length&&!randomAdded.length)break;
        const extend=(state,extra)=>extra.length?diagonalize(H,state.basis.concat(extra.map(c=>c.index))):state;
        const next=extend(active,added),other=extend(blind,randomAdded);
        check(next.energy<=active.energy+1e-10&&other.energy<=blind.energy+1e-10,'Variational energy increased');
        active=next;blind=other;
      }
      const describe=({index,score,coupling,denominator})=>({bits:labels[index],score,coupling,denominator});
      history.push({step,size:active.basis.length,randomSize:blind.basis.length,
        energy:active.energy,randomEnergy:blind.energy,standardEnergy:standard.energy,
        residual:active.residual,candidates:pool.length,randomCandidates:unranked.length,
        added:added.map(describe),randomAdded:randomAdded.map(c=>labels[c.index])});
    }
    return {history,initialBits:initial.map(i=>labels[i])};
  }

  function checked(options){
    const defaults={...DATA.settings,qubits:6,fieldSeed:42,threshold:1e-4,epsilon:1e-6};
    check(options&&typeof options==='object'&&!Array.isArray(options)&&
      Object.keys(options).every(k=>Object.hasOwn(defaults,k)),'Unknown AS-SQD option');
    const o={...defaults,...options};
    check(['h4','heisenberg','tfim'].includes(o.model),'Choose h4, heisenberg or tfim');
    check([6,8].includes(o.qubits)&&[0,1,2,3,4,42].includes(o.fieldSeed),'Choose 6 or 8 spins and disorder seed 0–4 or 42');
    for(const [k,min,max] of [['seed',0,4294967295],['shots',1,1e6],['initial',1,256],['batch',1,256],['steps',0,64]])
      integer(o[k],min,max,k);
    number(o.contamination,0,1,'contamination');
    number(o.threshold,0,1,'threshold');
    number(o.epsilon,1e-14,1,'epsilon');
    return o;
  }
  function compute(options,list){
    const o=checked(options);
    const {problem,levels,discrepancies}=benchmark(o);
    const {model,labels,title,unit,H,dimension}=problem;
    const counts=(list===undefined?sample(levels,o):validateCounts(list,labels))
      .sort((a,b)=>b.count-a.count||a.index-b.index);
    const shots=counts.reduce((sum,c)=>sum+c.count,0);
    const {history,initialBits}=solve(H,labels,counts,o);
    const exactEnergy=levels[0].energy;
    for(const h of history){
      check(Math.min(h.energy,h.randomEnergy,h.standardEnergy)>=exactEnergy-1e-10,'Energy below benchmark');
      h.error=Math.abs(h.energy-exactEnergy);
      h.standardError=Math.abs(h.standardEnergy-exactEnergy);
      h.randomError=Math.abs(h.randomEnergy-exactEnergy);
    }
    const final=history[history.length-1];
    const warnings=[list===undefined?'Classical simulation of an imperfect state with finite shots. No QPU was used.':
      'Supplied histogram. Verify preparation, Hamiltonian, spin sector and bit order independently.',
      'The exact energy applies only to this finite Hamiltonian.'];
    if(final.size!==final.randomSize)warnings.push('Candidate pools ran out at different sizes. Compare equal-size steps.');
    if(final.error>1e-8&&final.residual<1e-8)warnings.push('An excited eigenstate or disconnected sector was reached.');
    const settings={...o,shots};
    if(model==='h4'){delete settings.qubits;delete settings.fieldSeed}
    if(list!==undefined)delete settings.contamination;
    return {format:'aether.active-sqd.result.v1',model,title,unit,dimension,shots,seed:o.seed,settings,
      exactEnergy,firstExcitedEnergy:levels[1].energy,referenceErrors:discrepancies.slice(),
      counts:counts.map(c=>({bits:labels[c.index],count:c.count})),initialBits,history,
      energy:final.energy,error:final.error,standardError:final.standardError,randomError:final.randomError,
      summary:title+' · '+shots+' shots · '+final.size+'/'+dimension+' · '+final.energy.toFixed(8)+' '+unit,warnings};
  }
  const run=(options={})=>compute(options);
  const replay=(counts,options={})=>{
    check(counts!==undefined&&!Object.hasOwn(options,'shots')&&!Object.hasOwn(options,'contamination'),
      'Provide counts instead of simulated shots and contamination');
    return compute(options,counts);
  };
  function compare({shotCounts=[8,32,128],seeds=[1,2,3],...base}={}){
    check(Array.isArray(shotCounts)&&Array.isArray(seeds)&&shotCounts.length&&seeds.length&&
      shotCounts.length*seeds.length<=(base.qubits===8?15:128),'Check comparison budget');
    check(new Set(shotCounts).size===shotCounts.length&&new Set(seeds).size===seeds.length,'Use distinct shot counts and seeds');
    const median=values=>{
      values.sort((a,b)=>a-b);
      const n=values.length;
      return .5*(values[Math.floor((n-1)/2)]+values[n>>1]);
    };
    let title,unit,model,exactEnergy;
    const rows=shotCounts.map(shots=>{
      const runs=seeds.map(seed=>run({...base,shots,seed}));
      ({title,unit,model,exactEnergy}=runs[0]);
      const row={shots};
      for(const field of ['standardError','randomError','error'])
        row[field==='error'?'activeError':field]=median(runs.map(r=>r[field]));
      row.trials=runs.map(r=>({seed:r.seed,standardError:r.standardError,randomError:r.randomError,activeError:r.error}));
      return row;
    });
    return {model,title,unit,exactEnergy,seeds:seeds.slice(),rows};
  }
  // Finite-shot simulation in the Ag block of N2. Target eigenvalues
  // are read only after selection and never passed into a score function.
  function nitrogen(point,score,shots=256,seed=42,batch=4,steps=5,measured){
    integer(shots,1,100000,'shots');integer(seed,0,4294967295,'seed');
    integer(batch,1,8,'batch');integer(steps,0,12,'steps');
    const n=point.labels.length,H=matrix(n);
    check(typeof measured==='string'&&measured.length>=shots,'Missing Aer shots');
    for(const [i,j,x] of point.upper)H[i][j]=H[j][i]=x;
    const histogram=range(n,()=>0);
    for(let i=0;i<shots;i++){
      const index='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'.indexOf(measured[i]);
      check(index>=0&&index<n,'Unknown Aer outcome');
      histogram[index]++;
    }
    const counts=histogram.map((count,index)=>({index,count})).filter(c=>c.count).sort((a,b)=>b.count-a.count||a.index-b.index);
    const options={seed,batch,steps,initial:4,threshold:1e-4,epsilon:1e-6,
      metric:(v,e,d)=>score({V:v,E:e,D:d,d:Math.abs(e-d),r:point.r,epsilon:1e-6})};
    const {history,initialBits}=solve(H,point.labels,counts,options);
    const last=history.at(-1);
    check(last.energy>=point.ref-2e-9,'N₂ sector reference failure');
    return {r:point.r,energy:last.energy,random:last.randomEnergy,plain:last.standardEnergy,ref:point.ref,
      size:last.size,initialBits,counts,history,error:Math.abs(last.energy-point.ref)};
  }
  // A geometry supplied by the workspace has a full spin-count sector.
  // Work directly with integer counts, including indices beyond 6 bits.
  function molecular({H,labels,counts,seed,batch,steps,initial,score,r}){
    const n=labels.length;
    check(H.length===n*n&&counts.length===n&&counts.some(x=>x>0),'Mismatched AS-SQD sector');
    integer(batch,1,8,'batch');integer(steps,0,12,'steps');integer(initial,1,16,'initial');
    const ranked=range(n,i=>({index:i,count:counts[i]})).filter(x=>x.count).sort((a,b)=>b.count-a.count||a.index-b.index);
    const opts={seed,batch,steps,initial,threshold:1e-4,epsilon:1e-6,
      metric:(v,e,d)=>score({V:v,E:e,D:d,d:Math.abs(e-d),r,epsilon:1e-6})};
    return solve(range(n,i=>H.subarray(i*n,(i+1)*n)),labels,ranked,opts);
  }
  globalThis.ActiveSQD=Object.freeze({run,replay,compare,nitrogen,molecular});
})();
