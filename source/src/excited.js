/* Spin-adapted CIS on a canonical closed-shell RHF determinant.
 * The real singlet and triplet A blocks are equivalent to TDA/HF.
 * https://pyscf.org/_modules/pyscf/tdscf/rhf.html
 * Inputs in Å, energies in Hartree unless the field includes a unit.
 */
'use strict';
;(()=>{
  const EV=27.211386245981, HC=1239.841984332, KJ=2625.49963948, LIMIT=324;
  function check(ok,msg){if(!ok)throw Error(msg)}
  function integer(n,min,max){
    return Number.isInteger(n)&&n>=min&&n<=max;
  }
  function space(input) {
    const {atoms,charge=0,multiplicity=1,basisSet='sto-3g',occupied=0,virtual=0}=input;
    // The compact web build only ships the full basis tables to the worker.
    const chem=globalThis.Chem,limit=chem?.maxBasis||64;
    check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=limit,'原子数を確認してください。');
    const numbers=atoms.map(a=>chem?chem.atomicNumbers[a?.el]:Molecule.elements.indexOf(a?.el));
    check(numbers.every(z=>integer(z,1,18)),'H〜Ar までの元素を指定してください。');
    const minimal=basisSet==='sto-3g';
    const n=chem?chem.countBasis(atoms,basisSet):numbers.reduce((sum,z)=>
      sum+(z<=2?(minimal?1:2):z<=10?(minimal?5:9):(minimal?9:13)),0);
    check(n<=limit,'CIS は '+limit+' 基底関数までです。');
    const nocc=(numbers.reduce((total,z)=>total+z,0)-charge)/2;
    check(Number.isInteger(charge)&&multiplicity===1&&integer(nocc,1,n-1),
      'CIS には空軌道のある閉殻一重項が必要です。電荷・多重度・基底を確認してください。');
    check(integer(occupied,0,nocc)&&integer(virtual,0,n-nocc),'指定した軌道数が計算できる範囲を超えています。');
    const o=occupied||nocc,v=virtual||n-nocc;
    return {n,nocc,nvirt:n-nocc,occupied:o,virtual:v,dimension:o*v,truncated:o*v<nocc*(n-nocc)};
  }

  // Transform one leading AO axis, appending the chosen MO axis. The first
  // pass (i) is shared by the Coulomb (ia|jb) and exchange (ij|ab) arrays.
  function tensor(mf,s,needDirect) {
    const {n,nocc,occupied:o,virtual:v}=s;
    const C=new Float64Array(n*n);
    for(let i=0;i<n;i++) for(let p=0;p<n;p++) C[i*n+p]=mf.orbitals[p].coefficients[i];
    function axis(src,occ) {
      const start=occ?nocc-o:nocc,count=occ?o:v,size=src.length/n;
      const out=new Float64Array(size*count);
      for(let p=0;p<n;p++) {
        const b=p*n+start;
        for(let k=0;k<size;k++) {
          const value=src[p*size+k],offset=k*count;
          if(!value)continue;
          for(let j=0;j<count;j++) out[offset+j]+=value*C[b+j];
        }
      }
      return out;
    }
    const first=axis(mf.integrals.eri,true);
    return {
      exchange:axis(axis(axis(first,true),false),false),
      direct:needDirect?axis(axis(axis(first,false),true),false):null,
      dipole:needDirect?mf.integrals.dipole.map(d=>axis(axis(d,true),false)):null
    };
  }
  function diagonalize(mf,s,t,singlet,roots,compact) {
    const {dimension:d,nocc,occupied:o,virtual:v}=s;
    const A=new Float64Array(d*d);
    for(let row=0;row<d;row++) {
      const i=Math.floor(row/v),a=row%v;
      for(let col=0;col<=row;col++) {
        const j=Math.floor(col/v),b=col%v;
        // A_ia,jb = delta_ij delta_ab (eps_a-eps_i)
        //          + 2 delta_singlet (ia|jb) - (ij|ab).
        let x=-t.exchange[((i*o+j)*v+a)*v+b];
        if(singlet)x+=2*t.direct[row*d+col];
        if(row===col)x+=mf.orbitals[nocc+a].energy-mf.orbitals[nocc-o+i].energy;
        A[row*d+col]=A[col*d+row]=x;
      }
    }
    const {values,vectors}=Chem.eigen(A);
    return values.slice(0,roots).map((energy,k)=>{
      const transitionDipole=[0,0,0],contributions=[];
      for(let r=0;r<d;r++) {
        const c=vectors[r*d+k];
        if(singlet)for(let a=0;a<3;a++)transitionDipole[a]-=Math.SQRT2*c*t.dipole[a][r];
        if(!compact&&c*c>1e-8) contributions.push({
          from:nocc-o+Math.floor(r/v)+1,to:nocc+r%v+1,amplitude:c,weight:c*c
        });
      }
      const factor=transitionDipole.reduce((a,b)=>a+b*b,0);
      const oscillatorStrength=energy>0?2/3*energy*factor:null;
      const neighbor=Math.min(k===0?energy:energy-values[k-1],k+1<d?values[k+1]-energy:Infinity);
      return {
        label:(singlet?'S':'T')+(k+1),spin:singlet?'singlet':'triplet',root:k+1,energy,
        totalEnergy:mf.energy+energy,energyEV:energy*EV,wavelengthNm:energy>0?HC/(EV*energy):null,
        oscillatorStrength,transitionDipole,neighborGapEV:neighbor*EV,
        contributions:contributions.sort((a,b)=>b.weight-a.weight).slice(0,6)
      };
    });
  }

  function evaluate(input,s,atoms,restart,compact=false) {
    const mf=Chem.run({atoms,charge:input.charge,method:'rhf',basisSet:input.basisSet,
      includeIntegrals:true,restart,pointCharges:input.pointCharges});
    if(input.requireConvergence&&!mf.converged)throw Error('CIS reference SCF did not converge.');
    const {spin,roots}=input, t=tensor(mf,s,spin!=='triplet');
    const states=[];
    if(spin!=='triplet')states.push(...diagonalize(mf,s,t,true,roots,compact));
    if(spin!=='singlet')states.push(...diagonalize(mf,s,t,false,roots,compact));
    return {point:{groundEnergy:mf.energy,states},restart:mf.restart};
  }

  // Unit-area Gaussian broadening in energy, integral equals sum f over
  // the whole real axis. Wavelength is only a second coordinate for a line.
  function spectrum(states,{fwhm=.3,points=701,minEV=0,maxEV}={}) {
    check(Array.isArray(states)&&states.length&&integer(points,2,10000)&&Number.isFinite(fwhm)&&fwhm>=.01&&fwhm<=10,
      '半値全幅を 0.01〜10 eV で指定してください。');
    const lines=states.filter(r=>r.energyEV>0&&r.oscillatorStrength>0);
    const upper=Number.isFinite(maxEV)?maxEV:Math.max(1,...states.map(r=>r.energyEV))+2*fwhm;
    check(Number.isFinite(minEV)&&minEV>=0&&upper>minEV,'スペクトルの範囲を確認してください。');
    const alpha=4*Math.log(2)/fwhm**2,norm=Math.sqrt(alpha/Math.PI);
    return Array.from({length:points},(_,i)=>{
      const energyEV=minEV+(upper-minEV)*i/(points-1);
      let intensity=0;
      for(const r of lines)intensity+=r.oscillatorStrength*norm*Math.exp(-alpha*(energyEV-r.energyEV)**2);
      return {energyEV,intensity};
    });
  }

  function scan(input,s,progress) {
    const {atoms,scan:options}=input;
    const {pair,start,end,points}=options||{};
    check(Array.isArray(pair)&&pair.length===2&&pair[0]!==pair[1]&&pair.every(i=>integer(i,0,atoms.length-1)),
      '距離を変える原子を 2 個指定してください。');
    check(integer(points,2,81)&&Number.isFinite(start)&&Number.isFinite(end)&&start!==end&&
      Math.min(start,end)>=.15&&Math.max(start,end)<=50,'距離は 0.15〜50 Å、点数は 2〜81 で指定してください。');
    const a=atoms[pair[0]],b=atoms[pair[1]],d=Math.hypot(b.x-a.x,b.y-a.y,b.z-a.z);
    check(d>=.1,'指定した原子が近すぎます。');
    const out=[];
    let restart;
    for(let k=0;k<points;k++) {
      const distance=start+(end-start)*k/(points-1);
      const moved=atoms.map(atom=>({...atom}));
      for(const axis of ['x','y','z'])moved[pair[1]][axis]=a[axis]+(b[axis]-a[axis])*distance/d;
      const r=evaluate(input,s,moved,restart);
      out.push({distance,atoms:moved,...r.point});
      restart=r.restart;
      progress?.({task:'scan',done:k+1,total:points});
    }
    return out;
  }

  // One adiabatic CIS potential, central differences of the complete
  // excited-state energy, velocity Verlet in the common MD engine.
  function trajectory(input,s,progress) {
    const {root=1,dt=.1,steps=10,temperature=0,seed=123}=input.trajectory||{};
    check(input.spin!=='both','動力学では一重項・三重項のどちらかを指定してください。');
    check(integer(root,1,Math.min(input.roots,s.dimension)),'追跡する励起状態の番号を確認してください。');
    check(input.atoms.length>=2&&input.atoms.length<=6&&s.n<=16&&!s.truncated,
      '励起状態 MD は 2〜6 原子、16 基底関数までです。軌道数は両方とも 0（すべて）にしてください。');
    check(integer(steps,1,250)&&Number.isFinite(dt)&&dt>=.001&&dt<=.5&&Number.isFinite(temperature)&&temperature>=0&&temperature<=3000,
      'ステップ数は 1〜250、時間刻みは 0.001〜0.5 fs、初期温度は 0〜3000 K です。');
    check(globalThis.MD?.run,'動力学エンジンが利用できません。');
    const h=.0005,perStep=1+6*(input.atoms.length-1),total=perStep*(steps+1);
    let restart,done=0;
    function stateAt(atoms,center) {
      const {point,restart:updated}=evaluate(input,s,atoms,restart,true);
      if(center)restart=updated;
      const r=point.states[root-1];
      check(point.states[0].energy>0&&r.neighborGapEV>=.01,
        '励起エネルギーが非正、または同じスピンの状態間隔が 0.01 eV 未満になったため、単一状態での伝播を停止しました。');
      progress?.({task:'trajectory',done:++done,total});
      return {state:r,groundEnergy:point.groundEnergy};
    }
    function forces(atoms) {
      const {state,groundEnergy}=stateAt(atoms,true);
      const F=atoms.map(()=>[0,0,0]),last=F.length-1;
      // In a field-free molecule the net force vanishes. Use translational
      // invariance to eliminate three derivative pairs for the final nucleus.
      for(let i=0;i<last;i++) for(let k=0;k<3;k++) {
        const axis='xyz'[k];
        const displace=delta=>stateAt(atoms.map((a,j)=>j===i?{...a,[axis]:a[axis]+delta}:a),false).state.totalEnergy;
        F[i][k]=-(displace(h)-displace(-h))*KJ/(2*h);
        F[last][k]-=F[i][k];
      }
      return {potential:state.totalEnergy*KJ,forces:F,meta:{...state,groundEnergy}};
    }
    check(!input.pointCharges?.length,'励起状態 MD は外部点電荷のない系で実行してください。');
    return MD.run({mode:'custom',atoms:input.atoms,steps,dt,thermostat:'nve',temperature,seed,
      stride:1,removeCOM:true},undefined,forces);
  }

  function run(request,progress) {
    const input={basisSet:'sto-3g',charge:0,spin:'singlet',roots:6,task:'vertical',fwhm:.3,...request};
    const {atoms,task,basisSet,charge,spin,roots,fwhm}=input;
    check(['vertical','trajectory','scan'].includes(task),'励起状態の計算種別を確認してください。');
    check(['singlet','triplet','both'].includes(spin)&&integer(roots,1,50),'励起状態の種類と状態数（1〜50）を確認してください。');
    check(Number.isFinite(fwhm)&&fwhm>=.01&&fwhm<=10,'半値全幅を 0.01〜10 eV で指定してください。');
    const s=space(input);
    check(s.dimension<=LIMIT,'励起配置は '+LIMIT+' 個までです。占有軌道数と空軌道数の積を小さくしてください。');
    const warnings=[];
    if(s.truncated)warnings.push('一部の占有・空軌道を除外した CIS です。軌道の範囲によって結果が変わります。');
    const out={format:'aether.cis.v1',task,spin,basisSet,charge,multiplicity:1,atoms,space:s,roots,fwhm,warnings};
    if(input.pointCharges?.length)out.pointCharges=input.pointCharges;
    if(task==='trajectory') {
      out.settings=input.trajectory;
      out.trajectory=trajectory(input,s,progress);
      warnings.push('単一断熱面上の NVE です。非断熱遷移、項間交差、発光は扱いません。状態番号はエネルギー順です。');
      return out;
    }
    if(task==='scan') {
      out.settings=input.scan;
      out.scan=scan(input,s,progress);
      warnings.push('各点でエネルギー順に付番します。交差付近では状態の性質が入れ替わることがあります。');
    } else {
      Object.assign(out,evaluate(input,s,atoms).point);
      progress?.({task:'vertical',done:1,total:1});
    }
    if((out.scan||[out]).some(p=>p.states.some(r=>r.energy<=0)))
      warnings.push('非正の励起エネルギーがあります。RHF 参照状態の安定性を再検討してください。該当線はスペクトルから除外しました。');
    return out;
  }
  globalThis.Excited=Object.freeze({run,space,spectrum,maxConfigurations:LIMIT});
})();
