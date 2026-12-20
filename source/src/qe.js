'use strict';
(()=>{
  const masses=[0,1.008,4.002602,6.94,9.0121831,10.81,12.011,14.007,15.999,18.998403,20.1797,22.989769,24.305,26.981538,28.085,30.973762,32.06,35.45,39.95];
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const num=v=>{const n=Number(String(v).replace(/[dD]/,'E'));check(Number.isFinite(n),'Invalid PWscf number');return n};
  const unit=.529177210544;
  const names=m=>[...new Set(m.atoms.map(a=>a.el))];
  const prefix='aether';
  function header(text,file){
    const tag=(text.match(/<PP_HEADER\b[^>]*>/i)||[])[0]||'';
    const get=k=>tag.match(new RegExp('\\b'+k+'\\s*=\\s*["\\x27]([^"\\x27]*)','i'))?.[1].trim();
    const el=get('element')||text.match(/^\s*([A-Z][a-z]?)\s+Element\b/m)?.[1];
    const wfc=Number(get('wfc_cutoff'))||Number(text.match(/cutoff for wavefunctions:\s*([\d.]+)/i)?.[1])||null;
    const rho=Number(get('rho_cutoff'))||Number(text.match(/cutoff for charge density:\s*([\d.]+)/i)?.[1])||null;
    check(Molecule.elements.indexOf(el)>0,'Check the UPF element in '+file);
    return {el,file,wfc,rho,type:get('pseudo_type')||'unknown',xc:get('functional')||''};
  }
  function options(m,values={}){
    check(Array.isArray(m?.atoms)&&m.atoms.length&&m.atoms.length<=256&&m.atoms.every(a=>Molecule.elements.indexOf(a?.el)>0&&[a.x,a.y,a.z].every(Number.isFinite)),'Invalid PWscf geometry.');
    const elements=names(m);
    const span=Math.max(...['x','y','z'].map(v=>{const xs=m.atoms.map(a=>a[v]);return Math.max(...xs)-Math.min(...xs)}));
    const o={task:values.qeTask||'scf',size:num(values.qeSize??Math.max(12,Math.ceil(span+10))),useCell:values.qeCell==='cell'||(!values.qeCell&&!!m.cell),
      ecut:num(values.qeCut??60),ratio:num(values.qeRatio??8),k:num(values.qeK??1),mix:num(values.qeMix??.4),threshold:num(values.qeThreshold??1e-8),
      steps:num(values.qeSteps??150),sweep:values.qeSweep||'single',occupation:values.qeOcc||'fixed',pseudo:{}};
    check(['scf','relax'].includes(o.task)&&['single','cut','k'].includes(o.sweep)&&['fixed','smearing'].includes(o.occupation),'Unsupported QE job type.');
    check(o.ecut>=5&&o.ecut<=500&&o.ratio>=4&&o.ratio<=16&&o.k>=1&&o.k<=32&&Number.isInteger(o.k),'Use 5–500 Ry, a density ratio of 4–16 and an integer k mesh from 1 to 32.');
    check(o.threshold>0&&o.threshold<=.001&&o.mix>0&&o.mix<=1&&Number.isInteger(o.steps)&&o.steps>0&&o.steps<=2000,'Check SCF threshold, mixing, and iteration limit.');
    if(!o.useCell)check(o.size>span+1&&o.size<=150,'Increase the molecular box to fit the structure.');
    else check(m.cell?.length===3&&m.cell.every(row=>Array.isArray(row)&&row.length===3&&row.every(Number.isFinite)),'A unit cell is required.');
    for(const el of elements){
      const value=values['qeFile'+el]||el+'.UPF';
      check(typeof value==='string'&&/^[\w][\w.+-]{0,94}\.upf$/i.test(value)&&!value.includes('..'),'Use a plain .UPF filename for '+el);
      o.pseudo[el]=value;
    }
    return o;
  }
  function render(m,o,retry=false){
    const elements=names(m),{atoms}=m;
    Molecule.parseXYZ(Molecule.toXYZ({atoms,name:'QE'}));
    const mult=m.multiplicity||1,e=Molecule.electrons(m);
    check(Number.isInteger(m.charge)&&Number.isInteger(mult)&&mult>0&&e>=mult-1&&(e-mult+1)%2===0,'Check charge and spin multiplicity.');
    const coord=['x','y','z'];
    const center=coord.map(k=>{const a=atoms.map(v=>v[k]);return (Math.max(...a)+Math.min(...a))/2});
    const cell=o.useCell?m.cell:coord.map((_,i)=>coord.map((_,j)=>i===j?o.size:0));
    const [a,b,c]=cell;
    const vol=a[0]*(b[1]*c[2]-c[1]*b[2])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-c[0]*b[1]);
    check(vol>.1&&vol<4e6,'Cell volume is invalid.');
    const lines=['&CONTROL'," calculation = '"+o.task+"',"," prefix = '"+prefix+"',"," pseudo_dir = './pseudo', outdir = './scratch',"," disk_io = 'low', tprnfor = .true.,",'/','&SYSTEM',
      ' ibrav = 0, nat = '+atoms.length+', ntyp = '+elements.length+',',
      ' ecutwfc = '+o.ecut+', ecutrho = '+Math.ceil(o.ecut*o.ratio)+', tot_charge = '+m.charge+',',
      o.occupation==='fixed'?" occupations = 'fixed',":" occupations = 'smearing', smearing = 'mv', degauss = 0.01,"];
    if(mult>1)lines.push(' nspin = 2, tot_magnetization = '+(mult-1)+',');
    lines.push('/','&ELECTRONS',' conv_thr = '+o.threshold+', mixing_beta = '+(retry?Math.min(.2,o.mix/2):o.mix)+', electron_maxstep = '+(retry?Math.max(o.steps*2,250):o.steps)+',');
    if(retry)lines.push(" diagonalization = 'cg',");
    lines.push('/');
    if(o.task==='relax')lines.push('&IONS'," ion_dynamics = 'bfgs',",'/');
    lines.push('ATOMIC_SPECIES',...elements.map(el=>el+' '+masses[Molecule.elements.indexOf(el)]+' '+o.pseudo[el]),'CELL_PARAMETERS angstrom',
      ...cell.map(r=>r.map(v=>v.toFixed(10)).join(' ')),'ATOMIC_POSITIONS angstrom',
      ...atoms.map(atom=>[atom.el,...coord.map((k,i)=>(o.useCell?atom[k]:atom[k]-center[i]+o.size/2).toFixed(12))].join(' ')));
    if(o.k===1)lines.push('K_POINTS gamma');else lines.push('K_POINTS automatic',[o.k,o.k,o.k,0,0,0].join(' '));
    return lines.join('\n')+'\n';
  }
  function plan(m,v){
    const o=options(m,v),seq=o.sweep==='k'?[0,1,2,3].map(i=>({...o,k:o.k+i})):o.sweep==='cut'?[1,1.2,1.4,1.6].map(q=>({...o,ecut:Math.ceil(o.ecut*q)})):[o];
    check(!seq.some(x=>x.k>32||x.ecut>500),'Reduce the start of the sweep.');
    check(seq.length===1||o.task==='scf','For convergence sweeps use SCF with fixed atomic positions.');
    return seq.map(x=>({options:x,text:render(m,x),retry:render(m,x,true)}));
  }
  // Map only controls exposed by the editor. Preserve the original deck separately.
  function setup(text) {
    const v={},clean=text.replace(/!.*$/gm,'');
    const number=k=>{const x=clean.match(new RegExp('\\b'+k+'\\s*=\\s*([-+\\d.eEdD]+)','i'));return x?num(x[1]):null};
    for(const [name,id] of Object.entries({ecutwfc:'qeCut',mixing_beta:'qeMix',conv_thr:'qeThreshold',electron_maxstep:'qeSteps'})){
      const x=number(name);if(x!==null)v[id]=String(x);
    }
    const rho=number('ecutrho');
    if(v.qeCut&&rho&&+v.qeCut>0)v.qeRatio=String(rho/Number(v.qeCut));
    const task=clean.match(/\bcalculation\s*=\s*['"](scf|relax)['"]/i);
    if(task)v.qeTask=task[1].toLowerCase();
    if(/\boccupations\s*=\s*['"]smearing['"]/i.test(clean))v.qeOcc='smearing';
    if(/^\s*CELL_PARAMETERS\b/im.test(clean))v.qeCell='cell';
    const mesh=clean.match(/^\s*K_POINTS\s*[({]?\s*automatic[)}]?\s+(\d+)\s+\1\s+\1\s+0\s+0\s+0\b/im);
    if(mesh)v.qeK=mesh[1];
    const block=clean.split(/^\s*ATOMIC_SPECIES\b/im)[1];
    if(block)for(const row of block.trim().split(/\r?\n/)){
      const parts=row.trim().split(/\s+/);
      if(!Molecule.elements.includes(parts[0])||!parts[0])break;
      if(/^[\w][\w.+-]{0,94}\.upf$/i.test(parts[2])&&!parts[2].includes('..'))v['qeFile'+parts[0]]=parts[2];
    }
    return v;
  }
  function parse(text,filename=''){
    const output=/Program\s+PWSCF|!\s+total energy\s*=/i.test(text);
    const lines=text.replace(/\r/g,'').split('\n'),atoms=[],frames=[],warnings=[];
    const number=(re,otherwise)=>{const m=text.match(re);return m?num(m[1]):otherwise};
    const na=number(/\bnat\s*=\s*(\d+)/i,number(/number of atoms\/cell\s*=\s*(\d+)/i,null));
    const alat=number(/lattice parameter \(alat\)\s*=\s*([0-9.eEdD+-]+)/i,0)*unit;
    let cell,energy=null,failed=false;
    function coords(raw,mode){
      if(/crystal/i.test(mode)){check(cell,'Missing unit cell');return [0,1,2].map(k=>raw.reduce((s,v,j)=>s+v*cell[j][k],0))}
      const sc=/angstrom/i.test(mode)?1:/bohr/i.test(mode)?unit:alat;
      check(sc>0,'An explicit length unit is required.');return raw.map(v=>v*sc);
    }
    for(let i=0;i<lines.length;i++){
      const line=lines[i],a=line.trim(),v=a.match(/^!\s+total energy\s*=\s*([-+.0-9eEdD]+)\s*Ry/i);
      if(v){energy=num(v[1])/2;if(frames.length)frames.at(-1).energy=energy}
      if(/convergence NOT achieved|Error in routine|maximum number of steps reached/i.test(a))failed=true;
      if(/^CELL_PARAMETERS\b/i.test(a)||/crystal axes:.*alat/i.test(a)){
        const sc=/angstrom/i.test(a)?1:/bohr/i.test(a)?unit:/alat\s*=/i.test(a)?num(a.split('=')[1].split(')')[0].trim())*unit:alat;
        if(sc>0)cell=[1,2,3].map(j=>lines[i+j].replace(/^.*=\s*\(/,'').replace(/\)/,'').trim().split(/\s+/).slice(0,3).map(x=>num(x)*sc));
      }
      const sites=/site n\..*positions.*alat/i.test(a);
      if(!sites&&!/^ATOMIC_POSITIONS\b/i.test(a))continue;
      const list=[];
      for(let j=i+1;j<lines.length;j++){
        const row=lines[j].trim(),bits=sites?row.match(/^\d+\s+([A-Za-z]+)\s+tau\(\s*\d+\)\s*=\s*\(\s*(\S+)\s+(\S+)\s+([^)\s]+)/)?.slice(1):row.split(/\s+/);
        if(!bits||bits.length<4||Molecule.elements.indexOf(bits[0])<1)break;
        const [x,y,z]=coords(bits.slice(1,4).map(num),a);
        list.push({el:bits[0],x,y,z});if(list.length===na)break;
      }
      if(!list.length||na&&list.length!==na)continue;
      const last=frames.at(-1);
      if(!last||last.atoms.length!==list.length||last.atoms.some((a,k)=>a.el!==list[k].el||Molecule.distance(a,list[k])>1e-5)){
        frames.push({atoms:list,energy:null});if(frames.length>250)frames.shift();
      }
    }
    check(frames.length,'PWscf coordinates are missing or incomplete.');
    atoms.push(...frames.at(-1).atoms);Molecule.parseXYZ(Molecule.toXYZ({name:'QE',atoms}));
    const done=output?/JOB DONE\./.test(text):null;
    if(output&&(!done||failed))warnings.push('Check the SCF log. The run did not finish cleanly.');
    if(!output)warnings.push('Only a subset of PWscf settings can be mapped. Review spin, occupations, k points, cell and UPF names against the original.');
    if(output)warnings.push('Check charge and multiplicity before transferring the final geometry.');
    const charge=number(/tot_charge\s*=\s*([+-]?\d+)/,0),multiplicity=number(/tot_magnetization\s*=\s*(\d+)/,0)+1;
    const cutoff=number(/(?:ecutwfc|kinetic-energy cutoff)\s*=\s*([\d.]+)/i,0);
    return {atoms,cell,charge,multiplicity,method:'PWscf',basis:cutoff+' Ry',warnings,format:output?'qe-output':'qe-input',
      energy:output&&!failed&&done?frames.at(-1).energy:null,trajectory:frames,frequencies:[],terminated:done,converged:output?!!done&&!failed&&frames.at(-1).energy!=null:null};
  }
  globalThis.QE=Object.freeze({header,setup,options,plan,parse,names});
})();
