// Diagnostic structures in angstrom. Idealized and unrelaxed. These are inputs
// for comparing implementations at fixed geometry, not structural predictions.
'use strict';
require('../src/model.js');
require('../src/chem.js');
const structures=[];
const atom=(el,x=0,y=0,z=0)=>({el,x:+x.toFixed(7),y:+y.toFixed(7),z:+z.toFixed(7)});
function add(id,atoms,charge=0,multiplicity=1,group='polyatomic'){
  if(structures.some(m=>m.id===id))throw Error('Repeated ID '+id);
  const input={atoms,charge,multiplicity};
  if((Molecule.electrons(input)-multiplicity+1)%2)throw Error('Spin parity '+id);
  structures.push({id,group,input});
}
for(const {name,atoms} of Molecule.library)add(name,atoms,0,1,'workspace');
for(const [el,m] of Object.entries({H:2,He:1,Li:2,Be:1,B:2,C:3,N:4,O:3,F:2,Ne:1,Na:2,Mg:1,Ar:1}))
  add(el,[atom(el)],0,m,'atom');
for(const row of [
 'Li H 1.59','Be H 1.34 2','B H 1.23','C H 1.12 2','N H 1.04 3','O H .968 2','Na H 1.89',
 'Mg H 1.73 2','Al H 1.65','Si H 1.52 2','P H 1.42 3','S H 1.34 2','H Cl 1.27',
 'Li Li 2.67','Li F 1.56','Li Cl 2.02','Na F 1.93','Na Cl 2.36','Na Na 3.08',
 'C C 1.24','C N 1.17 2','C O 1.13','C F 1.27 2','N O 1.15 2','O O 1.21 3',
 'F F 1.42','Cl Cl 1.99','Cl F 1.63','B F 1.26','B Cl 1.72','B N 1.28 3',
 'Si O 1.51','C S 1.54','S O 1.48 3','S S 1.89 3','P P 1.89','N F 1.32 3',
 'O F 1.35 2','O Cl 1.57 2','He He 3.1','Ne Ne 3.2','Ar Ar 3.8'
]){
  const [a,b,r,m]=row.split(' ');
  add(a+b,[atom(a),atom(b,0,0,+r)],0,+m||1,'diatomic');
}
for(const row of [
 'H C N 1.07 1.16','H N C 1.00 1.18','O C S 1.16 1.56','S C S 1.55 1.55',
 'N N O 1.13 1.19','F Be F 1.38 1.38','H Be H 1.34 1.34','Cl Be Cl 1.80 1.80',
 'H Mg H 1.74 1.74','F Mg F 1.77 1.77','Cl Mg Cl 2.18 2.18',
 'H O H .957 .958 104.5 2 1','O N O 1.20 1.20 134 2','O S O 1.43 1.43 119',
 'O O O 1.28 1.28 117','H S H 1.34 1.34 92','F O F 1.41 1.41 103',
 'Cl O Cl 1.7 1.7 111','F S F 1.59 1.59 98','Cl S Cl 2.01 2.01 103',
 'H C H 1.08 1.08 134 3','H Si H 1.51 1.51 92','H O F .96 1.43 98',
 'H O Cl .97 1.69 103','H O O .97 1.34 104 2','H N O 1.05 1.21 109',
 'F N O 1.51 1.14 110','Cl N O 1.98 1.15 113','H N H 1.02 1.02 103 2',
 'O N O 1.24 1.24 115 1 -1','O N O 1.15 1.15 180 1 1','N N N 1.18 1.18 180 1 -1',
 'H F H 1.14 1.14 180 1 1','F H F 1.15 1.15 180 1 -1','F Li F 1.65 1.65 180 1 -1'
]){
  const [a,b,c,u,v,angle=180,m=1,q=0]=row.split(' '),t=angle*Math.PI/180;
  add(a+b+c+(q>0?'+':q<0?'-':''),[atom(a,+u),atom(b),atom(c,v*Math.cos(t),v*Math.sin(t))],+q,+m,'triatomic');
}
function three(el,r,z){
  return [0,1,2].map(i=>atom(el,r*Math.cos(i*2*Math.PI/3),r*Math.sin(i*2*Math.PI/3),z));
}
for(const row of [
 'B H 1.19 0','B F 1.31 0','B Cl 1.74 0','Al F 1.64 0','Al Cl 2.05 0',
 'C H 1.08 0 0 2','C H 1.09 0 1','C H 1.03 .35 -1','N F 1.27 .48',
 'N Cl 1.66 .58','N O 1.24 0 -1','P H 1.24 .68','P F 1.40 .68','P Cl 1.85 .85',
 'S O 1.43 0','O H .93 .32 1','C O 1.28 0 -2','Si H 1.39 .49 0 2'
]){
  const [a,b,r,z,q=0,m=1]=row.split(' ');
  add(a+b+'3'+(q>0?'+':q<0?q:''),[atom(a),...three(b,+r,+z)],+q,+m);
}
for(const row of ['N H 1.03 1','B H 1.22 -1','B F 1.39 -1','C F 1.32','C Cl 1.77','Si H 1.48','Si F 1.56','Si Cl 2.03','P H 1.42 1','S O 1.49 -2','Cl O 1.43 -1']){
  const [a,b,d,q=0]=row.split(' ');
  add(a+b+'4'+(q>0?'+':q<0?q:''),[atom(a),atom(b,0,0,+d),...three(b,d*Math.sqrt(8)/3,-d/3)],+q);
}
for(const [id,a,b,d,q,m] of [
  ['H2+','H','H',1.06,1,2],['OH-','O','H',.97,-1,1],['CN-','C','N',1.18,-1,1],
  ['O2-','O','O',1.32,-1,2],['NO+','N','O',1.06,1,1],['CO+','C','O',1.12,1,2],
  ['N2+','N','N',1.12,1,2],['HeH+','He','H',.78,1,1],['HCl+','H','Cl',1.32,1,2]
])add(id,[atom(a),atom(b,d)],q,m,'ion');
for(const el of ['F','Cl','Li','Na'])add(el+(['F','Cl'].includes(el)?'-':'+'),[atom(el)],['F','Cl'].includes(el)?-1:1,1,'ion');
const methyl=(el,z,direction=1)=>[atom(el,0,0,z),...three('H',1.025,z+.36*direction)];
add('CH3F',[...methyl('C',0),atom('F',0,0,-1.38)]);
add('CH3Cl',[...methyl('C',0),atom('Cl',0,0,-1.78)]);
add('Acetonitrile',[...methyl('C',0),atom('C',0,0,-1.46),atom('N',0,0,-2.62)]);
add('Acetylene',[atom('C'),atom('C',1.20),atom('H',-1.06),atom('H',2.26)]);
add('Ethane',[...methyl('C',0,-1),...methyl('C',1.54).map(a=>atom(a.el,-a.x,-a.y,a.z))]);
add('H2O2',[atom('H',-.24,.94),atom('O'),atom('O',1.46),atom('H',1.7,-.34,.88)]);
add('PF5',[atom('P'),...three('F',1.53,0),atom('F',0,0,-1.58),atom('F',0,0,1.58)]);
add('SF6',[atom('S'),...[-1.56,1.56].flatMap(d=>[atom('F',d),atom('F',0,d),atom('F',0,0,d)])]);
add('Water dimer',[atom('O'),atom('H',.96),atom('H',-.24,.93),atom('O',2.92),atom('H',3.51,.76),atom('H',3.51,-.76)],0,1,'complex');
add('HF dimer',[atom('F'),atom('H',.92),atom('F',2.73),atom('H',3.33,.7)],0,1,'complex');
add('Methane dimer',[...methyl('C',0,-1),atom('H',0,0,1.09),...methyl('C',4.2),atom('H',0,0,3.11)],0,1,'complex');
add('Formic acid',[atom('C'),atom('H',-1.06),atom('O',.63,1.04),atom('O',.7,-1.14),atom('H',1.64,-.91)]);
add('Formamide',[atom('C'),atom('H',-1.09),atom('O',.62,1.05),atom('N',.7,-1.14),atom('H',1.71,-1.11),atom('H',.21,-2.02)]);
add('Acetic acid',[...methyl('C',0),atom('C',0,0,-1.50),atom('O',1.06,0,-2.1),atom('O',-1.16,0,-2.17),atom('H',-.96,0,-3.11)]);
add('Acetone',[atom('C'),atom('O',0,0,1.22),...[-1,1].flatMap(d=>[atom('C',d*1.30,0,-.75),atom('H',d*1.14,0,-1.82),atom('H',d*1.91,.89,-.53),atom('H',d*1.91,-.89,-.53)])]);
const cases=[];
for(const {id,group,input} of structures){
  const bases=['sto-3g'];
  if(input.atoms.length<=3&&!input.atoms.some(a=>Molecule.elements.indexOf(a.el)>10))bases.push('6-31g');
  const methods=input.multiplicity===1?['rhf']:['uhf'];
  if(input.multiplicity>1&&input.atoms.length>=2&&Molecule.electrons(input)>input.multiplicity-1)methods.push('rohf');
  if(input.multiplicity===1 && input.atoms.length>1 && input.atoms.length<=4)methods.push('mp2');
  for(const basisSet of bases)for(const method of methods){
    if(method==='mp2'&&Chem.countBasis(input.atoms,basisSet)*2===Molecule.electrons(input))continue;
    cases.push({id,group,input:{...input,method,basisSet}});
  }
}
module.exports=cases;
