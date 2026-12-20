'use strict';
(()=>{
  function options(){
    return Object.fromEntries($$('#qeInputs :is(select,input)').filter(x=>x.type!=='file').map(x=>[x.id,x.value]));
  }
  let deck;
  function refreshQE(){
    const info=$('#qeInfo');info.textContent='';$('#qePreview').value='';deck=null;
    try{
      const values=options();
      const m=state.m;
      deck=QE.plan(m,values);$('#qePreview').value=deck[0].text;
      const entry=deck[0].options;
      info.textContent=deck.map(x=>x.options.ecut+' Ry · '+x.options.k+'³ k').join(' → ')+
        (entry.useCell?' · Check symmetry and the contents of the cell.':' · Periodic box. Check vacuum convergence.')+
        (m.charge?' Charged cells need extra validation.':'');
    }catch(e){info.textContent=e.message}
  }
  actions.qe=()=>{
    const m=state.m,o=QE.options(m);
    show('Quantum ESPRESSO · PWscf','',named()+'<div class="split" id="qeInputs">'+
      select('Calculation','qeTask',{scf:'SCF',relax:'Relax ions'})+select('Sweep','qeSweep',{single:'Single input',cut:'Cutoff · 4 points',k:'k mesh · 4 points'})+
      select('Unit cell','qeCell',m.cell?{cell:'Use loaded lattice',box:'Cubic box'}:{box:'Cubic box'})+
      field('Box edge (Å)','qeSize',o.size,'number','step="0.5"')+
      field('ecutwfc (Ry)','qeCut',o.ecut,'number')+field('ecutrho / ecutwfc','qeRatio',o.ratio,'number','step="0.5"')+
      field('k mesh (n × n × n)','qeK',o.k,'number')+select('Occupations','qeOcc',{fixed:'Fixed',smearing:'Cold smearing · 0.01 Ry'})+
      field('SCF threshold (Ry)','qeThreshold',o.threshold,'number','step="any"')+field('Mixing','qeMix',o.mix,'number','step="0.05"')+
      field('SCF iterations','qeSteps',o.steps,'number')+
      QE.names(m).map(el=>field(el+' · UPF','qeFile'+el,o.pseudo[el])).join('')+
      '</div><label>Read UPF recommendations<input id="chooseUPF" type="file" multiple accept=".upf"></label><p id="qeUPF">Use a consistent pseudopotential family. Check convergence before using a result.</p>'+
      '<div id="qeInfo" class="note"></div><textarea id="qePreview" class="mono" readonly rows="8"></textarea>'+
      bar(btn('qeInput','Save first input')+primary('bundle','Save plan · .aether'))+
      '<p>With the Kit, run <code>node bridge/qe.cjs case.aether --pw /path/to/pw.x --pseudo /path/to/upf --confirm</code> to execute the plan locally. UPF data is kept separate.</p>',true);
    $('#qeInputs').oninput=refreshQE;$('#qeInputs').onchange=refreshQE;
    $('#chooseUPF').onchange=async e=>{
      try{
        const files=Array.from(e.target.files),list=[];
        for(const f of files){
          const data=QE.header(await f.slice(0,65536).text(),f.name);
          if(!QE.names(m).includes(data.el))throw Error('Unneeded element '+data.el);
          list.push(data);
        }
        if(new Set(list.map(x=>x.xc).filter(Boolean)).size>1)throw Error('UPF functionals disagree.');
        for(const data of list)$('#qeFile'+data.el).value=data.file;
        if(list.length&&QE.names(m).every(el=>list.some(x=>x.el===el&&x.wfc&&x.rho))){
          const w=Math.ceil(Math.max(...list.map(x=>x.wfc)));
          $('#qeCut').value=w;$('#qeRatio').value=Math.max(4,Math.ceil(Math.max(...list.map(x=>x.rho))/w));
        }
        $('#qeUPF').textContent=list.map(x=>x.el+' '+x.type+' · '+(x.wfc||'?')+' / '+(x.rho||'?')+' Ry').join(' · ');
        refreshQE();captureConditions();save();
      }catch(err){notify(err.message)}
    };
    if(m.source?.format==='qe-input'&&sourceText()&&!store.conditions?.qe){
      const mapped=QE.setup(sourceText());
      for(const [key,value] of Object.entries(mapped)){
        const node=document.getElementById(key);
        if(node&&(node.tagName!=='SELECT'||Array.from(node.options).some(x=>x.value===value)))node.value=value;
      }
      $('#qeUPF').textContent='Mapped supported fields only. Review lattice, UPF names, occupations, spin, shifts and k mesh against the original file.';
    }
    restoreConditions('qe');refreshQE();
  };
  actions.qeInput=()=>{refreshQE();if(deck)download(state.m.name+'.pwi',deck[0].text)};
  actions.qeReport=r=>{
    if(!Array.isArray(r.points)||r.points.length>32||!r.points.length)throw Error('Invalid convergence report.');
    const pts=r.points;
    show('PWscf · Convergence','', '<div class="tableWrap"><table><tr><th>Ry</th><th>k</th><th>E (Ha)</th><th>|ΔE| (meV/atom)</th></tr>'+
      pts.map(p=>'<tr><td>'+num(p.cut,0)+'</td><td>'+num(p.k,0)+'</td><td>'+num(p.energy,8)+'</td><td>'+num(p.delta,6)+'</td></tr>').join('')+
      '</table></div><p>Inspect the last differences at a fixed geometry. A small change between two points is not proof of convergence.</p>'+bar(btn('diagnostics','Log diagnostics')+btn('qe','Edit settings')),true);
  };
})();
