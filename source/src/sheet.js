'use strict';
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const axes=['x','y','z'];
  const pretty=v=>String(Number(v.toFixed(9)));
  actions.sheet=()=>{
    if(view.locked)throw Error(t('Unlock the frame before editing.','構図の固定を解除してください。'));
    const m=state.m,selected=[...view.selected],values={...m.sheet};
    let links,ends=[];
    if(m.atoms.length>=4){
      try{
        links=Builder.validate(m.atoms,m.links||Molecule.bonds(m.atoms));
        ends=Builder.terminalBonds({atoms:m.atoms,links});
      }catch{/* The sheet also accepts coordinate sets without valid connectivity. */}
    }
    const choices=Object.fromEntries(ends.map(i=>[i,m.atoms[i].el+(i+1)]));
    const bend=ends.length&&m.atoms.length-ends.length>=3?
      '<details id="sheetBend" open><summary>'+t('Tilt a terminal bond','末端の結合を傾ける')+'</summary>'+
      '<div class="split">'+select(t('End atom','末端原子'),'sheetEnd',choices)+
      select(t('Opposite tilt','逆向きに傾ける原子'),'sheetOpposite',choices)+'</div>'+
      '<div class="split">'+field(t('Angle from the plane (°)','平面からの角度 (°)'),'sheetTilt',0,'number','min="-90" max="90" step="any" required')+
      '<button type="button" class="btn" id="sheetBendApply">'+t('Set tilt','傾きを設定')+'</button></div>'+
      '<p id="sheetBendInfo" role="status">'+t('Keep bond lengths and set the angle to the best-fit backbone plane. This replaces coordinates and formulas on the selected ends.',
        '結合の長さを保ち、分子の骨格に沿う平面から傾けます。選んだ末端の座標と数式を置き換えます。')+'</p></details>':'';
    let solved=m.atoms,focused;
    const table=m.atoms.map((a,i)=>'<tr><th>'+esc(a.el)+(i+1)+'</th>'+axes.map((k,j)=>{
      const cell=CellMath.key(i,j);
      return '<td><input data-cell="'+cell+'" aria-label="'+cell+'" autocomplete="off" spellcheck="false" maxlength="180" value="'+pretty(a[k])+'"></td>';
    }).join('')+'</tr>').join('');
    show(t('Coordinate sheet','座標シート'),'',bar(named()+'<small>Å · A = X　B = Y　C = Z</small>')+bend+
      '<label class="sheetFormula"><b id="cellKey">A1</b><span>ƒx</span><input id="cellEdit" maxlength="180" autocomplete="off" spellcheck="false" aria-label="Formula"></label>'+
      '<div class="sheetGrid" dir="ltr" translate="no"><table><thead><tr><th>#</th><th>A　X</th><th>B　Y</th><th>C　Z</th></tr></thead><tbody>'+table+'</tbody></table></div>'+
      '<div id="sheetHelp" class="small" role="status"></div>'+
      '<details><summary>'+t('Rotate coordinates','座標を回転')+'</summary><div class="split">'+
      select(t('Axis','軸'),'sheetAxis',{z:'Z',x:'X',y:'Y'})+field(t('Angle (°)','角度 (°)'),'sheetAngle','+60')+
      select(t('Center','回転中心'),'sheetCenter',{center:t('Centroid','幾何中心'),origin:'(0, 0, 0)',...(selected.length?{first:t('First selected atom','最初の選択原子')}:{})})+
      select(t('Apply to','対象'),'sheetScope',{...(selected.length?{selected:selected.length+t(' selected atoms',' 個の選択原子')}:{ }),all:t('All atoms','全原子')})+
      '</div><p>'+t('Rotation replaces formulas in the rotated cells with coordinates.','回転する原子の式を数値に変換します。')+'</p><button class="btn" id="sheetTurn">'+t('Rotate','回転')+'</button></details>'+
      bar('<button class="link" id="sheetCopy">'+t('Copy as TSV','表をコピー')+'</button><button class="btn primary" id="sheetApply">'+t('Apply coordinates','座標を反映')+'</button>'),true);
    const inputs=$$('[data-cell]'),edit=$('#cellEdit'),status=$('#sheetHelp'),apply=$('#sheetApply');
    const locate=k=>[Number(k.slice(1))-1,k.charCodeAt(0)-65];
    const current=(k,points=solved)=>{const [i,j]=locate(k);return points[i][axes[j]]};
    const selectCell=input=>{
      focused?.closest('td')?.classList.remove('focusCell');
      focused=input;const k=input.dataset.cell;
      input.closest('td').classList.add('focusCell');$('#cellKey').textContent=k;edit.value=values[k]??String(current(k));
    };
    function update(){
      try{
        solved=CellMath.solve(m.atoms,values);
        for(const node of inputs){
          const k=node.dataset.cell;node.title=values[k]||k;
          node.value=pretty(current(k));node.classList.toggle('hasEq',values[k]?.startsWith('=')||false);
        }
        Molecule.parseXYZ(Molecule.toXYZ({name:m.name,atoms:solved}));
        apply.disabled=false;status.classList.remove('danger');
        status.textContent=t('Paste a range from Excel or type +0.2, =A1+1.5 or =AVERAGE(A1:A3).','Excel の範囲を貼り付けるか、+0.2、=A1+1.5、=AVERAGE(A1:A3) などを入力します。');
      }catch(e){apply.disabled=true;status.textContent=e.message;status.classList.add('danger')}
    }
    function assign(k,raw){
      const text=raw.normalize('NFKC').trim(),old=current(k);
      values[k]=/^[+*/]/.test(text)?String(CellMath.value(text,old)):text.replace(/\bOLD\b/gi,'('+old+')');
    }
    function saveCell(node,raw){
      try{
        const k=node.dataset.cell;
        if(raw===pretty(current(k))&&node!==document.activeElement&&values[k]===undefined)return;
        assign(k,raw);update();
        if(focused===node)edit.value=values[k];
      }catch(e){status.textContent=e.message;apply.disabled=true}
    }
    inputs.forEach((node,index)=>{
      node.onfocus=()=>{selectCell(node);node.value=edit.value;node.select()};
      node.oninput=()=>{edit.value=node.value};
      node.onchange=()=>saveCell(node,node.value);
      node.onblur=()=>{if(!apply.disabled)node.value=pretty(current(node.dataset.cell))};
      node.onkeydown=e=>{
        if(e.key==='Escape'){e.preventDefault();node.value=values[node.dataset.cell]??String(current(node.dataset.cell));edit.value=node.value;node.blur()}
        const d={Enter:3,ArrowUp:-3,ArrowDown:3}[e.key];if(d){e.preventDefault();if(inputs[index+d])inputs[index+d].focus();else node.blur()}
      };
      node.onpaste=e=>{
        const text=e.clipboardData.getData('text/plain').replace(/\r/g,'').trimEnd();
        if(!/[\t\n]/.test(text))return;
        e.preventDefault();const old={...values};
        try{
          if(text.length>100000)throw Error('Range too large.');
          const [i,j]=locate(node.dataset.cell);
          text.split('\n').forEach((line,r)=>line.split('\t').forEach((v,c)=>{
            if(c+j>2||r+i>=m.atoms.length)throw Error('The pasted range is larger than the sheet.');
            assign(CellMath.key(i+r,j+c),v);
          }));
          CellMath.solve(m.atoms,values);update();selectCell(node);
        }catch(error){for(const k of Object.keys(values))delete values[k];Object.assign(values,old);update();status.textContent=error.message}
      };
    });
    edit.onchange=()=>saveCell(focused,edit.value);
    edit.onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();edit.blur()}};
    $('#sheetCopy').onclick=()=>copyText(solved.map(p=>axes.map(k=>p[k]).join('\t')).join('\n'));
    if(bend){
      const first=$('#sheetEnd'),second=$('#sheetOpposite'),angle=$('#sheetTilt'),info=$('#sheetBendInfo');
      const hint=info.textContent;
      const reset=()=>{info.textContent=hint;info.classList.remove('danger')};
      second.insertAdjacentHTML('afterbegin',opt('',t('None','なし')));
      first.value=String(selected.find(i=>ends.includes(i))??ends[0]);
      second.value='';
      first.onchange=()=>{
        for(const o of second.options)o.disabled=o.value===first.value;
        if(first.value===second.value)second.value='';
        reset();
      };
      first.onchange();second.onchange=angle.oninput=reset;
      $('#sheetBendApply').onclick=()=>{
        try{
          if(apply.disabled)throw Error(status.textContent);
          if(!angle.reportValidity())return;
          const a=+first.value,b=second.value===''?null:+second.value,theta=angle.valueAsNumber;
          const moved=Builder.tilt({atoms:solved,links},a,b,theta);
          const next={...values};
          for(const i of b===null?[a]:[a,b])axes.forEach((k,j)=>next[CellMath.key(i,j)]=String(moved[i][k]));
          const check=CellMath.solve(m.atoms,next);
          Molecule.parseXYZ(Molecule.toXYZ({name:m.name,atoms:check}));
          Object.assign(values,next);update();selectCell(focused);
          info.classList.remove('danger');
          info.textContent=choices[a]+' '+theta+'°'+(b===null?'':' · '+choices[b]+' '+(-theta)+'°')+
            t(' — Choose Apply coordinates to update the model.','　「座標を反映」で分子を更新します。');
        }catch(e){info.textContent=e.message;info.classList.add('danger')}
      };
    }
    $('#sheetTurn').onclick=()=>{
      try{
        if(apply.disabled)throw Error(status.textContent);
        const ids=$('#sheetScope').value==='all'?[]:selected;
        const center=$('#sheetCenter').value==='origin'?[0,0,0]:$('#sheetCenter').value==='first'?axes.map(k=>solved[selected[0]][k]):null;
        const moved=CellMath.rotate(solved,ids,$('#sheetAxis').value,CellMath.value($('#sheetAngle').value),center);
        moved.forEach((p,i)=>{if(!ids.length||ids.includes(i))axes.forEach((k,j)=>values[CellMath.key(i,j)]=String(p[k]))});
        update();selectCell(focused);
      }catch(e){status.textContent=e.message}
    };
    apply.onclick=()=>{
      update();if(apply.disabled)return;
      const formulas=Object.fromEntries(Object.entries(values).filter(([,v])=>v.startsWith('=')));
      try{mutate(mol=>{mol.atoms=solved;mol.sheet=CellMath.validate(formulas,solved);return selected});close();stashView()}
      catch(e){status.textContent=e.message}
    };
    update();selectCell(inputs[0]);
  };
  document.addEventListener('keydown',e=>{if(e.key==='Enter'&&e.target.id==='internal')actions.adjust()});
})();
