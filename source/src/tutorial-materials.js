// Coach real workspace controls. All input, calculation and export belong to
// the same editors as an ordinary run, including after the guide is dismissed.
globalThis.materialsCoach=function({key,runStudy,cue,requireAction,tr,live,conclude,skipSave}){
  const node=s=>typeof s==='string'?document.querySelector(s):s;
  const choose=(selector,text,pos,count,done,opts={})=>{
    if(!live())return;
    const target=node(selector);
    if(target)requireAction(target,text,pos,count,done,opts);
  };
  const explain=(selector,text,pos,total,next)=>{
    if(!live())return;
    cue(node(selector),text,pos,total,next,null,null,null,null,tr('Read the result','結果を見る'));
  };
  function save(selector,text,total,result){
    const again=()=>save(selector,text,total,result);
    choose(selector,text,total,total,()=>conclude(result,again),{
      skipSave:skipSave||tr('Skip saving','保存せずに進む'),chapter:tr('Save','保存')
    });
  }
  if(key==='interface'){
    const start=()=>{
      if(node('#mat-mode').value==='interface')return substrate();
      choose('#mat-mode',tr('Choose Interface. We will put a thin crystal on a second crystal.','「界面」を選びます。土台の結晶にもう1枚の薄い結晶を重ねます。'),1,6,substrate,
        {event:'change',valid:()=>node('#mat-mode').value==='interface'});
    };
    const substrate=()=>{
      if(node('#mat-preset').value==='SrTiO3')return film();
      choose('#mat-preset',tr('Select SrTiO3 for the base. Its atoms repeat at a fixed spacing.','土台に SrTiO3 を選びます。原子が一定の間隔で並ぶ結晶です。'),2,6,film,{event:'change'});
    };
    const film=()=>{
      if(node('#mat-film').value==='LaAlO3')return fit();
      choose('#mat-film',tr('For the top layer, try LaAlO3. Its natural spacing is different.','薄膜には LaAlO3 を選んでみましょう。もとの原子の間隔が土台と違います。'),3,6,fit,{event:'change'});
    };
    const fit=()=>runStudy(node('#mat-match'),tr('Find a lattice match. Aether tests how many repeats of the two patterns fit together.','「格子整合を探索」を押します。上下の模様を何回ずつ繰り返すと重なるか調べます。'),4,6,()=>{
      if(!node('#mat-stats[data-matched="true"] > div:nth-child(6) strong'))return false;
      read();return true;
    });
    function read(){
      const strain=node('#mat-stats > div:nth-child(6) strong');
      if(!strain)return start();
      const film=node('#mat-film').value,base=node('#mat-preset').value;
      const result={value:strain.textContent,message:tr('The film stretches (+) or shrinks (−) by these amounts in the two directions.','薄膜が縦と横にこれだけ伸びます。マイナスは縮む向きです。'),
        detail:film+' / '+base+' · '+tr('Geometric match. Atomic forces are not included.','並び方を比べた結果です。原子の間に働く力は含みません。')};
      explain(strain,tr('Film strain gives the change in spacing along x and y. Zero means a perfect fit in that direction.','「薄膜ひずみ」は横と縦の間隔が何％変わるかを示します。0 ならぴったりです。'),5,6,
        ()=>save('#mat-cif',tr('CIF saves these crystal positions for another calculation.','CIF でこの結晶の原子の位置を保存できます。別の計算にも使えます。'),6,result));
    }
    return start();
  }
  if(key==='protein'){
    const select=()=>{
      const target=node('#prList [data-res="0"]');
      if(!target)return;
      choose(target,tr('Choose the first link in the chain. The list below updates to show its neighbors in space.','鎖の1番目を選びます。下に、空間で近くにある相手が並びます。'),2,5,contacts);
    };
    const contacts=()=>{
      // Pick a non-adjacent residue using the contacts computed by the viewer.
      const rows=[...document.querySelectorAll('#prContacts button')];
      const other=rows.find(b=>Number(b.querySelector('b').textContent.match(/(\d+)\D*$/)?.[1])>2);
      if(!other)return choose('#prRadius',tr('Increase the search distance to 6 Å.','周囲を探す距離を 6 Å に広げてください。'),3,5,contacts,{event:'change'});
      choose(other,tr('Choose this neighbor. Its number is far from 1, but folding brings the atoms close.','この相手を選びます。番号は離れていても、鎖が折りたたまれると近づきます。'),3,5,read);
    };
    function read(){
      const value=node('#prDistance').textContent;
      const detail='PDB 1CRN · '+node('#prA').textContent+' ↔ '+node('#prB').textContent;
      explain('#prDistance',tr('This is the gap between the two selected atoms. One Å is one ten-billionth of a meter.','選んだ原子どうしの距離です。1 Å は 1 メートルの100億分の1です。'),4,5,
        ()=>save('#prCSV',tr('Contacts CSV saves the nearby pairs and their distances.','接触 CSV で、近くの相手と距離を一覧にできます。'),5,
          {value,detail,message:tr('These atoms sit close together in the folded protein.','鎖の離れた場所にある原子が、折りたたまれて近づいています。')}));
    }
    const demo=node('#prDemo');
    return choose(demo,tr('Open 1CRN, a small protein. Each link in its chain has a number.','1CRN を開きます。小さなタンパク質です。鎖の一つ一つに番号があります。'),1,5,()=>{
      // Loading the local compressed coordinates is asynchronous.
      if(!demo.isConnected)return select();
      const observer=new MutationObserver(()=>{
        if(!live()||!demo.isConnected){
          observer.disconnect();
          if(live())select();
        }
      });
      observer.observe(document.getElementById('panel'),{childList:true,subtree:true});
    });
  }
  if(key==='pcet'){
    const start=()=>{
      if(node('#isoMode').value==='pcet')return distance();
      choose('#isoMode',tr('Choose PCET. This model compares ordinary hydrogen (H) to heavier hydrogen (D).','PCET を選びます。普通の水素（H）と重い水素（D）が移る速さを比べる模型です。'),1,5,distance,
        {event:'change',valid:()=>node('#isoMode').value==='pcet'});
    };
    const distance=()=>choose('#isodisplacementA',tr('Enter 0.30 for Δx, then press Enter or tap outside. This is how far the hydrogen moves, in Å.','水素が移る距離 Δx に 0.30 を入力し、Enter を押すか枠外をタップします。単位は Å です。'),2,5,run,
      {event:'change',valid:()=>!node('#isoRun').disabled});
    function run(){
      const button=node('#isoRun');
      let id;
      const track=e=>{if(!id&&e.detail.kind==='study'&&e.detail.status==='running')id=e.detail.key};
      document.addEventListener('aether-task',track);
      choose(button,tr('Run the calculation. It compares the transfer rates of H and D at your distance and nearby distances.','計算を実行します。指定した距離とその前後で、H と D の移る速さを比べます。'),3,5,()=>{
        const ready=()=>{
          const pane=node('#isoResult');
          if(!live())return;
          if(pane?.pcetResult)return read(pane.pcetResult);
          const task=node('.tdCard[data-key="'+id+'"]');
          if(!task?.getClientRects().length){
            const tab=[...document.querySelectorAll('[data-action=taskPanel]')].find(b=>b.getClientRects().length);
            return choose(tab,tr('Open Tasks for the result.','「タスク」で結果を確認します。'),3,5,ready);
          }
          if(task.dataset.status==='running'){
            const watch=e=>{
              if(e.detail.key!==id||e.detail.status==='running')return;
              document.removeEventListener('aether-task',watch);
              if(e.detail.ready)requestAnimationFrame(ready);
            };
            return document.addEventListener('aether-task',watch);
          }
          choose(task.querySelector(task.open?'.tdButtons .primary':'summary'),tr('Open the PCET result.','PCET の結果を開きます。'),3,5,ready);
        };
        ready();
      },{dispose:()=>document.removeEventListener('aether-task',track)});
    }
    function read({job,result}){
      const value=Number.isFinite(result.kie)?result.kie.toPrecision(4)+'×':'log₁₀ '+result.log10Kie.toPrecision(4);
      const message=result.converged?tr('This is the H transfer rate divided by the D rate in this model.','この模型で、水素（H）の移る速さを重水素（D）の速さで割った値です。'):
        tr('Check convergence by increasing Levels.','「準位数」を増やして計算をやり直し、結果が変わらないか確認してください。');
      const detail='PCET · Δx = '+job.pcet.displacementA+' Å · '+job.pcet.temperature+' K · '+tr('Harmonic model','調和振動モデル');
      explain('#isoResult h3',tr('Read kH / kD. Above 1, H transfers faster. The lines below show how changing the distance affects each rate.','kH / kD が 1 を超えると H の方が速く移ります。下の線で、距離ごとの変化も分かります。'),4,5,
        ()=>save('#isoSVG',tr('SVG saves the transfer rate graph. You can also finish without saving.','SVG で速度のグラフを保存できます。保存せずに終わっても構いません。'),5,{value,message,detail}));
    }
    return start();
  }
};
