// Coaching only. The normal editors, workers and result views own every calculation.
(()=>{
const isomerCopy={
  'en':[
    ["Draw two structures","Calculate both","Compare side by side"],
    "Run the calculation. Check which atoms bond to oxygen.",
    "In dimethyl ether, oxygen links two carbon atoms.",
    "In ethanol, oxygen bonds to carbon and hydrogen.",
    "Draw C₂H₆O again and select ethanol.",
    "Choose Compare side by side to see both results.",
    "Rotate either structure to compare the bonds to oxygen.",
    "Compare the energies of the two drawn structures. No geometry optimization was performed.",
    "The atoms are the same, but the bonds differ. The bars show the calculated dipole moments.",
    "Select",
    "The structures or settings changed. Draw the pair again for a consistent comparison."
  ],
  'ja':[
    ["2つの構造を描く","それぞれを計算する","並べて比較する"],
    "右下の「計算を実行」を押します。酸素と結合する原子を確認します。",
    "ジメチルエーテルでは、酸素が2つの炭素をつなぎます。",
    "エタノールでは、酸素が炭素と水素に結合します。",
    "もう一度 C₂H₆O を描き、エタノールを選びます。",
    "「並べて比較」を押して2つの計算結果を開きます。",
    "片方をドラッグすると両方が回転します。酸素の両隣の違いを確認します。",
    "描いた構造での全エネルギーの差です。構造最適化はしていません。",
    "同じ種類・数の原子でも、結合の仕方が異なります。棒の長さは計算した双極子モーメントの大きさです。",
    "次の項目を選びます。",
    "構造か計算条件が変わったため、同じ条件で比較できるよう、最初から描き直します。"
  ],
  'ko':[
    ["두 구조 그리기","각각 계산하기","나란히 비교하기"],
    "계산을 실행하고 산소와 결합한 원자를 확인합니다.",
    "다이메틸 에터에서는 산소가 두 탄소를 연결합니다.",
    "에탄올에서는 산소가 탄소와 수소에 결합합니다.",
    "C₂H₆O를 다시 그리고 에탄올을 선택합니다.",
    "나란히 비교를 눌러 두 계산 결과를 엽니다.",
    "한 구조를 회전해 산소와 결합한 원자를 비교합니다.",
    "그린 구조의 전체 에너지 차이입니다. 구조 최적화는 하지 않았습니다.",
    "원자는 같지만 결합이 다릅니다. 막대는 계산한 쌍극자 모멘트의 크기입니다.",
    "선택",
    "구조나 계산 조건이 달라졌습니다. 같은 조건에서 비교하기 위해 처음부터 다시 그립니다."
  ],
  'zh':[
    ["绘制两种结构","分别计算","并排比较"],
    "运行计算，查看氧连接了哪些原子。",
    "在二甲醚中，氧连接两个碳。",
    "在乙醇中，氧连接一个碳和一个氢。",
    "重新绘制 C₂H₆O，选择乙醇。",
    "选择并排比较，查看两项结果。",
    "拖动一个结构可同时旋转两个分子，比较氧连接的原子。",
    "这里显示所绘结构的总能量差，未经几何优化。",
    "原子相同，但连接方式不同。条形长度表示计算所得的偶极矩大小。",
    "选择",
    "结构或条件已更改。请重新绘制，以便在相同条件下比较。"
  ],
  'zh-TW':[
    ["繪製兩種結構","分別計算","並排比較"],
    "執行計算，查看氧連接了哪些原子。",
    "在二甲醚中，氧連接兩個碳。",
    "在乙醇中，氧連接一個碳和一個氫。",
    "重新繪製 C₂H₆O，選擇乙醇。",
    "選擇並排比較，檢視兩項結果。",
    "拖曳一個結構可同時旋轉兩個分子，比較氧連接的原子。",
    "這裡顯示所繪結構的總能量差，未經幾何最佳化。",
    "原子相同，但連接方式不同。長條長度表示計算所得的偶極矩大小。",
    "選擇",
    "結構或條件已變更。請重新繪製，以便在相同條件下比較。"
  ],
  'de':[
    ["Zwei Strukturen zeichnen","Beide berechnen","Nebeneinander vergleichen"],
    "Starte die Berechnung. Prüfe, welche Atome an Sauerstoff gebunden sind.",
    "Im Dimethylether verbindet das Sauerstoffatom zwei Kohlenstoffatome.",
    "In Ethanol ist Sauerstoff an Kohlenstoff und Wasserstoff gebunden.",
    "Zeichne C₂H₆O erneut und wähle Ethanol.",
    "Öffne den direkten Vergleich beider Ergebnisse.",
    "Drehe eine Struktur, um die Bindungen am Sauerstoff zu vergleichen.",
    "Sieh dir die Energiedifferenz der gezeichneten Strukturen an. Ihre Geometrie wurde nicht optimiert.",
    "Dieselben Atome sind unterschiedlich verbunden. Die Balken zeigen die berechneten Dipolmomente.",
    "Auswählen",
    "Struktur oder Einstellungen haben sich geändert. Zeichne beide für einen Vergleich unter gleichen Bedingungen erneut."
  ],
  'fr':[
    ["Dessiner les structures","Calculer les deux","Comparer côte à côte"],
    "Lancez le calcul et repérez les atomes liés à l’oxygène.",
    "Dans l’éther diméthylique, l’oxygène relie deux carbones.",
    "Dans l’éthanol, l’oxygène est lié à un carbone et à un hydrogène.",
    "Dessinez à nouveau C₂H₆O et choisissez l’éthanol.",
    "Choisissez la comparaison côte à côte pour afficher les deux résultats.",
    "Faites tourner une structure pour comparer les liaisons de l’oxygène.",
    "Comparez les énergies des structures dessinées. Les géométries ne sont pas optimisées.",
    "Les atomes sont les mêmes, mais leurs liaisons changent. Les barres représentent les moments dipolaires calculés.",
    "Choisir",
    "La structure ou les paramètres ont changé. Redessinez les deux structures pour les comparer dans les mêmes conditions."
  ],
  'es':[
    ["Dibuja dos estructuras","Calcula ambas","Compara lado a lado"],
    "Ejecuta el cálculo y observa qué átomos se unen al oxígeno.",
    "En el dimetiléter, el oxígeno une dos carbonos.",
    "En el etanol, el oxígeno se une a un carbono y a un hidrógeno.",
    "Vuelve a dibujar C₂H₆O y elige etanol.",
    "Elige la comparación en paralelo para ver los dos resultados.",
    "Gira una estructura para comparar los enlaces del oxígeno.",
    "Compara las energías de las estructuras dibujadas. Las geometrías no se han optimizado.",
    "Los átomos son los mismos, pero sus enlaces cambian. Las barras representan los momentos dipolares calculados.",
    "Selecciona",
    "La estructura o los ajustes han cambiado. Dibuja de nuevo ambas estructuras para compararlas en las mismas condiciones."
  ],
  'ar':[
    ["رسم البنيتين","حساب كل منهما","مقارنة متجاورة"],
    "ابدأ الحساب ولاحظ الذرات المرتبطة بالأكسجين.",
    "في ثنائي ميثيل الإيثر يرتبط الأكسجين بذرتي كربون.",
    "في الإيثانول يرتبط الأكسجين بذرة كربون وذرة هيدروجين.",
    "ارسم C₂H₆O مجددًا واختر الإيثانول.",
    "اختر المقارنة جنبًا إلى جنب لعرض النتيجتين.",
    "أدر إحدى البنيتين لمقارنة روابط الأكسجين.",
    "قارن طاقتي البنيتين المرسومتين. لم تُحسَّن هندستهما.",
    "الذرات نفسها، لكن روابطها مختلفة. تمثّل الأعمدة عزوم ثنائي القطب المحسوبة.",
    "اختر",
    "تغيّرت البنية أو الإعدادات. ارسم البنيتين مجددًا للمقارنة بالشروط نفسها."
  ],
  'hi':[
    ["दो संरचनाएँ बनाएँ","दोनों की गणना करें","साथ रखकर तुलना करें"],
    "गणना शुरू करें और देखें कि ऑक्सीजन किन परमाणुओं से जुड़ी है।",
    "डाइमेथिल ईथर में ऑक्सीजन दो कार्बन परमाणुओं को जोड़ती है।",
    "एथेनॉल में ऑक्सीजन एक कार्बन और एक हाइड्रोजन से जुड़ी है।",
    "C₂H₆O फिर से बनाएँ और एथेनॉल चुनें।",
    "दोनों परिणाम साथ देखने के लिए तुलना का विकल्प चुनें।",
    "एक संरचना को घुमाकर ऑक्सीजन के बंधों की तुलना करें।",
    "बनाई गई संरचनाओं की ऊर्जा की तुलना करें। इनकी ज्यामिति अनुकूलित नहीं की गई है।",
    "परमाणु समान हैं, लेकिन उनके बंध अलग हैं। पट्टियाँ गणना से मिले द्विध्रुव आघूर्ण दिखाती हैं।",
    "चुनें",
    "संरचना या सेटिंग बदल गई है। समान परिस्थितियों में तुलना के लिए दोनों फिर से बनाएँ।"
  ]
};
globalThis.isomerLesson=code=>{
  const [steps,run,ether,ethanol,drawAgain,compare,rotate,difference,meaning,select,restart]=isomerCopy[code]||isomerCopy.en;
  return {steps,run,ether,ethanol,drawAgain,compare,rotate,difference,meaning,select,restart};
};
globalThis.molecularCoach=({key,cue,requireAction,menuStep,tr,live,conclude,draw,skipSave,isomerWords,previous})=>{
  const find=s=>document.querySelector(s);
  const read=tr('Read the result','結果を読む');
  const note=(el,msg,i,n,next)=>cue(el,msg,i,n,next,null,null,null,null,read);
  const choose=(selector,value,msg,i,n,next)=>{
    const node=find(selector);
    if(node.value!==value)return requireAction(node,msg,i,n,next,{event:'change',valid:()=>node.value===value});
    cue(node,msg,i,n,next);
  };
  function save(selector,png,result){
    const node=find(selector),alt=find(png);
    const finish=()=>conclude(typeof result==='function'?result():result,()=>save(selector,png,result));
    // Both download buttons keep their ordinary handlers.
    const saved=()=>{if(live())finish()};
    requireAction(node,tr('Save just this graph as SVG or PNG, or skip saving.','図だけを SVG または PNG で保存できます。保存しなくても進めます。'),2,2,finish,
      {chapter:read,skipSave:skipSave||tr('Skip saving','保存せず進む'),dispose:()=>alt.removeEventListener('click',saved)});
    alt.addEventListener('click',saved);
  }
  // Correlate the exact job started by the highlighted button, including
  // fast calculations which finish before the first animation frame.
  function run(selector,chart,msg,show,retry,kind='native'){
    const node=find(selector);
    let job,callback;
    const observe=({detail:v})=>{
      if(!job&&v.kind===kind&&v.status==='running'){job=v;return}
      if(!job||v.key!==job.key||v.status==='running')return;
      job=v;
      document.removeEventListener('aether-task',observe);
      if(callback)requestAnimationFrame(callback);
    };
    function result(){
      if(!live())return;
      if(!job||job.status==='failed'||job.status==='stopped'){
        if(find(selector))retry();else open();
        return;
      }
      const graph=find(chart);
      if(graph&&find('#panel[open]'))return show(graph);
      const card=find('.tdCard[data-key="'+job.key+'"]');
      const target=card?.querySelector(card.open?'.tdButtons .primary':'summary')||
        [...document.querySelectorAll('[data-action=taskPanel]')].find(b=>b.getClientRects().length);
      if(target)requireAction(target,tr('Open the result in Tasks. Job ','タスクで結果を開きます。番号 ')+job.id,1,1,result);
    }
    const arm=()=>document.addEventListener('aether-task',observe);
    requireAction(node,msg,3,3,()=>{
      if(job?.status!=='running')return result();
      callback=result;
      const tab=[...document.querySelectorAll('[data-action=taskPanel]')].find(b=>b.getClientRects().length);
      if(!tab)return;
      cue(tab,tr('You can keep working while this task runs. The guide will continue with its result.','計算中も作業できます。結果が出たら案内を続けます。'),1,1,null,null,null,null,null,tr('Tasks','タスク'),null,true);
      tab.classList.remove('tutorialTarget');
    },{dispose:()=>{
      node.removeEventListener('click',arm,true);
      // Delegated menu actions start after the button's own listeners.
      if(!job)requestAnimationFrame(()=>{if(!job)document.removeEventListener('aether-task',observe)});
    }});
    node.addEventListener('click',arm,true);
  }
  function spectra(){
    const input=find('#xpValues'),drawer=input.closest('details');
    function inspect(plot){
      const score=find('#xpScore');
      const summary=()=>{
        const d=score.dataset;
        return {
          value:+d.matched?Number(d.largestOffset).toFixed(2)+' cm⁻¹':tr('No matches','一致なし'),
          message:+d.matched?tr('Largest absolute shift among matched peaks. Input position ','対応する山のうち最もずれが大きいのは、入力した ')+d.peak+' cm⁻¹'+tr('.',' の山です。'):
            tr('No calculated line is within the matching tolerance.','設定した範囲では、対応する山が見つかりませんでした。'),
          detail:d.matched+' / '+d.observed+tr(' peaks matched. Practice readings illustrate the method.',' 件が対応しました。読み方を練習するための入力です。')
        };
      };
      note(plot,tr('Compare the two sets of lines. A horizontal gap means their peak positions differ.','2組の線を見比べます。左右に離れているほど、吸収する位置のずれが大きくなります。'),1,2,()=>{
        note(find('#xpHits'),tr('Δ shows each difference. An unmatched peak has a dash and is excluded.','Δ が山ごとのずれです。横棒だけの山には対応がなく、比較から外れます。'),2,2,()=>{
          choose('#xpLayers','both',tr('Choose With reference so that both spectra are included in the figure.','「参照との比較」を選ぶと両方のスペクトルを図に入れられます。'),1,2,
            ()=>save('#xpSVG','#xpPNG',summary));
        });
      });
    }
    const calculate=()=>choose('#xpProperty','IR',tr('Select Optimize + IR. First find a stable shape, then calculate its vibrations.','「構造最適化 + IR」を選びます。形を安定させてから振動を調べます。'),2,3,()=>{
      run('#xpOne','#xpPlot',tr('Run the selected model to predict the peaks from your structure.','「選択した候補」を押し、描いた分子から山の位置を計算します。'),inspect,calculate,'study');
    });
    const addModel=()=>requireAction(find('#xpCurrent'),tr('Add Current model to compare the water you drew against the input.','「現在の構造」で、描いた水分子を比較候補に加えます。'),1,3,calculate);
    const enter=()=>{
      const count=()=>find('#xpObserved').querySelectorAll('option:not([value=""])').length;
      const n=count();
      requireAction(input,tr('Type three practice lines, one per row. Each is position,intensity. ','練習用の値を1組ずつ改行して入れます。「位置,強さ」の順です。')+'2174,1　4145,1　4395,1',
        2,3,()=>requireAction(find('#xpPaste'),tr('Choose Measured to import your three practice peaks.','「実測」で練習用の3本を取り込みます。'),3,3,()=>{
          if(count()>n)addModel();else enter();
        }),{event:'input',valid:()=>input.value.trim().split(/\r?\n/).length>=3&&input.value.trim().split(/\r?\n/).every(row=>/^\s*\d+(?:\.\d+)?\s*[,\t]\s*\d+(?:\.\d+)?\s*$/.test(row))});
    };
    choose('#xpKind','IR',tr('Select IR. Here you can compare peak positions with a calculation.','IR を選びます。吸収の山の位置を計算と比べます。'),1,3,()=>{
      choose('#xpType','sticks',tr('Choose Peak list to enter individual peaks.','入力形式に「Peak list」を選び、山を1つずつ入力します。'),2,3,()=>{
        if(drawer.open)enter();
        else requireAction(drawer.querySelector('summary'),tr('Open Paste values. For your own study you can also import a CSV file.','「数値の貼り付け」を開きます。実際の研究では CSV ファイルも使えます。'),1,3,enter);
      });
    });
  }
  function photo(){
    choose('#photoTask','vertical',tr('Select vertical excitation. Light can excite electrons before the atoms have time to move.','「垂直励起」を選びます。光を吸った直後、原子がまだ動かないうちの電子を調べます。'),1,3,()=>{
      choose('#photoSpin','singlet',tr('Select singlet to look for transitions that can absorb light.','「一重項」を選び、光を吸うときの電子の変化を調べます。'),2,3,()=>{
        run('#photoGo','#photoSpectrum',tr('Run CIS on this device to calculate the absorption spectrum.','「この端末で計算」を押して吸収スペクトルを求めます。'),graph=>{
          const d=graph.dataset,nm=Number(d.brightestNm).toFixed(2)+' nm';
          choose('#photoAxis','nm',tr('Set the horizontal axis to wavelength (nm). Shorter waves have higher energy.','横軸を「波長（nm）」にします。波が短いほど光のエネルギーが高くなります。'),1,2,()=>{
            if(!(Number(d.strength)>0))return note(graph,tr('No absorption was found among the states you calculated. Try more roots.','調べた範囲に吸収線がありません。計算する状態数を増やします。'),1,2,()=>{
              requireAction(find('#photoAgain'),tr('Change the settings.','「条件を変更」を押します。'),2,2,photo);
            });
            const result={value:nm,message:tr('This is the strongest absorption line among the calculated transitions.','計算した中で、光を最も強く吸収する線の波長です。'),
              detail:'CIS · '+d.roots+tr(' transitions. A larger basis can shift this prediction.',' 遷移。基底関数を増やすと予測値は変わります。')};
            note(graph,tr('The sticks show individual transitions. The strongest is at ','棒はそれぞれ電子の変化を表します。一番強い線は ')+nm+tr('.','。'),1,2,()=>save('#photoSVG','#photoPNG',result));
          });
        },photo);
      });
    });
  }
  function emission(){
    const pair=find('#photoPair'),co=[...pair.options].find(option=>
      option.value.split('-').map(i=>state.m.atoms[i].el).sort().join('')==='CO');
    if(!co)return cue(pair,tr('The scan needs a C–O bond. Draw C=O again.','C–O 結合が必要です。C=O をもう一度描いてください。'),1,1,()=>draw(key));
    choose('#photoTask','scan',tr('Choose excited-state distance scan. How does stretching a bond change the energy needed for light absorption?','「励起状態の距離スキャン」を選びます。結合を伸ばすと、必要な光のエネルギーは変わるでしょうか。'),1,3,()=>{
      choose('#photoPair',co.value,tr('Choose the C–O bond and check the range of distances below.','炭素 C と酸素 O を結ぶペアを選び、下の距離範囲を確認します。'),2,3,()=>{
        const start=()=>run('#photoGo','#photoTrace',tr('Calculate both energy curves at the chosen distances.','「この端末で計算」を押します。距離ごとにエネルギーを求めます。'),graph=>{
          const readGap=()=>{
            const d=graph.dataset;
            const result=()=>({
              value:Number(d.s1GapEv).toFixed(3)+' eV',
              message:tr('Vertical gap between the first excited state and the ground state at ','最初の励起状態と基底状態のエネルギー差。炭素と酸素の距離は ')+Number(d.distance).toFixed(3)+' Å',
              detail:tr('CIS · The nuclei stay fixed. This gap alone cannot predict whether light is emitted.','CIS · 原子核の位置を固定した値です。この差だけでは発光の有無は分かりません。')
            });
            requireAction(find('#photoFrame'),tr('Move the slider to choose a bond length. Watch how the molecule stretches.','つまみで結合の長さを選びます。分子が伸びる様子を見ます。'),1,2,()=>{
              note(graph,tr('Read the vertical distance from S₀ to S₁. At the selected bond length it is ','S₀ と S₁ の線の上下の差が重要です。今選んだ長さでは ')+result().value,1,2,
                ()=>save('#photoTraceSVG','#photoTracePNG',result));
            },{event:'input'});
          };
          choose('#photoState','0',tr('Select S1, the first excited state. S0 is the ground state.','最初の励起状態 S1 を選びます。S0 は元の状態です。'),1,2,readGap);
        },emission);
        if(find('#photoSpin').value==='singlet')start();
        else choose('#photoSpin','singlet',tr('Choose singlet for S₁.','S₁ を調べるので一重項を選びます。'),2,3,start);
      });
    });
  }
  function barrier(){
    choose('#pathTask','neb',tr('Choose CI-NEB. This searches for a path between two molecular shapes.','「CI-NEB」を選びます。2つの形をつなぐ道筋を探す計算です。'),1,3,()=>{
      requireAction(find('#pathDemo'),tr('Load the two ammonia geometries. Replace these XYZ coordinates with your own endpoints later, keeping atom order the same.','「例を読み込む」で反転前後のアンモニアを用意します。別の系では原子の順番をそろえた始点と終点の座標を使います。'),2,3,()=>{
        run('#pathRun','#pathChart',tr('Start the path calculation. The highest point between the ends gives an estimate of the barrier.','計算を実行します。両端をつなぐ道の一番高いところが、乗り越える山の高さの目安です。'),graph=>{
          const d=graph.dataset;
          const see=()=>requireAction(find('#pathFocus'),tr('Choose Key frame to see how the atoms line up at the peak.','「注目点」で山の上に移り、原子の並びを見ます。'),1,2,()=>{
            const result={
              value:Number(d.barrierKjMol).toFixed(2)+' kJ/mol',
              message:tr('Height of the path peak above the starting structure.','最初の形を基準にした山の高さです。'),
              detail:'CI-NEB · '+d.points+tr(' points. ',' 点。')+(d.converged==='true'?
                tr('This energy does not give a reaction rate on its own.','このエネルギーだけでは反応速度は分かりません。'):
                tr('The band did not converge. Treat this as a trial and increase the band steps.','経路は未収束です。暫定値なので、バンド反復を増やして再計算してください。'))
            };
            note(graph,tr('The horizontal axis follows the reaction. The rise from the left endpoint to the peak is the forward barrier.','横軸は反応の進み具合です。左端から頂上まで上がった分が、反応を妨げる壁の高さです。'),2,2,()=>conclude(result,see));
          });
          see();
        },barrier);
      });
    });
  }
  function dynamics(){
    choose('#mdPreset','current',tr('Use the current molecule. Each frame will show your water molecule a moment later.','「作業中の分子」を選びます。今描いた水分子の動きを追います。'),1,3,()=>{
      choose('#mdThermostat','nve',tr('Use NVE. With no heat bath, total energy should stay nearly constant.','NVE にします。外部と熱をやりとりしないので、全エネルギーはほぼ一定になるはずです。'),2,3,()=>{
        run('#mdStart','#mdGraph',tr('Run the trajectory on this device. Each step advances the atoms by one time interval.','「この端末で計算」を押します。時間を少しずつ進め、原子の位置を追います。'),graph=>{
          const d=graph.dataset,value=Number(d.maxError).toPrecision(3)+' kJ/mol';
          requireAction(find('#mdFrame'),tr('Move the slider to inspect different moments in the simulation.','つまみを動かし、別の時刻の水の形を確認します。'),1,2,()=>{
            choose('#mdPlot','error',tr('Choose energy change to check how much the total drifts.','「エネルギー変化」で全エネルギーのずれを調べます。'),1,2,()=>{
              const result={value,message:tr('Largest energy deviation during the trajectory.','計算中に生じた最大のエネルギーのずれです。'),
                detail:d.steps+' × '+d.dt+' fs · '+tr('Repeat with a shorter time step to test numerical accuracy.','時間刻みを短くして、ずれが減るか確認できます。')};
              note(graph,tr('The graph shows the difference from the starting energy. Closer to zero means less drift.','最初からのずれを示すグラフです。ゼロに近いほどエネルギーを保てています。'),1,2,()=>save('#mdSVG','#mdPNG',result));
            });
          },{event:'input'});
        },dynamics);
      });
    });
  }
  function curve(){
    choose('#scanMode','one',tr('Vary one distance. The two hydrogen atoms move closer together or farther apart.','「距離を1つ変える」を選びます。水素と水素を近づけたり離したりします。'),1,3,()=>{
      const n=find('#steps0');
      requireAction(n,tr('Try 11 points. More points reveal finer changes in energy between the two distances.','点数に 11 と入力します。点を増やすほど、始点から終点までの変化が細かく分かります。'),2,3,()=>{
        run('[data-action=scanGo]','#scanChart',tr('Run the scan. Each distance needs a new energy calculation.','「実行」を押します。各距離でエネルギーを計算します。'),graph=>{
          const d=graph.dataset,value=d.minimum+' Å';
          const result={value,message:tr('Lowest energy among the distances calculated.','計算した点の中で最もエネルギーが低い間隔です。'),
            detail:d.valid+' / '+d.count+tr(' points converged. ',' 点が収束。')+(d.boundary==='true'?tr('Extend the range to locate the minimum.','端にあるので範囲を広げて再確認します。'):tr('Sample more closely around the dip to refine the distance.','谷の周りを細かく計算すると間隔を絞れます。'))};
          note(graph,tr('Follow the curve down to its lowest point. Read the distance below it.','曲線の一番低い点から真下に進み、横軸で水素の間隔を読みます。'),1,2,()=>save('[data-action=scanSVG]','[data-action=scanImage]',result));
        },curve);
      },{event:'input',valid:()=>n.checkValidity()&&n.valueAsNumber>=2});
    });
  }
  function isomer(){
    const first=key==='ether',label=first?'CH₃–O–CH₃':'CH₃–CH₂–OH',m=state.m,t=isomerWords;
    const fingerprint=x=>JSON.stringify([x.atoms,x.links,x.charge,x.multiplicity,x.basisSet,x.tuning]);
    const stamp=fingerprint(m);
    const oxygen=m.atoms.findIndex(a=>a.el==='O');
    const neighbors=(m.links||[]).filter(([a,b])=>a===oxygen||b===oxygen)
      .map(([a,b])=>m.atoms[a===oxygen?b:a].el).sort().join('');
    const restart=()=>note(find('#panel[open] #compNote')||find('#condition'),t.restart,1,1,()=>{
      if(find('#panel[open] #compNote'))find('#panel').close();
      draw('ether');
    });
    const valid=()=>state.m===m&&fingerprint(m)===stamp&&state.method==='rhf'&&
      (m.basisSet||'sto-3g').toLowerCase()==='sto-3g'&&m.charge===0&&(m.multiplicity||1)===1&&
      m.atoms.map(a=>a.el).sort().join('')==='CCHHHHHHO'&&neighbors===(first?'CC':'CH');
    if(!valid()||!first&&!previous)return restart();

    function compare(ethanol){
      if(!live())return;
      if(!valid()||state.result!==ethanol.result)return restart();
      // Compare's first row is the active molecule. Find the actual ether job
      // by geometry, settings and energy, even if another task finished between.
      let index;
      const difference=previous.energy-ethanol.energy;
      const delta='ΔE (CH₃–O–CH₃ − CH₃–CH₂–OH) = '+(difference>0?'+':'')+(difference*2625.49964).toFixed(3)+' kJ/mol';
      const rows=[ethanol,previous];
      function inspect(step=1){
        if(!live())return;
        if(!find('#panel[open] #comparePair'))return compare(ethanol);
        for(const [side,wanted] of [0,index+1].entries()){
          const select=find('#pick'+side);
          if(+select.value!==wanted){
            const choice=select.options[wanted];
            if(!choice)return restart();
            return requireAction(select,t.select+' '+choice.textContent,Math.min(step,2),2,()=>inspect(step),
              {event:'change',chapter:t.steps[2],valid:()=>+select.value===wanted});
          }
        }
        if(step===1)return cue(find('#comparePair'),t.rotate+' C–O–H / C–O–C',1,2,()=>inspect(2),null,null,null,null,t.steps[2]);
        if(step===2)return cue(find('#compNote'),delta+'\n'+t.difference,2,2,()=>inspect(3),null,null,null,null,t.steps[2]);
        conclude({value:'C₂H₆O',message:t.meaning,
          detail:[ethanol.method,...rows.map(v=>v.summary),delta,t.difference].join('\n'),
          bars:rows.map((v,i)=>[v.label,v.dipole,v.dipole.toFixed(3)+' D',i?'teal':'violet'])},()=>inspect(1));
      }
      menuStep('analysis','[data-action=compare]',t.compare,()=>{
        index=store.history.findIndex(h=>h.converged&&h.label===previous.method&&
          h.energy===previous.energy&&fingerprint(h.m)===previous.stamp);
        if(index<0)return restart();
        inspect();
      });
    }
    function done(){
      if(!live())return;
      if(!valid())return restart();
      if(state.busy)return requestAnimationFrame(done);
      const r=state.result;
      if(!r&&!state.failed)return runCalculation();
      if(!r?.converged||![r.energy,r.dipoleDebye].every(Number.isFinite)||r.method!==level()||
        (!first&&r.method!==previous.method))return restart();
      const summary=label+' · '+r.energy.toFixed(6)+' Ha';
      const record={label,stamp,summary,method:r.method,energy:r.energy,dipole:r.dipoleDebye};
      const next=()=>first?draw('ethanol',record):compare({...record,result:r});
      note(find('#energy'),summary+' · '+r.dipoleDebye.toFixed(3)+' D\n'+t[key]+(first?' '+t.drawAgain:''),2,2,next);
    }
    function runCalculation(){
      requireAction(find('#next'),t.run+' '+label,1,2,done,{chapter:t.steps[1]});
    }
    if(state.busy||state.result)done();else runCalculation();
  }
  const route={
    photo:['photo',tr('Choose Photochemistry / UV–Vis.','「光化学・UV-Vis」を押します。'),photo],
    emission:['photo',tr('Choose Photochemistry / UV–Vis.','「光化学・UV-Vis」を押します。'),emission],
    barrier:['pathways',tr('Choose TS · NEB · IRC.','「TS · NEB · IRC」を押します。'),barrier],
    dynamics:['md',tr('Choose MD to follow molecular motion.','「MD・分子動力学」を押します。'),dynamics],
    curve:['scan',tr('Choose Distance scan to draw the energy curve.','「距離スキャン・拘束」を押します。'),curve]
  }[key];
  function open(){
    if(key==='spectra')menuStep('analysis','[data-action=experiments]',tr('Open Experimental spectra.','「実験スペクトル」を開きます。'),spectra);
    else if(route)menuStep('calc','[data-action='+route[0]+']',route[1],route[2]);
    else isomer();
  }
  open();
};
})();
