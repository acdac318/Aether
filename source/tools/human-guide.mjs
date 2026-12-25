// Build the hand-illustrated guide with the site. No fonts or graphics are fetched at runtime.
import {readFileSync} from 'node:fs';
const locales=JSON.parse(readFileSync(new URL('./human-locales.json',import.meta.url),'utf8'));
const papers=JSON.parse(readFileSync(new URL('./tutorial-papers.json',import.meta.url),'utf8'));
// Reading connected to each topic. Some links describe underlying methods,
// not calculations reproduced in the browser. Keep titles as published.
const citationLabels={
  en:['Related paper','Copy citation','Copied','Select and copy the citation below.'],
  ja:['関連論文','引用をコピー','コピーしました','下の引用を選択してコピーしてください。'],
  ko:['관련 논문','인용 정보 복사','복사됨','아래 인용 정보를 선택하여 복사하세요.'],
  zh:['相关论文','复制引用','已复制','请选择并复制下方的引用。'],
  'zh-TW':['相關論文','複製引用','已複製','請選取並複製下方的引用。'],
  de:['Passender Artikel','Zitat kopieren','Kopiert','Den Eintrag unten auswählen und kopieren.'],
  fr:['Article associé','Copier la référence','Copié','Sélectionnez et copiez la référence ci-dessous.'],
  es:['Artículo relacionado','Copiar referencia','Copiado','Selecciona y copia la referencia de abajo.'],
  ar:['بحث ذو صلة','نسخ المرجع','تم النسخ','حدد المرجع أدناه وانسخه.'],
  hi:['संबंधित लेख','संदर्भ कॉपी करें','कॉपी किया गया','नीचे दिया गया संदर्भ चुनकर कॉपी करें।']
};
const kernelCopy=JSON.parse(readFileSync(new URL('./kernel-locales.json',import.meta.url),'utf8'));
const kernelData=JSON.parse(readFileSync(new URL('../examples/kernel-pes.json',import.meta.url),'utf8')).LiH.samples.map(s=>({r:s.r,reference:s.fixed+s.constant}));
const kernelPlot=kernelData.map(({r,reference})=>[20+(r-.5)*91,95-88*(reference-Math.min(...kernelData.map(s=>s.reference)))/(kernelData[0].reference-Math.min(...kernelData.map(s=>s.reference)))]);
// The preview highlights six samples. The lesson uses all 30 reference values.
const kernelPreview=[0,4,10,16,22,29];
const railLabels={
  en:['Previous','Next','Rotate','Source'],ja:['前へ','次へ','回転','出典'],ko:['이전','다음','회전','출처'],
  zh:['上一个','下一个','旋转','来源'],'zh-TW':['上一個','下一個','旋轉','來源'],ar:['السابق','التالي','تدوير','المصدر'],
  de:['Zurück','Weiter','Drehen','Quelle'],fr:['Précédent','Suivant','Faire pivoter','Source'],
  es:['Anterior','Siguiente','Girar','Fuente'],hi:['पिछला','अगला','घुमाएँ','स्रोत']
};
const ringCopy={
  "en": [
    "How does an orbital twist around the ring?",
    "Rotate the published electron-attachment wave. Draw your own C₁₃Cl₂ ring and calculate its filled and empty orbitals."
  ],
  "ja": [
    "輪を一周すると軌道はどうねじれる？",
    "論文の軌道を回してねじれ方を確認します。次に C₁₃Cl₂ の輪を描き、電子が入った軌道と空の軌道を計算します。"
  ],
  "ko": [
    "고리를 따라 궤도는 어떻게 꼬일까요?",
    "논문에서 전자 하나를 받을 때의 파동을 돌려 보세요. C₁₃Cl₂ 고리를 그리고 직접 궤도를 계산하세요."
  ],
  "zh": [
    "轨道沿着环怎样扭转？",
    "转动论文中分子接收一个电子时的波。再画出 C₁₃Cl₂，自己计算轨道。"
  ],
  "zh-TW": [
    "軌域沿著環怎樣扭轉？",
    "轉動論文中分子接受一個電子時的波。再畫出 C₁₃Cl₂，自己計算軌域。"
  ],
  "fr": [
    "Comment l’orbitale se tord-elle autour du cycle ?",
    "Faites tourner l’onde publiée, puis dessinez C₁₃Cl₂ et calculez ses orbitales."
  ],
  "de": [
    "Wie dreht sich das Orbital im Ring?",
    "Drehe die veröffentlichte Welle. Zeichne dann C₁₃Cl₂ und berechne die Orbitale selbst."
  ],
  "es": [
    "¿Cómo se retuerce el orbital en el anillo?",
    "Gira la onda publicada. Dibuja C₁₃Cl₂ y calcula sus orbitales."
  ],
  "ar": [
    "كيف يلتف المدار حول الحلقة؟",
    "أدر الموجة المنشورة، ثم ارسم حلقة C₁₃Cl₂ واحسب مداراتها."
  ],
  "hi": [
    "वलय के चारों ओर कक्षक कैसे मुड़ता है?",
    "प्रकाशित तरंग को घुमाएँ। फिर C₁₃Cl₂ बनाएँ और इसके कक्षकों की गणना करें।"
  ]
};
const escape=s=>s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
const pink='#d24195', mint='#65c5b8', lilac='#aaa4d5', dark='#2c2c40', tint='#d4d3e8';
const dot=(x,y,r,c)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"/>`;
const line=(d,c,w=4,extra='')=>`<path d="${d}" fill="none" stroke="${c}" stroke-width="${w}" stroke-linecap="round" stroke-linejoin="round" ${extra}/>`;
const shape=(d,c)=>`<path d="${d}" fill="${c}"/>`;
const group=(pos,s)=>`<g transform="${pos}">${s}</g>`;
const svg=(w,h,s)=>`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" aria-hidden="true" focusable="false">${s}</svg>`;
const txt=(x,y,s,size=17,c='currentColor')=>`<text x="${x}" y="${y}" font-size="${size}" fill="${c}" text-anchor="middle" font-weight="600">${s}</text>`;
const water=svg(420,254,
  line('M95 174L210 85L325 174',lilac,18)+
  [95,325].map(x=>dot(x,174,40,mint)+txt(x,183,'H',26,dark)).join('')+
  dot(210,85,58,pink)+txt(210,97,'O',36,'white'));
const journey=[
  line('M70 97L140 43L210 97',lilac,11)+dot(70,97,20,mint)+dot(210,97,20,mint)+dot(140,43,27,pink),
  line('M62 23Q140 181 218 23',lilac,7)+dot(140,102,13,mint),
  [49,94,100].map((h,i)=>line('M'+(88+i*52)+' 115v-'+h,[mint,lilac,pink][i],21)).join('')
].map(s=>svg(280,136,s));
const layers=svg(270,220,[dark,lilac,mint].map((color,i)=>group(`translate(0 ${101-42*i})`,shape('M23 49L135 3L247 49L135 95Z',color))).join('')+
  line('M102 64L135 50L168 64',dark,6)+dot(102,64,8,dark)+dot(168,64,8,dark)+dot(135,50,11,pink));

// Reproduce via Dynamics.run on the first step of QuickRun.parse('H2O/optfreq/mp2').
// These are Aether's harmonic results, not measured spectra. Planar xy components
// in atom order O, H, H. Reverse y in SVG and exaggerate each displacement.
export const waterModes=[
  [2169.83,0,.06611,.43137,-.52466,-.43137,-.52466],
  [4139.68,0,-.05122,.55673,.40652,-.55673,.40652],
  [4390.70,.06561,0,-.52071,-.43672,-.52071,.43672]
];
function modeGraphic([, ...mode]){
  const xyz=[[0,.03303],[-.758075,-.602775],[.758075,-.602775]];
  const position=(i,f)=>[120+83*xyz[i][0]+25*f*mode[i*2],40-83*xyz[i][1]-25*f*mode[2*i+1]];
  const move=(i,f,bond)=>{
    let [x,y]=position(bond?0:i,f);
    if(!bond)return `translate(${x.toFixed(2)}px,${y.toFixed(2)}px)`;
    const [a,b]=position(i,f),r=Math.atan2(b-y,a-x);
    return `translate(${x.toFixed(2)}px,${y.toFixed(2)}px) rotate(${r.toFixed(4)}rad) scaleX(${(Math.hypot(a-x,b-y)/82).toFixed(4)})`;
  };
  const animate=(i,bond)=>`<g class="hu-motion" style="--hu-a:${move(i,-1,bond)};--hu-b:${move(i,1,bond)};transform:${move(i,0,bond)}">${bond?line('M0 0H82',lilac,11):dot(0,0,i?18:26,i?mint:pink)}</g>`;
  const trail=[1,2].map(i=>line('M'+position(i,-1).join(' ')+'L'+position(i,1).join(' '),tint,36)).join('');
  return svg(240,136,`<g opacity=".45">${trail}</g>`+[1,2].map(i=>animate(i,true)).join('')+[1,2,0].map(i=>animate(i,false)).join(''));
}

// Adjacent valence and conduction energies in eV from examples/diamond-bands.json.
// Each line joins the nine computed samples at their reciprocal distances.
const diamondPath=[
  [0,10.16038,23.47255],[.38137,10.44713,23.07650],[.76274,11.27623,21.90071],
  [1.14411,12.44192,20.27478],[1.52548,13.13427,19.35987],[1.96585,11.81061,19.29738],
  [2.40622,8.85992,19.26556],[2.84659,7.22644,19.97560],[3.28696,6.67474,22.29677]
];
const bandPlot=svg(320,110,
  [0,4,8].map((j,i)=>txt(23+83*diamondPath[j][0],104,['L','Γ','X'][i],14)).join('')+
  [mint,pink].map((color,j)=>{
    const xy=diamondPath.map(v=>[23+83*v[0],110-4.2*v[j+1]]);
    return line('M'+xy.map(p=>p.join(' ')).join('L'),color,4)+dot(...xy[j?6:4],6,color);
  }).join(''));

const workspaceLanguages=JSON.parse(readFileSync(new URL('../src/languages.json',import.meta.url),'utf8'));
const japaneseMenu={
  Structure:'構造',Calculate:'計算',Results:'結果',Workflows:'ワークフロー',
  'Structure editor':'構造式エディター','Distance scan':'距離スキャン・拘束',
  'Photochemistry & UV-Vis':'光化学・UV-Vis','NEO · Quantum nuclei':'NEO · 量子核',
  'Experimental spectra':'実験スペクトル','Materials & interfaces':'材料・界面',
  'Protein viewer':'タンパク質','Molecular dynamics':'MD・分子動力学'
};
// Show paths with the same labels as the workspace, including any
// specialist commands which retain their English names.
const tools=[
 ['C₂H₆O','Structure','Structure editor','ether',
   line('M11 46L36 29L61 46',lilac,6)+dot(11,46,8,'currentColor')+dot(36,29,8,pink)+dot(61,46,8,'currentColor')],
 ['H₂','Calculate','Distance scan','curve',
   line('M8 11C19 97 37 26 64 26','currentColor',4)+dot(24,52,7,mint)],
 ['CH₂O','Calculate','Photochemistry & UV-Vis','photo',
   line('M14 18H58M14 54H58',lilac,5)+line('M36 55V17M28 26l8-9 8 9',pink,4)+dot(36,54,6,mint)],
 ['CH₂O','Calculate','Photochemistry & UV-Vis','emission',
   line('M7 18Q36 68 65 18',mint,4)+line('M7 38Q36 88 65 38',pink,4)+line('M36 33V62M30 55l6 7 6-7','currentColor',3)],
 ['H / D','Calculate','NEO · Quantum nuclei','isotope',
   dot(36,36,30,tint)+dot(36,36,22,lilac)+dot(36,36,13,dark)+dot(36,36,6,mint)],
 ['NH₃','Calculate','TS · NEB · IRC','barrier',
   line('M6 46C28 46 23 17 36 17S42 56 66 56','currentColor',4)+dot(36,17,7,pink)],
 ['IR','Results','Experimental spectra','spectra',
   line('M5 55H15L23 13L30 55H66',mint,4)+line('M6 49H20L28 24L37 49H44L50 32L57 49H66',pink,3)],
 ['SrTiO₃ / LaAlO₃','Workflows','Materials & interfaces','interface',
   [0,1,2,3].map(i=>[0,1,2].map(j=>dot(14+21*j+i%2*5,12+16*i,7,i<2?mint:lilac)).join('')).join('')],
 ['1CRN','Workflows','Protein viewer','protein',
   line('M8 48C35 67 68 11 46 13S5 36 34 48S66 45 59 31',lilac,9)+dot(8,48,7,pink)+dot(59,31,7,mint)],
 ['H₂O','Calculate','Molecular dynamics','dynamics',
   line('M8 41Q17 1 32 34T64 37',mint,4)+dot(10,36,8,pink)+dot(41,49,7,pink)+dot(60,44,5,pink)]
];
export function humanGuide(lang='en'){
  const strings=locales[lang]||locales.en;
  const menuText=lang==='ja'?japaneseMenu:workspaceLanguages[({zh:'zh-Hans','zh-TW':'zh-Hant'})[lang]||lang]||{};
  const action=name=>escape(menuText[name]||name);
  if(strings.length!==33+tools.length*2 || !strings.every(v=>typeof v==='string'&&v.trim()))throw Error('Incomplete guide for '+lang);
  const say=(en,ja,fallback)=>lang==='en'?escape(en):lang==='ja'?escape(ja):fallback;
  const [title,intro,overview,walk,heading,,,,demo,extend,how,learn,...copy]=strings.map(escape);
  const [related,copyLabel,copied,manual]=citationLabels[lang]||citationLabels.en;
  const [prev,next,rotate,credit]=railLabels[lang]||railLabels.en;
  const rail=(id,label,note='')=>`<section class="hu-rail" aria-labelledby="hu-${id}-label">
    <div class="hu-header"><h2 id="hu-${id}-label">${label}</h2>
      <div class="hu-buttons">${[prev,next].map((text,i)=>`<button type="button" data-shift="${i?1:-1}" aria-label="${text}" aria-controls="hu-${id}">${svg(24,24,line('M9 5l7 7-7 7','currentColor',2))}</button>`).join('')}</div>
    </div>
    ${note?`<p class="hu-overview">${note}</p>`:''}
    <div class="hu-frame"><div class="hu-strip hu-${id}" id="hu-${id}" tabindex="0" role="group" aria-labelledby="hu-${id}-label">`;
  const endRail='</div></div></section>';
  const source=id=>{
    const [title,doi,github,ja]=papers[id];
    const japanese=lang==='ja'&&ja;
    const label=escape(japanese||title);
    return `<div class="hu-source">
      <span class="hu-caption">${related}</span>
      <a class="hu-paper" dir="ltr" lang="${japanese?'ja':'en'}" href="https://doi.org/${doi}" target="_blank" rel="noopener noreferrer">${label}</a>
      <button type="button" class="hu-copy" aria-live="polite" data-copied="${copied}" aria-describedby="topic-${id}">${copyLabel}</button>
      ${github?`<a href="https://github.com/${github}" dir="ltr" target="_blank" rel="noopener noreferrer">GitHub</a>`:''}
      <label class="hu-manual" hidden>${manual}<textarea dir="ltr" rows="3" readonly></textarea></label>
    </div>`;
  };
  const example=run=>source(run)+(run==='diamond'?`<button type="button" disabled class="hu-try" data-desktop-only data-run="diamond" aria-describedby="topic-diamond">Desktop · PySCF</button>`:`<a class="hu-try" data-app href="./Aether.html#tutorial=${run}" aria-describedby="topic-${run}">${demo}</a>`);
  const steps=copy.splice(0,6);
  const [ringTitle,ringIntro]=(ringCopy[lang]||ringCopy.en).map(escape);
  const [modes,note,...labels]=copy.splice(2*tools.length,5);
  const [strengths,pcet,pcetNote,neo,neoNote,,,,bands,bandsNote]=copy.splice(2*tools.length);
  return `<div class="hu-lead"><div>
    <h2 id="topic-water">${title}</h2><p>${say('Type H2O to draw a water molecule. Run the calculation, watch its three kinds of vibration and save your graph.','H₂O と入力して水分子を描き、3種類の振動を計算します。必要に応じてグラフを保存できます。',intro)}</p>${example('water')}
  </div>${water}</div>
  ${rail('process',walk)}${journey.map((image,i)=>`<div><div class="hu-plate">${image}</div>
    <h3><bdi>0${i+1}</bdi> ${steps[i*2]}</h3><p>${steps[i*2+1]}</p></div>`).join('')}${endRail}
  ${rail('modes',modes,note)}${waterModes.map((mode,i)=>`<figure>${modeGraphic(mode)}
    <figcaption>${labels[i]}<bdi dir="ltr">${mode[0].toFixed(2)} cm⁻¹</bdi></figcaption></figure>`).join('')}${endRail}
  ${rail('strong',strengths,overview)}
    <div>
      <small dir="ltr">PCET · Web</small>
      <h3 id="topic-pcet">${pcet}</h3><p>${say('Replace ordinary hydrogen (H) with heavier hydrogen (D). Change the travel distance and compare the two rates.','水素の移動距離を変えて、水素（H）と重水素（D）の反応速度を比べます。',pcetNote)}</p>
      <figure dir="ltr">${svg(320,110,
        ['0.40 Å','0.30 Å'].map((a,i)=>group(`translate(0 ${30+i*45})`,
          txt(35,5,a,15)+line('M85 0h'+(i?50:170),i?mint:pink,13)+txt(i?170:290,5,i?'5.07':'17.18',16)
        )).join(''))}
        <figcaption>k<sub>H</sub> / k<sub>D</sub> · 298.15 K<span class="hu-sr"> · 0.40 Å = 17.18 · 0.30 Å = 5.07</span></figcaption>
      </figure>
      ${example('pcet')}
    </div>
    <div>
      <small dir="ltr">NEO-HF · Web</small>
      <h3 id="topic-neo">${neo}</h3><p>${neoNote}</p>
      <figure dir="ltr">${svg(320,110,line('M92 53h132',lilac,8)+dot(92,53,25,pink)+txt(92,59,'H',17,'white')+
        `<g opacity=".28">${dot(224,53,46,mint)}</g>`+dot(224,53,26,mint)+txt(224,59,'H',17,dark))}
        <figcaption>H₂ · NEO-HF</figcaption>
      </figure>
      ${example('neo')}
    </div>
    <div>
      <small dir="ltr">DFT · Desktop · PySCF</small>
      <h3 id="topic-diamond">${say('How big is the energy step?','電子が越える段差はどのくらい？',bands)}</h3><p>${say('To carry electricity in a diamond, a tiny particle called an electron must gain energy. Calculate the energy gap with PySCF on a connected desktop.','ダイヤモンドの中で電気を運ぶには、小さな粒「電子」がエネルギーの段差を越える必要があります。デスクトップ版の PySCF で段差の大きさを計算します。',bandsNote)}</p>
      <figure dir="ltr">${bandPlot}
        <figcaption>${say('Rough estimate','簡単な計算例','LDA/VWN · GTH-SZV')}<br>6.226 eV → 6.131 eV</figcaption>
      </figure>
      ${example('diamond')}
    </div>
    <div>
      <small dir="ltr">VQE · Web</small>
      <h3 id="topic-kernel">${say('Can you predict the missing dots?','隠した点を予測できる？',escape(kernelCopy[lang][0]))}</h3><p>${say('Use saved quantum states to predict missing energies. Compare the predictions with the hidden values.','保存した電子の状態を使って、隠した点のエネルギーを予想します。元の値と比較して予測の精度を確かめます。',escape(kernelCopy[lang][1]))}</p>
      <figure dir="ltr">${svg(320,110,line('M'+kernelPlot.map(p=>p.map(v=>v.toFixed(2)).join(' ')).join(' L'),'currentColor',2.25)+
         kernelPreview.map(i=>dot(...kernelPlot[i],5.2,pink)).join(''))}
        <figcaption>LiH · CAS(2,2) / STO-3G<br>0.5 – 3.5 Å</figcaption>
      </figure>
      ${example('kernel')}
    </div>
    <div>
      <small dir="ltr">AS-SQD · Web</small>
      <h3 id="topic-assqd">${say("Which electron arrangements matter?", "大切な電子の並びは？", escape(kernelCopy[lang][2]))}</h3><p>${say('Draw N₂ and design the circuit. Use its measurements to select electron arrangements and compute the energy.','窒素分子 N₂ を描き、量子回路を組み立てます。測定結果を手がかりに電子の並びを選んで、エネルギーを求めます。',escape(kernelCopy[lang][3]))}</p>
      <figure dir="ltr">${svg(320,110,
        line('M25 10Q54 140 118 81T295 30',mint,5)+dot(81,94,6,pink)+
        line('M169 78H246',lilac,7)+[169,246].map(x=>dot(x,78,19,pink)+txt(x,84,'N',15,'white')).join(''))}
        <figcaption>N₂ · ${say('Sketch of the energy curve','エネルギーの模式図','PES')}</figcaption>
      </figure>
      ${example('assqd')}
    </div>
    <div>
      <small dir="ltr">Dyson · RHF · Web</small>
      <h3 id="topic-mobius">${ringTitle}</h3>
      <p>${ringIntro}</p>
      <figure class="hu-ring">
        <div class="hu-dyson ovModel" data-model="ring" tabindex="0" role="group" aria-label="${rotate} · C₁₃Cl₂ · Dyson" aria-keyshortcuts="ArrowLeft ArrowRight ArrowUp ArrowDown Home"></div>
        <details class="hu-credit"><summary aria-label="${credit}">ⓘ</summary>
          <small dir="ltr"><a href="https://doi.org/10.5281/zenodo.15495263">I. Rončević, A. Baiardi &amp; F. Paschke</a> · <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a><br>attachment.cube · Aether isosurface ±0.012<br><a data-app href="./Aether.html#field=c13cl2-attachment">Aether 3D</a></small>
        </details>
      </figure>
      ${example('mobius')}
    </div>
  ${endRail}
  ${rail('tools',say('What would you like to try?','何を試してみたい？',heading))}
  ${tools.map(([system,menu,tool,run,art],i)=>`<div>
    <h3 id="topic-${run}"><span class="hu-tool-icon" aria-hidden="true">${svg(72,72,art)}</span><span><small dir="ltr">${system}</small>${copy[2*i]}</span></h3>
    <p>${copy[2*i+1]}</p>
    <small><bdi>${action(menu)}</bdi> ${lang==='ar'?'←':'→'} <bdi>${action(tool)}</bdi></small>
    ${example(run)}
  </div>`).join('')}${endRail}
  <div class="hu-out"><div><h2>${extend}</h2><p>${how}</p>
    <a data-guide href="./how-to-make-aether-package.html">${learn}</a></div>${layers}</div>`;
}
export const humanCSS=`
.human{font-size:17px;line-height:1.58;max-width:1120px;margin:auto;overflow-wrap:anywhere;text-align:start}
.human :is(h2,h3,p){margin:0;max-width:none}
.human svg{display:block;width:100%;height:auto}
.human h2{font-size:clamp(25px,3vw,37px);letter-spacing:-.027em;line-height:1.22;font-weight:600;margin-bottom:18px}
.human .hu-rail{margin-top:clamp(38px,5vw,62px)}
.human h3{font-size:21px;font-weight:600;line-height:1.32;letter-spacing:-.015em;margin:19px 0 10px}
.human h3 bdi{color:var(--sub);font-size:15px;vertical-align:2px;margin-inline-end:6px;letter-spacing:0}
.human p{color:var(--sub)}
.human .hu-lead,.human .hu-out{display:grid;gap:5%;align-items:center;grid-template-columns:1.2fr 1fr;padding:clamp(22px,4vw,54px);background:var(--surface);border-radius:20px}
.human .hu-out{grid-template-columns:2fr 1fr;margin:50px 0}
.human .hu-out svg{max-width:270px;justify-self:center}
.human a{color:var(--ink);text-decoration:underline;text-underline-offset:4px;font-weight:550}
.human .hu-lead a,.human .hu-out a{display:inline-block;margin-top:22px}
.human a[data-app]{display:inline-flex;align-items:center;justify-content:center;min-height:44px;background:#000;color:#fff;text-align:center;text-decoration:none;border-radius:10px;padding:10px 18px;font-size:16px;line-height:1.45}
.human .hu-overview{max-width:82ch;margin:-8px 0 26px}
.human .hu-sr{position:absolute;clip-path:inset(50%);width:1px;height:1px;overflow:hidden}
.human a:hover{opacity:.75}
.hu-header{display:flex;gap:16px;align-items:center;justify-content:space-between;margin-bottom:20px}
.hu-header h2{margin:0}
.hu-buttons{display:flex;gap:7px;flex:none}
.hu-buttons button{width:40px;height:40px;padding:10px;border-radius:50%}
.hu-buttons button:disabled{cursor:default;opacity:.4}
.hu-buttons [data-shift="-1"] svg,[dir=rtl] .hu-buttons [data-shift="1"] svg{transform:scaleX(-1)}
[dir=rtl] .hu-buttons [data-shift="-1"] svg{transform:none}
.hu-frame{position:relative;isolation:isolate}
.hu-frame::before,.hu-frame::after{content:'';position:absolute;inset-block:0;width:clamp(16px,2.1vw,26px);background:var(--aether-page);backdrop-filter:blur(6px);pointer-events:none;z-index:1}
@supports (background:color-mix(in srgb,white,transparent)){.hu-frame::before,.hu-frame::after{background:color-mix(in srgb,var(--aether-page) 68%,transparent)}}
.hu-frame::before{left:0;mask-image:linear-gradient(to right,#000,transparent)}
.hu-frame::after{right:0;mask-image:linear-gradient(to left,#000,transparent)}
.hu-rail:not(.hu-over-left) .hu-frame::before,.hu-rail:not(.hu-over-right) .hu-frame::after{opacity:0}
.hu-strip{display:grid;gap:16px;grid-auto-flow:column;grid-auto-columns:calc((100% - 32px)/3);overflow-x:auto;scroll-snap-type:x mandatory;overscroll-behavior-x:contain;scrollbar-width:none}
.hu-strip::-webkit-scrollbar{display:none}
.hu-strip>*{scroll-snap-align:start;min-width:0}
.hu-strip>:last-child{scroll-snap-align:end}
.hu-strip:focus-visible{outline-offset:1px}
.human .hu-plate{background:var(--surface);padding:15px;border-radius:14px}
.human .hu-plate svg{max-width:280px;margin:auto}
.human :is(.hu-strong,.hu-tools)>div{display:flex;flex-direction:column;align-items:start;background:var(--surface);padding:clamp(16px,2.1vw,26px);border-radius:16px}
.human .hu-tools h3{display:flex;align-items:center;gap:14px;margin:0 0 14px;width:100%}
.human .hu-tool-icon{width:62px;flex:none}
.human .hu-tools p{margin-bottom:14px}
.human .hu-tools>div>small{margin-top:auto}
@media(max-width:990px){.hu-strip{grid-auto-columns:calc((100% - 16px)/2)}}
@media(max-width:670px){.hu-strip{grid-auto-columns:min(90%,375px);gap:12px}.hu-buttons button{width:36px;height:36px;padding:8px}}
.human [id^="topic-"]{scroll-margin-top:90px}
.human .hu-source{display:flex;flex-wrap:wrap;align-items:center;gap:6px 14px;font-size:14px;line-height:1.5;margin:14px 0 16px;overflow-wrap:anywhere;max-width:100%}
.human .hu-source .hu-caption{color:var(--sub);font-size:13px}
.human .hu-source a{margin:0}
.human .hu-source .hu-paper{flex-basis:100%;line-height:1.56}
.human .hu-copy{font-size:14px;min-height:38px;padding:7px 12px;border:1px solid var(--muted);background-color:var(--aether-page);border-radius:8px}
.human .hu-copy:hover{background-color:var(--muted)}
.human .hu-manual{flex-basis:100%;min-width:0}
.human .hu-manual textarea{display:block;width:100%;margin-top:6px;background:var(--aether-page);border:1px solid var(--sub);color:var(--ink);font-size:16px;padding:7px;border-radius:5px}
.human .hu-strong .hu-source{margin-top:0}
.human .hu-lead .hu-try{margin-top:0}
.human .hu-strong h3{margin-top:4px}
.human .hu-strong p{flex:1}
.human .hu-strip .hu-try{margin-top:auto}
.human .hu-strong figure{text-align:center;margin:22px auto;width:100%;max-width:320px}
.human .hu-ring{position:relative}
.human .hu-credit{position:absolute;bottom:0;inset-inline-end:0;text-align:end}
.human .hu-credit summary{list-style:none;cursor:pointer;padding:5px;font-size:18px;color:var(--sub)}
.human .hu-credit summary::-webkit-details-marker{display:none}
.human .hu-credit small{background:var(--aether-page);border-radius:8px;padding:12px;text-align:start;line-height:1.7}
.human .hu-credit a[data-app]{margin-top:8px}
.ovModel canvas{display:block;width:100%;height:auto;max-width:490px;object-fit:contain;user-select:none}
.human .preview canvas{max-width:252px}
.human .hu-lead .preview canvas{max-width:425px}
.human .hu-dyson{background:transparent;touch-action:none;user-select:none;border-radius:12px;aspect-ratio:1.55}
.human .hu-tool-icon .preview{pointer-events:none!important;cursor:auto!important}
.human .hu-modes .preview canvas{max-width:230px;margin:0 auto 12px}
.human .hu-plate .preview canvas{max-width:220px}
@media(max-width:720px){.ovVisual .ovModel canvas{max-width:335px}}
.human .hu-strong figcaption{font-size:15px;min-height:3em}
.human .hu-modes figure{margin:0;text-align:center;background:var(--surface);border-radius:16px;padding:18px 12px 26px}
.human .hu-modes svg{max-width:230px;margin:0 auto 12px}
.human .hu-modes figcaption{font-weight:550;line-height:1.35}
.human .hu-modes bdi{display:block;color:var(--sub);font-weight:420;margin-top:5px;font-size:15px}
@keyframes humanVibration{from{transform:var(--hu-a)}to{transform:var(--hu-b)}}
@media(prefers-reduced-motion:no-preference){.human .hu-motion{animation:humanVibration 1.2s ease-in-out alternate infinite}}
.human small{font:400 14px/1.4 'Google Sans',system-ui,sans-serif;display:block;color:var(--sub);margin-block-end:4px}
.human:lang(ar) :is(h2,h3){line-height:1.6;letter-spacing:0}
@media(max-width:830px){
.human .hu-lead,.human .hu-out{gap:15px;grid-template-columns:1fr}
.human .hu-lead svg,.human .hu-out svg{grid-row:1;max-width:270px;justify-self:center}
.human .hu-out svg{max-width:175px}
}
`;
