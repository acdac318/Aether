// Guide links select a bundled exercise. No user-supplied structures, commands,
// parameters or destinations are evaluated. Desktop and worker jobs require a click.
;(()=>{
'use strict';
const exercises={
  mobius:[20,null,'C₁₃Cl₂ · Half-Möbius · Science'],
  assqd:[20,null,'AS-SQD · N₂'],
  kernel:[20,null,'LiH / BeH₂ · STO-3G · 0.5–3.5 Å · 30 × 2'],
  water:[0,'H2O/optfreq/mp2','H₂O · RHF/STO-3G · IR'],
  ether:[18,'C2H6O~1/rhf','CH₃–O–CH₃ · RHF/STO-3G'],
  ethanol:[18,'C2H6O~0/rhf','CH₃–CH₂–OH · RHF/STO-3G'],
  curve:[20,'H2/curve','H₂ · RHF'],
  photo:[22,'CH2O/photo','CH₂O · CIS'],
  emission:[24,'CH2O/rhf','CH₂O · RHF/CIS · STO-3G · S₁'],
  isotope:[26,'H2/rhf','H₂ · NEO-HF · H / D'],
  barrier:[28,'NH3/rhf','NH₃ · CI-NEB'],
  spectra:[30,'H2O/rhf','H₂O · IR · Δν / cm⁻¹'],
  interface:[32,'interface/SrTiO3/LaAlO3','SrTiO₃ / LaAlO₃'],
  protein:[34,'protein/demo','1CRN · PDB'],
  dynamics:[36,'H2O/md','H₂O · MD'],
  pcet:[44,null,'PCET · kH / kD'],
  diamond:[51,null,'C · LDA/VWN · GTH-SZV · GTH-PADE'],
  neo:[46,'H2/rhf','H₂ · NEO-HF']
};
const text=()=>{
  const code=interfaceLanguage==='zh-Hans'?'zh':interfaceLanguage==='zh-Hant'?'zh-TW':interfaceLanguage;
  return packageResources.tutorials[code]||packageResources.tutorials.en;
};
const ja=()=>interfaceLanguage==='ja';
const isomer=k=>k==='ether'||k==='ethanol';
const language=()=>({'zh-Hans':'zh','zh-Hant':'zh-TW'})[interfaceLanguage]||interfaceLanguage;
const topics={
 water:['How does a water molecule move?','水分子はどう動く？','Find three ways water vibrates. One changes the angle between the bonds. Two change their lengths.','水分子の動きを3種類見つけます。水素の間の角度が変わる動きが1つ、結合が伸び縮みする動きが2つあります。'],
 ether:['Same formula, different molecule','同じ化学式でも形が違う？','Check which atoms bond to oxygen. Calculate both isomers and compare their structures, energies and dipole moments.','酸素がどの原子とつながっているかを確認します。2つの異性体を計算し、構造、エネルギー、双極子モーメントを比較します。'],
 curve:['How far apart do two atoms sit?','水素の間隔はどこで決まる？','Move two hydrogen atoms apart. Look for the lowest point on the energy curve to find their preferred distance.','水素原子の間隔を変えて、エネルギーが最も低くなる距離を探します。'],
 photo:['Which light can a molecule absorb?','分子が吸収する光は？','Sunglasses block some kinds of light better than others. Test a tiny molecule to see which light it takes in most easily.','サングラスは通しやすい光と通しにくい光があります。小さな粒の集まり「分子」でも、どんな光を吸収しやすいか調べます。'],
 emission:['What light could come back out?','光が出るとしたら、どんな光？','A molecule can change shape after it takes in light. Calculate how the energy it could give back depends on its shape.','光を受け取った分子は、形が変わることがあります。もし光を出すなら、形によってどれだけのエネルギーを返せるか計算します。'],
 isotope:['What changes with heavier hydrogen?','水素が重くなるとどうなる？','Compare the spread of a hydrogen nucleus and its heavier isotope, deuterium, with the same bond length.','結合の長さは変えずに、水素と、より重い重水素の原子核がどのくらい広がるかを比べます。'],
 barrier:['How does ammonia turn inside out?','アンモニアはどう裏返る？','Compare the starting and ending shapes. The highest point along their path is a candidate for the reaction barrier.','傘のような形をしたアンモニアが裏返る前後を見ます。途中で最もエネルギーが高い形が、反応の山場の候補です。'],
 spectra:['Which peaks line up?','どの山がどれだけずれた？','Calculate water’s pattern of light absorption. Compare it with practice readings to find the biggest difference.','水がどんな光を吸収するか計算して、練習用の測定値とどこがいちばん違うか探します。'],
 interface:['Do two crystals fit together?','2つの結晶はぴったり重なる？','Build two crystal layers and check how much one must stretch to match the other.','2枚の結晶を重ねます。原子の並びをそろえるには、どのくらい伸ばす必要があるかを見ます。'],
 protein:['Which parts of a protein are close?','タンパク質のどことどこが近い？','Fold a string of beads. Beads far apart along the string can now touch. Find a close pair in a real protein.','ビーズのネックレスを折り曲げると、離れた玉どうしが近づきます。タンパク質の鎖でそんな組を探します。'],
 dynamics:['Watch water change over time','時間とともに水はどう動く？','Simulate short steps in time. Check whether the total energy stays nearly constant.','ほんの短い時間ごとに水の動きを計算し、全体のエネルギーが大きくずれていないか確認します。'],
 pcet:['Does heavier hydrogen move as easily?','重い水素も同じ速さで移動する？','Change one distance and compare how fast hydrogen and deuterium transfer in a simple model.','モデルの距離を1つ変えて、水素と重水素が移動する速さの比を比べます。'],
 diamond:['Why is it hard for diamond to carry electricity?','ダイヤモンドに電気が流れにくいのはなぜ？','To carry current, an electron needs enough energy to cross a gap. Calculate the smallest jump in a model of diamond.','電気を運ぶ粒「電子」が自由に動くには、エネルギーの段差を越える必要があります。ダイヤモンドのモデルでいちばん低い段差を計算します。'],
 neo:['Where is a hydrogen nucleus?','水素の原子核はどこにある？','Treat one nucleus as a cloud of probability. Learn to check that the cloud accounts for one particle.','片方の原子核を、存在する確率の広がりとして扱います。全体で原子核1個分になるかを確認します。']
};
topics.assqd=['How far apart do nitrogen atoms settle?', '窒素の2つの原子、どれくらい離れると安定する？',
  'Most of the air around you is nitrogen. Take one pair of nitrogen atoms. Try different ways to find their most stable spacing on a graph.',
  '空気の大部分は窒素。小さな粒が2つずつつながっています。粒の間隔を変えて、いちばん落ち着く場所をグラフで探します。'];
topics.kernel=['Can you predict the missing dots?','隠した点を予測できる？',
  'We have answers for 30 distances between atoms. Hide half of them, let the computer predict the missing answers, then check how close it got.',
  '小さな粒を引き離すときのエネルギーを30か所で調べました。半分の答えを隠して、コンピューターの予想と比べます。'];
topics.mobius=['How does an orbital twist around the ring?','輪を一周すると軌道はどうねじれる？','Turn the published C₁₃Cl₂ orbital in 3D, then draw your own ring and compute its orbitals.','論文の C₁₃Cl₂ の軌道を回して観察し、自分で作った輪の軌道も計算します。'];
const topic=key=>topics[isomer(key)?'ether':key];
const title=key=>key==='mobius'||['en','ja'].includes(language())?topic(key)[+ja()]:key==='assqd'?globalThis.kernelHeading(language())[2]:key==='kernel'?globalThis.kernelHeading(language())[0]:text()[exercises[key][0]];
const goal=key=>key==='mobius'||['en','ja'].includes(language())?topic(key)[2+Number(ja())]:key==='kernel'||key==='assqd'?globalThis.kernelHeading(language())[key==='kernel'?1:3]:text()[key==='water'?1:exercises[key][0]+1];
const number=key=>String(Object.keys(topics).indexOf(isomer(key)?'ether':key)+1).padStart(3,'0');
const desktopOnly=key=>key==='diamond'&&!globalThis.studyAPI?.ready();
const desktopLabel=()=>ja()?'Desktop 版で開いてください（PySCF が必要です）':'Open in Desktop with PySCF';
function openLesson(key){
  if(desktopOnly(key))return notify(desktopLabel());
  if(!Object.hasOwn(exercises,key))return;
  pendingTask=null;
  clearStep();globalThis.tutorialReport=null;
  if(panel.open)panel.close();
  if(inspector.open)inspector.close();
  id=active=key;practice=false;guided=true;
  if(!resume.isConnected)$('.playbar').append(resume);
  intro();
}
actions.learnWater=()=>openLesson('water');
actions.learnNitrogen=()=>openLesson('assqd');
actions.learnAll=()=>{
  const items=Object.keys(topics).map(key=>desktopOnly(key)?
    '<button type="button" disabled class="choice" data-desktop-only><b>'+esc(number(key)+' · '+title(key))+'</b><small>'+desktopLabel()+'</small></button>':choice('learnChoice','',
    number(key)+' · '+esc(title(key)),esc(exercises[key][2]),'data-lesson="'+key+'"'));
  show(ja()?'チュートリアル一覧':'All tutorials','','<div class="list" id="lessonLibrary" translate="no">'+items.join('')+'</div>');
};
actions.learnChoice=el=>openLesson(el.dataset.lesson);
const lessonSession=linkSession&&window===window.top&&location.hash.startsWith('#tutorial=');
let id=new URLSearchParams(location.hash.slice(1)).get('tutorial');
if(lessonSession)$('#brandLaunch')?.remove();
if(lessonSession&&!Object.hasOwn(exercises,id)){notify('Unknown tutorial.');return}
const set=(selector,value)=>{$(selector).value=value;$(selector).dispatchEvent(new Event('change',{bubbles:true}))};
let active=id;
const resume=document.createElement('button');
resume.id='tutorialResume';resume.type='button';resume.textContent=text()[48];resume.setAttribute('translate','no');
resume.onclick=()=>{
  if(liveCue)return liveCue.resume();
  guided=practice=true;
  resumePractice();
};
if(lessonSession)$('.playbar').append(resume);
const style=document.createElement('style');
style.textContent=`
.tutorialSources{display:flex;flex-wrap:wrap;gap:6px 12px;align-items:baseline;margin-top:8px;font-size:13px;line-height:1.55}
.tutorialSources a{color:inherit;text-underline-offset:3px;overflow-wrap:anywhere;white-space:normal;text-align:start}
/* The actual workspace stays mounted and visible behind both bookends. */
:is(#tutorialIntro,#tutorialConclusion)[open]{
  --sheet:transparent;--quiet:#505767;--track:#eff2f6;--ink:#171a21;--rim:#ffffffa8;
  --veil:transparent;--shadow:rgb(29 37 56/.15);
  margin:0;inset:0;width:100%;height:100dvh;max-width:none;max-height:none;overflow:auto;
  display:grid;grid-template-columns:minmax(0,1fr);justify-items:center;align-items:safe center;
  padding:24px 18px;background:var(--veil);-webkit-backdrop-filter:blur(13px);backdrop-filter:blur(13px);
  color:var(--ink);border-radius:0;text-align:center;animation:none}
:is(#tutorialIntro,#tutorialConclusion)::backdrop{background:transparent;backdrop-filter:none;animation:none}
/* Keep the workspace visible behind the black type, even over a black canvas. */
:root[data-theme=dark] :is(#tutorialIntro,#tutorialConclusion)[open]{
  --quiet:#353e4f;--track:rgb(255 255 255/.58);--ink:#121722;--sheet:rgb(255 255 255/.55);
  color:var(--ink);background:transparent;
  background-image:radial-gradient(ellipse at center,rgba(244,247,252,.89),rgba(234,239,247,.76))}
:is(#tutorialIntro,#tutorialConclusion) section{
  background:transparent;border:0;box-shadow:none;padding:clamp(22px,4vh,44px) clamp(18px,3.8vw,52px)}
#tutorialIntro[open]{padding-block:72px 28px}
#tutorialIntro #tutorialGuide{position:absolute;top:15px;left:18px;z-index:1;max-width:45vw;color:inherit;font-size:14px;height:40px;padding:8px 14px;border:0;border-radius:13px;box-shadow:none;background:var(--sheet)}
#tutorialIntro .aePick{position:absolute;right:18px;top:15px;max-width:45vw;z-index:1}
#tutorialIntro #tutorialGuide:hover{background:var(--track)}
#tutorialIntro section{display:flex;flex-direction:column;align-items:center;width:min(720px,100%);min-width:0}
#tutorialIntro img{width:clamp(54px,9vh,84px);height:auto;margin-bottom:20px}
#tutorialIntro section>bdi{font-size:14px;font-weight:650;letter-spacing:.18em;color:var(--quiet)}
#tutorialIntro h1{font-size:clamp(29px,4vw,48px);font-weight:600;line-height:1.26;letter-spacing:-.03em;margin:12px 0 18px;text-wrap:balance}
#tutorialIntro p{max-width:34em;margin:0 0 12px;font-size:clamp(16px,1.4vw,19px);color:var(--quiet);line-height:1.6;text-wrap:pretty}
#tutorialBubble{position:fixed;inset:auto;z-index:10000;overflow:visible;width:min(318px,calc(100vw - 24px));margin:0;padding:16px 18px;border:0;border-radius:17px;background:#1f2533;color:white;text-align:start;font:500 14px/1.6 "Google Sans",system-ui,sans-serif}
#tutorialBubble::before{content:"";position:absolute;display:block;width:15px;height:15px;background:inherit;transform:rotate(45deg)}
#tutorialBubble[data-side=top]::before{top:-7px;left:calc(var(--pinX) - 7px)}
#tutorialBubble[data-side=bottom]::before{bottom:-7px;left:calc(var(--pinX) - 7px)}
#tutorialBubble[data-side=left]::before{left:-7px;top:calc(var(--pinY) - 7px)}
#tutorialBubble[data-side=right]::before{right:-7px;top:calc(var(--pinY) - 7px)}
#tutorialBubble>div{display:flex;justify-content:space-between;align-items:center;gap:8px;font-size:13px;color:#e0e5f1}
#tutorialBubble p{color:white;line-height:1.65;font-size:15px;margin:10px 0 16px;max-height:34dvh;overflow:auto}
#tutorialBubble .tMove{justify-content:flex-end}
#tutorialBubble button{min-height:33px;padding:6px 12px;color:white}
#tutorialBubble button:not(.tAdvance,.tSkipSave):hover{background:#ffffff19}
#tutorialBubble :is(.tAdvance,.tSkipSave):is(:hover,:focus-visible){background:#edf4ff;color:#162338}
#tutorialBubble .tSkip{padding:0 2px;min-height:25px;font-size:12px;color:#dae0ee}
#tutorialBubble :is(.tAdvance,.tSkipSave){background:white;color:#1f2533;border-radius:18px}
#tutorialBubble button:focus-visible,#tutorialIntro button:focus-visible{outline:3px solid #73cabe}
.tutorialTarget{outline:3px solid var(--blue)!important;outline-offset:3px;border-radius:7px}
@media(prefers-reduced-motion:no-preference){#tutorialIntro section,#tutorialBubble{animation:tutorialIn .32s ease-out both}@keyframes tutorialIn{from{opacity:0;transform:translateY(7px)}to{opacity:1;transform:none}}}
#tutorialBubble{width:min(292px,calc(100vw - 24px));padding:12px 16px}
#tutorialBubble p{font-size:16px;line-height:1.5;margin:6px 0 12px}
#tutorialBubble .tMove{gap:12px}
#tutorialBubble .tChapter{font-size:12px;font-weight:600;letter-spacing:.03em;color:#a6eade;margin-inline-end:auto}
#tutorialBubble .tMove button{white-space:normal;line-height:1.35}
#tutorialConclusion[open]{--pink:#b92265;--violet:#6844b8;--teal:#006e6b}
#tutorialConclusion section{width:min(900px,100%);min-width:0;display:grid;justify-items:center;gap:14px}
#tutorialConclusion section>*{max-width:100%;min-width:0}
#tutorialConclusion .tKicker{display:flex;align-items:center;justify-content:center;gap:12px;color:var(--quiet);font-size:14px;letter-spacing:.1em;font-weight:600}
#tutorialConclusion .tKicker img{width:32px;height:32px}
#tutorialQuestion{font-size:clamp(17px,2vw,24px);font-weight:580;line-height:1.35;text-wrap:balance;overflow-wrap:anywhere}
#tutorialConclusion h1{font-size:clamp(38px,8.2vw,102px);font-weight:670;letter-spacing:-.04em;line-height:1.16;margin:0;text-wrap:balance;overflow-wrap:anywhere;white-space:pre-line}
#tutorialConclusion h1[data-short]{font-size:clamp(50px,14vw,116px)}
#tutorialConclusion h1[data-long]{font-size:clamp(30px,5.8vw,72px)}
@supports (background-clip:text){#tutorialConclusion h1{background:linear-gradient(108deg,var(--pink),var(--violet) 49%,var(--teal));background-clip:text;color:transparent}}
:root[data-theme=dark] #tutorialConclusion h1{background:none;color:var(--ink)}
@media(forced-colors:active){#tutorialConclusion h1{background:none;color:CanvasText}}
#tutorialConclusion p{font-size:clamp(19px,2.4vw,32px);max-width:32em;text-wrap:balance;line-height:1.45;margin:0;font-weight:550;color:inherit;line-break:strict}
#tutorialConclusion small{color:var(--quiet);font-size:clamp(14px,1.4vw,17px);line-height:1.65;max-width:44em;text-wrap:balance;white-space:pre-line}
#tutorialConclusion:lang(ja) :is(p,small){word-break:auto-phrase;overflow-wrap:anywhere}
#tutorialConclusion figure{display:grid;grid-template-columns:auto 1fr auto;align-items:center;gap:10px 14px;width:min(490px,100%);font-size:15px;margin:6px 0;font-variant-numeric:tabular-nums}
#tutorialConclusion figure:empty{display:none}
#tutorialConclusion figure span{text-align:start}
#tutorialConclusion figure b{text-align:end;font-weight:600}
#tutorialConclusion figure div{background:var(--track);height:10px;border-radius:8px;overflow:hidden}
#tutorialConclusion figure i{display:block;background:var(--bar);height:100%;border-radius:8px;transform-origin:left}
#tutorialConclusion nav{display:flex;align-items:center;justify-content:center;gap:10px;flex-wrap:wrap;margin-top:clamp(8px,2vh,30px)}
#tutorialConclusion button{border:0;min-height:48px;min-width:110px;border-radius:28px;background:var(--track);color:inherit;font-weight:580;font-size:16px;padding:12px 24px}
#tutorialConclusion .tAdvance{background:#161921;color:white}
:root[data-theme=dark] #tutorialConclusion .tAdvance{background:white;color:#161921}
#tutorialConclusion button:is(:hover,:focus-visible){opacity:.82}
#tutorialConclusion button:focus-visible{outline:3px solid var(--teal);outline-offset:3px}
@media(max-width:540px),(max-height:720px){
 :is(#tutorialIntro,#tutorialConclusion)[open]{padding-inline:10px}
 :is(#tutorialIntro,#tutorialConclusion) section{border-radius:21px;padding:18px 14px}
 #tutorialConclusion[open]{padding-block:10px}
 #tutorialConclusion section{gap:9px}
 #tutorialConclusion figure{font-size:13px;gap:8px}
 #tutorialConclusion nav{gap:8px;margin-top:8px}
 #tutorialConclusion button{min-width:96px}
 #tutorialConclusion .tKicker img{width:25px;height:25px}
 #tutorialConclusion p{font-size:clamp(17px,2.2vw,24px);line-height:1.37}
 #tutorialConclusion small{line-height:1.45}
}
@media(max-height:560px){#tutorialConclusion[open]{padding:16px}#tutorialConclusion section{gap:7px}#tutorialConclusion h1,#tutorialConclusion h1[data-short]{font-size:34px}}
@media(prefers-reduced-motion:no-preference){
 #tutorialConclusion[open]{animation:tutorialFade .2s ease-out both}
 #tutorialConclusion h1{animation:tutorialReveal .57s cubic-bezier(.16,.85,.25,1.17) both}
 #tutorialConclusion :is(p,small,figure,nav){animation:tutorialIn .4s .14s ease-out both}
 #tutorialConclusion figure i{animation:tutorialGrow .68s .15s ease-out both}
 @keyframes tutorialFade{from{opacity:0}}
 @keyframes tutorialReveal{from{opacity:0;transform:scale(.62) translateY(18px)}to{opacity:1;transform:none}}
 @keyframes tutorialGrow{from{transform:scaleX(0)}}
}
`;
style.textContent+=`
#tutorialIntro ol{display:flex;align-items:stretch;justify-content:center;flex-wrap:wrap;gap:6px;max-width:100%;margin:12px auto 22px;padding:0;list-style:none}
#tutorialIntro li{font-size:14px;letter-spacing:0;text-align:start;padding:13px 18px;font-weight:600;min-width:120px;background:var(--track);border-radius:12px;line-height:1.45}
#tutorialIntro li span{display:block;color:var(--quiet);font-size:12px;margin-bottom:3px}
#tutorialIntro #tutorialPractice{padding:16px 32px;min-height:54px;background:#18191c;color:white;border-radius:30px;font-weight:600;font-size:17px}
:root[data-theme=dark] #tutorialIntro #tutorialPractice{background:white;color:#161921}
#tutorialIntro[open] .tAdvance,#tutorialIntro[open] .tSkip{margin:4px 0 0;background:transparent;color:var(--quiet);padding:7px 15px;min-height:34px;font-size:14px}
#tutorialIntro[open] .tAdvance{margin-top:11px;font-weight:600}
#tutorialBubble.actionCue:not([data-paused]) .tMove:has(.tRecover:only-child){display:none}
#tutorialBubble.actionCue p{margin-bottom:4px}
#tutorialBubble:not([data-paused]) .tRecover,#tutorialBubble[data-paused] .tMove button:not(.tRecover){display:none}
#tutorialBubble[data-paused]::before{display:none}
#tutorialBubble[data-paused] .tRecover{background:#fff;color:#1f2533;border-radius:18px;font-weight:600}
#tutorialBubble[data-paused=aside]{pointer-events:none}
#tutorialBubble[data-paused=aside] .tSkip{pointer-events:auto}
#tutorialBubble[data-paused=aside] .tMove{display:none}
:root[data-theme=dark] #tutorialBubble{background:#f8f9fc;color:#141822;box-shadow:0 6px 26px #0004,0 1px 5px #0002}
:root[data-theme=dark] #tutorialBubble>div{color:#485166}
:root[data-theme=dark] #tutorialBubble :is(p,button){color:#141822}
:root[data-theme=dark] #tutorialBubble .tChapter{color:#07675f}
:root[data-theme=dark] #tutorialBubble .tSkip{color:#485166}
:root[data-theme=dark] #tutorialBubble button:hover{background:#e2e7ef}
:root[data-theme=dark] #tutorialBubble :is(.tAdvance,.tSkipSave,.tRecover){background:#1f2533;color:white}
:root[data-theme=dark] #tutorialBubble :is(.tAdvance,.tSkipSave,.tRecover):is(:hover,:focus-visible){background:#363e51;color:white}
:root[data-theme=dark] :is(#tutorialBubble,#tutorialIntro) button:focus-visible{outline-color:#00766b}
#panel .studyChoices{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(158px,100%),1fr));gap:7px}
#panel .studyChoices button{padding:10px 12px;min-height:45px}
@media(max-width:540px){
 #tutorialIntro[open] h1{font-size:24px;margin:6px 0 10px}
 #tutorialIntro[open] p{font-size:15px;line-height:1.5}
 #tutorialIntro[open] img{width:48px;margin-bottom:9px}
 #tutorialIntro ol{width:100%;flex-direction:column;gap:4px;margin:5px auto 15px}
 #tutorialIntro li{padding:7px 14px}
 #tutorialIntro li span{display:inline;margin-right:12px}
}`;
document.head.append(style);

const labels={
  en:['Start tutorial','Back','Next','Skip guide','Done','Goal','See the settings'],
  ja:['チュートリアルを始める','戻る','次へ','ガイドを終了','完了','ゴール','計算の準備へ'],
  ko:['시작','이전','다음','건너뛰기','완료','목표','설정 보기'],
  zh:['开始教程','上一步','下一步','跳过','完成','目标','查看设置'],
  'zh-TW':['開始教學','上一步','下一步','略過','完成','目標','查看設定'],
  de:['Starten','Zurück','Weiter','Überspringen','Fertig','Ziel','Einstellungen'],
  fr:['Commencer','Retour','Suivant','Passer','Terminer','Objectif','Réglages'],
  es:['Empezar','Atrás','Siguiente','Omitir','Listo','Objetivo','Ver ajustes'],
  ar:['ابدأ','رجوع','التالي','تخطي','تم','الهدف','عرض الإعدادات'],
  hi:['शुरू करें','पीछे','आगे','छोड़ें','पूरा हुआ','लक्ष्य','सेटिंग देखें']
};
const label=i=>(labels[language()]||labels.en)[i];
let guided=!!lessonSession,clearStep=()=>{},liveCue=null,preparedFor=null;
function resumePractice(){
  // Return to a workspace action, never import a sample over the user's molecule.
  if(preparedFor?.key===active&&preparedFor.m===state.m)chooseExperiment(active,preparedFor.previous);
  else practiceStart(active);
}
function cue(anchor,body,position,count,next,back,action,onStop,dispose,chapter,retry,passive=false){
  clearStep();
  if(!guided||!anchor)return;
  const tip=document.createElement('section'),host=anchor.closest('dialog')||document.body;
  tip.id='tutorialBubble';tip.setAttribute('translate','no');tip.setAttribute('role','region');
  tip.setAttribute('aria-label',text()[48]);tip.setAttribute('popover','manual');
  tip.innerHTML='<div><bdi>'+position+' / '+count+'</bdi><button type="button" class="tSkip">'+esc(label(3))+'</button></div><p id="tutorialHint">'+esc(body)+'</p><div class="tMove"></div>';
  const move=tip.lastElementChild;
  const stageLabel=document.createElement('span');
  stageLabel.className='tChapter';
  stageLabel.textContent=chapter||(host===panel?(ja()?'準備':'Set up'):(ja()?'形を見る':'Look around'));
  tip.querySelector('bdi').after(stageLabel);
  function button(caption,fn){
    const b=document.createElement('button');b.type='button';b.textContent=caption;b.onclick=fn;move.append(b);return b
  }
  if(back)button(label(1),back);
  const primary=button(action||label(next?2:4),next||stop);primary.className='tAdvance';
  primary.setAttribute('aria-describedby','tutorialHint');
  function stop(){guided=practice=false;pendingTask=null;clearStep();onStop?.()}
  tip.querySelector('.tSkip').onclick=stop;
  const original=anchor.getAttribute('aria-describedby');
  anchor.setAttribute('aria-describedby',[original,'tutorialHint'].filter(Boolean).join(' '));
  anchor.classList.add('tutorialTarget');
  const owner=state.m;
  // A dialog is reused by every tool. Retain the actual controls and listeners
  // between close and explicit resume, including unsubmitted form edits.
  const saved=host===panel?{nodes:[...panel.childNodes],classes:panel.className,scroll:panel.scrollTop}:null;
  const hint=tip.querySelector('#tutorialHint');
  const recover=button(ja()?'続きから再開':'Resume step',restore);
  recover.className='tRecover';
  const step=liveCue={resume:restore};
  const put=parent=>{
    if(tip.parentElement!==parent)parent.append(tip);
    if(tip.showPopover&&!tip.matches(':popover-open'))tip.showPopover();
  };
  function restore(){
    if(liveCue!==step)return;
    if(document.body.classList.contains('focus'))focusMode();
    if(saved&&!panel.open&&owner===state.m){
      if(!anchor.isConnected){
        panel.className=saved.classes;
        panel.replaceChildren(...saved.nodes);
      }
      panel.showModal();
      panel.scrollTop=saved.scroll;
    }
    if(anchor.id==='selection'&&!state.measure)measure(true);
    for(let p=anchor.parentElement;p;p=p.parentElement)if(p.matches('details:not([open])'))p.open=true;
    if(!anchor.getClientRects().length){
      if(retry)return retry();
      if(practice)return resumePractice();
    }
    align();
    anchor.scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'});
    if(anchor.matches('button,input,select,textarea'))anchor.focus({preventScroll:true});
  }
  let frame,queued;
  function schedule(){
    if(!queued&&liveCue===step)queued=requestAnimationFrame(()=>{queued=0;align()});
  }
  function cleanup(){
    cancelAnimationFrame(frame);cancelAnimationFrame(queued);
    if(typeof dispose==='function')dispose();
    anchor.classList.remove('tutorialTarget');tip.remove();
    if(original===null)anchor.removeAttribute('aria-describedby');else anchor.setAttribute('aria-describedby',original);

  }

  function align(){
    if(liveCue!==step)return;
    const modal=document.querySelector('dialog[open]:modal');
    const aside=modal&&!modal.contains(anchor);
    const changedMenu=anchor.matches('header [data-action=menu]')&&!anchor.getClientRects().length&&
      $$('header [data-action=menu]').some(el=>el.getClientRects().length);
    if(!aside&&retry&&host!==panel&&(!anchor.isConnected||changedMenu))return retry();
    if(aside||!anchor.getClientRects().length||saved&&!panel.open){
      const paused=aside?'aside':'return';
      put(aside?modal:document.body);
      if(tip.dataset.paused!==paused){
        tip.dataset.paused=paused;
        hint.textContent=aside
          ?(ja()?'この画面を閉じると、元の手順に戻ります。':'Close this panel to continue the previous step.')
          :(ja()?'手順を一時停止中です。':'Step paused.')+' '+body;
        tip.style.left='12px';
      }
      tip.style.top=Math.max(12,innerHeight-tip.offsetHeight-14)+'px';
      return;
    }
    put(host);
    if(tip.dataset.paused){delete tip.dataset.paused;hint.textContent=body}
    const w=tip.offsetWidth,h=tip.offsetHeight;
    if(host===panel&&innerWidth<1030){
      panel.style.setProperty('--lesson-room',Math.min(h+16,innerHeight*.47)+'px');
      const bounds=anchor.getBoundingClientRect(),frame=panel.getBoundingClientRect();
      if(bounds.bottom>frame.bottom-6||bounds.top<frame.top+52)anchor.scrollIntoView({block:'center',behavior:'instant'});
    }
    const focus=anchor.getBoundingClientRect();
    const math=anchor.id==='asGo'&&panel.querySelector('#asSelection[open] #asMath');
    const box=math&&math.getBoundingClientRect();
    const a=box?.height?{left:Math.min(focus.left,box.left),right:Math.max(focus.right,box.right),top:box.top,bottom:focus.bottom}:focus;
    const clamp=(n,max)=>Math.max(12,Math.min(n,max-12));
    const x=(a.left+a.right)/2,y=(a.top+a.bottom)/2;
    const left=a.left>w+34,right=innerWidth-a.right>w+34;
    let l=x-w/2,t=a.bottom+15,side='top';
    if(anchor.id==='fieldIso'){
      if(right){l=a.right+16;t=y-h/2;side='left'}
      else {t=a.top-h-15;side='bottom'}
    }else if((left||right)&&host===panel&&innerWidth>960){
      const onLeft=left&&(!right||x>innerWidth/2);
      l=onLeft?a.left-w-16:a.right+16;t=y-h/2;side=onLeft?'right':'left';
    }else if(a.top>h+24&&(anchor.matches('#mo,#iso')||innerHeight-a.bottom<h+24||y>innerHeight/2)){
      t=a.top-h-15;side='bottom'
    }
    l=clamp(l,innerWidth-w);t=clamp(t,innerHeight-h);
    tip.style.left=l+'px';tip.style.top=t+'px';tip.dataset.side=side;
    tip.style.setProperty('--pinX',Math.max(22,Math.min(w-22,x-l))+'px');
    tip.style.setProperty('--pinY',Math.max(22,Math.min(h-22,y-t))+'px');
  }
  const visible=anchor.getBoundingClientRect();
  if(host===panel&&(visible.top<panel.getBoundingClientRect().top+70||visible.bottom>panel.getBoundingClientRect().bottom-12))
    anchor.scrollIntoView({block:'center',behavior:'instant'});
  // Follow the dialog's short entrance motion, then update only when needed.
  const until=performance.now()+360;
  function follow(){align();if(performance.now()<until&&tip.isConnected)frame=requestAnimationFrame(follow)}
  frame=requestAnimationFrame(follow);
  const observer=new ResizeObserver(schedule);
  observer.observe(tip);observer.observe(anchor);
  const changes=new MutationObserver(schedule);
  for(const dlg of document.querySelectorAll('dialog'))
    changes.observe(dlg,{attributes:true,attributeFilter:['open'],childList:true});
  changes.observe(menu,{childList:true,attributes:true,attributeFilter:['hidden']});
  changes.observe(document.body,{attributes:true,attributeFilter:['class'],childList:true});
  window.addEventListener('resize',align);host.addEventListener('scroll',align);
  clearStep=()=>{
    observer.disconnect();changes.disconnect();window.removeEventListener('resize',align);host.removeEventListener('scroll',align);
    liveCue=null;clearStep=()=>{};cleanup();
  };
  align();
  if(passive){primary.remove();tip.classList.add('actionCue')}
  else if(liveCue===step&&!tip.dataset.paused)primary.focus({preventScroll:true});
}
const names={en:'English',ja:'日本語',ko:'한국어',zh:'简体中文','zh-TW':'繁體中文',de:'Deutsch',fr:'Français',es:'Español',ar:'العربية',hi:'हिन्दी'};
const backText=()=>({en:'Back to guide',ja:'ガイドに戻る',ko:'가이드로 돌아가기',zh:'返回指南','zh-TW':'返回指南',de:'Zurück zum Leitfaden',fr:'Retour au guide',es:'Volver a la guía',ar:'العودة إلى الدليل',hi:'गाइड पर वापस जाएँ'})[language()]||'Back to guide';
let practice=false;
const tr=(a,b)=>ja()?b:a;
const labNames={
  mobius:['Dyson · RHF','Dyson · RHF'],
  water:['FT-IR · Vibrations','FT-IR · 振動解析'],curve:['Energy surface','エネルギー曲面'],photo:['UV–Vis absorption','紫外・可視吸収'],dynamics:['Molecular motion','分子の運動'],ether:['Charge & dipole','電荷と双極子'],ethanol:['Charge & dipole','電荷と双極子'],
  neo:['Quantum nuclei','核の広がり'],isotope:['H and D','水素と重水素'],pcet:['Hydrogen transfer','水素の移動'],assqd:['AS-SQD · N₂','AS-SQD · 窒素'],kernel:['VQE · Prediction','VQE · 予測'],diamond:['Band gap','バンドギャップ'],interface:['Film strain','薄膜の伸び'],protein:['Residue distances','タンパク質の距離'],spectra:['Compare IR peaks','赤外線の山を比較'],barrier:['Reaction barrier','反応の山'],emission:['Emission','発光']
};
const structures={mobius:'C13Cl2',water:'H2O',curve:'H2',ether:'C2H6O',ethanol:'C2H6O',photo:'C=O',dynamics:'H2O',assqd:'N#N',spectra:'H2O',neo:'H2',isotope:'H2',emission:'C=O',barrier:'NH3'};
const alternative={H2O:'O',H2:'[H][H]','N#N':'N2','C=O':'CH2O',NH3:'N'};
const studyName=key=>tr(...labNames[key]);
function overview(key){
  if(isomer(key))return globalThis.isomerLesson(language()).steps;
  if(key==='mobius')return [tr('Rotate the published orbital','論文の軌道を回す'),tr('Draw and tilt C₁₃Cl₂','輪を描いて傾ける'),tr('Calculate and compare orbitals','軌道を計算して見比べる')];
  if(key==='water')return [tr('Draw water · H2O','水を描く · H2O'),tr('Run · Explore electrons','計算を実行 · 電子を見る'),tr('Measure · Plot IR','距離を測る · IRを見る')];
  if(key==='assqd')return [tr('Draw N#N','N#N を描く'),tr('Build & compress a circuit','回路を組み、圧縮する'),tr('Measure · Plot · Compare','測定 · 作図 · 比較')];
  const first=structures[key]||({assqd:'N₂',kernel:'LiH',emission:'CH₂O',barrier:'NH₃',neo:'H₂',isotope:'H₂',diamond:'C',protein:'1CRN',interface:'LaAlO₃',spectra:'H₂O',pcet:'H / D'})[key];
  return [structures[key]?tr('Draw ','描画 · ')+first:tr('Select ','題材 · ')+first,studyName(key),tr('Read the graph','グラフを読む')];
}
// Wait for the real control. A bubble must never run a calculation or fake a download.
function requireAction(node,words,pos,total,done,opts={}){
  if(!node||!guided)return;
  if(node.closest('#workbar'))node.scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'});
  const event=opts.event||'click';
  let live=true;
  const use=()=>{
    if(!live||opts.valid&&!opts.valid())return;
    if(opts.test&&!opts.test())return;
    clearStep();
    const lesson=active;
    requestAnimationFrame(()=>{if(guided&&active===lesson&&!liveCue)done()});
  };
  const dispose=()=>{live=false;node.removeEventListener(event,use);opts.dispose?.()};
  cue(node,words,pos,total,null,opts.back,null,opts.cancel,dispose,opts.chapter||tr('Try it','操作してみよう'),opts.retry,true);
  const tip=$('#tutorialBubble');
  if(!tip||!node.classList.contains('tutorialTarget'))return;
  if(opts.skipSave){
    const skip=document.createElement('button');
    skip.type='button';skip.className='tSkipSave';skip.textContent=opts.skipSave;
    skip.setAttribute('aria-describedby','tutorialHint');
    // Complete only this instruction. Never trigger a download or mark a file saved.
    skip.onclick=use;
    tip.querySelector('.tMove').append(skip);
  }
  node.addEventListener(event,use);
  if(node.matches('input:not([type=range])')){node.focus({preventScroll:true});node.select()}
}
function menuStep(section,action,words,done,lead=''){
  const btn=$('header [data-action=menu][data-id='+section+']');
  const top=btn?.getClientRects().length?btn:$('[data-action=menu][data-id=all]');
  const retry=()=>menuStep(section,action,words,done,lead);
  const reveal=()=>{
    if(action==='[data-route=dynamics]'&&!$('#menu '+action)&&$('#menu [data-goal=minimum]')){
      requireAction($('#menu [data-goal=minimum]'),tr('Choose Stable structure.','「安定構造」を選びます。'),1,2,reveal);
      return;
    }
    const choice=$('#menu '+action);
    if(!choice)return retry();
    choice.scrollIntoView({block:'nearest'});
    requireAction(choice,words,2,2,done,{retry});
  };
  const open=()=>{
    const sub=$('#menu [data-section='+section+']');
    if(top!==btn&&sub)requireAction(sub,tr('Open ','選択します → ')+sub.textContent,1,2,reveal,{retry});
    else reveal();
  };
  requireAction(top,lead+tr('Click ','画面上部の「')+top.textContent.trim()+tr(' in the toolbar.','」を押します。'),1,2,open,{retry});
}
function practiceStart(key,previous){
  active=key;preparedFor=null;globalThis.tutorialReport=null;clearStep();
  if(!structures[key])return chooseExperiment(key);
  menuStep('edit','[data-action=formula]',tr('Select Draw a structure to enter a chemical formula.','「構造を描く」を選び、分子の材料を入力します。'),()=>{
    const input=$('#formulaText'),formula=structures[key];
    if(!input)return;
    const entry=()=>{
      const clean=()=>input.value.normalize('NFKC').trim();
      const matches=()=>clean()===formula||clean()===alternative[formula];
      const drawn=()=>{
        if(!matches()||$('#formulaApply').disabled)return entry();
        const open=()=>requireAction($('#formulaApply'),tr('Check the drawing, then choose Open in 3D.','絵を確かめたら「3D で開く」を押します。'),3,3,()=>chooseExperiment(key,previous),
          {valid:()=>matches()&&!$('#formulaApply').disabled&&(!isomer(key)||+$('#formulaIsomer').value===+(key==='ether'))});
        if(key==='ether')requireAction($('#formulaIsomer'),tr('Select dimethyl ether. Its oxygen links both carbon atoms.','「異性体」でジメチルエーテルを選びます。酸素が炭素2つの間に入ります。'),2,3,open,{event:'change',valid:()=>+$('#formulaIsomer').value===1});
        else if(key==='ethanol'&&+$('#formulaIsomer').value!==0)requireAction($('#formulaIsomer'),tr('Choose ethanol.','エタノールを選びます。'),2,3,open,{event:'change',valid:()=>+$('#formulaIsomer').value===0});
        else open();
      };
      const ready=()=>{
        const draw=$('#formulaParse');
        const reset=()=>{if(!matches())entry()};
        input.addEventListener('input',reset);
        const enter=e=>{if(e.key==='Enter'&&matches()){clearStep();requestAnimationFrame(drawn)}};
        input.addEventListener('keydown',enter);
        requireAction(draw,tr('Click Draw to translate the formula into atoms and bonds.','「描画」を押すと、原子のつながりが表示されます。'),2,3,drawn,
          {dispose:()=>{input.removeEventListener('input',reset);input.removeEventListener('keydown',enter)}});
      };
      requireAction(input,tr('Replace the text with ','入力欄の文字を消し、半角で ')+formula+tr('.',' と入力します。')+
          (key==='mobius'?tr(' That is 13 carbon atoms and 2 chlorine atoms. Cl ends in a lowercase L.',' 炭素が13個、塩素が2個。Cl の最後は小文字のエルです。'):'')+
          (key==='assqd'?tr(' N means nitrogen. # is a triple bond in SMILES. You can also draw two N atoms with a triple bond.',' N は窒素、# は3本の結合です。SMILES という書き方です。N を2つ描き三重結合でつないでも進めます。'):formula==='C=O'?tr(' C is carbon. = is a double bond to oxygen.',' C は炭素。= は酸素につながる二重結合です。'):'')+(key==='water'?tr(' H is hydrogen. The 2 means two of them. O is oxygen.',' H は水素。2はその数。O は酸素です。'):''),1,3,ready,
        {event:'input',valid:()=>matches()});
    };
    entry();
    const apply=$('#formulaApply');
    input.addEventListener('input',()=>{
      if(guided&&practice&&active===key&&(apply.classList.contains('tutorialTarget')||$('#formulaIsomer')?.classList.contains('tutorialTarget')))entry();
    });
    apply.addEventListener('click',()=>{
      if(!input.value.trim()&&guided&&practice&&active===key&&!apply.disabled){
        clearStep();requestAnimationFrame(()=>{if(guided&&active===key)chooseExperiment(key,previous)});
      }
    },{capture:true});
  },key==='mobius'?goal('mobius')+' ':key==='assqd'?tr('Draw two nitrogen atoms and find the most stable spacing. ','窒素の原子を2つ描き、安定する間隔を調べます。'):'');
}
// The walkthrough follows the same commands used outside the lesson.
// Existing calculation dialogs own their input, validation and run button.
// A walkthrough may highlight a control or read a completed result. It
// never supplies a special calculation, a different viewer or a result tab.
const routes={assqd:'asSqd',kernel:'kernelModel',neo:'neoStudy',isotope:'neoStudy',
  diamond:'bandGap',interface:'materials',protein:'proteins',barrier:'pathways',
  pcet:'isotopeStudy',emission:'lightStudy'};
const commands={
  asSqd:['AS-SQD','AS-SQD'],
  kernelModel:['VQE · Kernel regression','VQE · 量子カーネル回帰']
};
globalThis.molecularCommands=()=>Object.entries(commands).map(([id,label])=>[id,tr(...label)]);
actions.asSqd=()=>{
  const live=()=>guided&&practice&&active==='assqd'&&preparedFor?.m===state.m;
  return MolecularSQD.open(state.m,live()?{cue,requireAction,live,done:()=>{guided=practice=false;clearStep()}}:null);
};
actions.kernelModel=()=>{
  show(tr(...commands.kernelModel),'','',true);
  const tool=globalThis.tutorialKernel({card:$('.panelBody'),language:language(),ja:ja(),panel,key:'kernel'});
  tool.explore();
  return tool;
};
const skipSave=()=>({en:'Skip saving',ja:'保存せずに進む',ko:'저장하지 않고 계속',zh:'不保存，继续','zh-TW':'不儲存，繼續',de:'Ohne Speichern weiter',fr:'Continuer sans enregistrer',es:'Continuar sin guardar',ar:'المتابعة دون حفظ',hi:'सहेजे बिना आगे बढ़ें'})[language()]||'Skip saving';
function finishLesson(key,summary,back){
  if(active!==key||!guided)return;
  showConclusion(key,{conclusion:()=>summary},back,()=>{practice=false;pendingTask=null;clearStep()});
}
function chooseExperiment(key,previous){
  preparedFor={key,m:state.m,previous};
  const live=()=>guided&&practice&&active===key;
  const ctx={key,runStudy,cue,requireAction,menuStep,tr,live,draw:practiceStart,skipSave:skipSave(),
    conclude:(summary,back)=>finishLesson(key,summary,back)};
  if(key==='mobius')return ringOrbitals(ctx);
  if(key==='water')return waterOrbitals();
  if(isomer(key))return globalThis.molecularCoach({...ctx,isomerWords:globalThis.isomerLesson(language()),previous});
  if(['photo','curve','dynamics','barrier','emission','spectra'].includes(key))return globalThis.molecularCoach(ctx);
  const action=routes[key],section=['interface','protein'].includes(key)?'research':'calc';
  const label=menuEntries()[section].find(([name])=>name===action)?.[1]||studyName(key);
  menuStep(section,'[data-action='+action+']',tr('Choose ','「')+label+tr('.','」を押します。'),()=>{
    if(!live()||key==='assqd')return;
    if(!panel.open)return resumePractice();
    if(['interface','protein','pcet'].includes(key))return globalThis.materialsCoach(ctx);
    if(key==='kernel')return globalThis.kernelCoach(ctx);
    globalThis.researchCoach({...ctx,runStudy});
  });
}
function publishedRing(){
  const ring=ReferenceFields.find('c13cl2-attachment');
  if(ReferenceFields.current()!==ring)ReferenceFields.open(ring);
  else if(studio.field!=='cube')showStudySurface('cube',studio.cubeIso);
  const chapter=tr('Published data','論文のデータ');
  const rotate=()=>cue($('#fieldIso'),tr('Drag the ring. Red and blue mark the two signs of the wave when the ring gains an electron.',
    '輪をドラッグします。赤と青は、電子を1個受け取るときの波のプラスとマイナスです。'),1,2,compare,null,null,null,null,chapter,rotate);
  const compare=()=>cue($('#fieldIso'),tr('The orbital axes turn 90° per lap here. An ordinary Möbius strip turns 180°. Next, calculate the filled and empty orbitals in a new tab.',
    'この輪では軌道の向きが一周で90°変わります。ふつうのメビウスの帯は180°です。次は別のタブで、電子が入った軌道と空の軌道を計算します。'),
    2,2,()=>practiceStart('mobius'),rotate,tr('Draw a ring','輪を描く'),null,null,chapter,compare);
  rotate();
}
function ringOrbitals({live,conclude}){
  const chapter=tr('Molecular orbitals','分子軌道');
  const ask=(el,msg,n,done,opts)=>requireAction(el,msg,n,8,done,{chapter,...opts});
  // Endpoints come from the molecule the reader actually drew.
  const ends=state.m.atoms.flatMap((a,i)=>a.el==='Cl'?[i]:[]);
  if(ends.length!==2)return practiceStart('mobius');
  let angle;
  menuStep('edit','[data-action=sheet]',tr('Open the coordinate sheet. We will tilt two terminal bonds.','「座標表」を開きます。端の結合を2本、上下に傾けます。'),()=>{
    const first=$('#sheetEnd'),other=$('#sheetOpposite'),tilt=$('#sheetTilt');
    if(!first||!other||!tilt)return resumePractice();
    const setAngle=()=>ask(tilt,tr('Enter a trial angle, for example 12.5°. This sets the geometry, not an optimized angle.',
      '例として 12.5 と入れます。これは試す角度です。最も安定な角度はまだ分かりません。'),2,()=>{
      ask($('#sheetBendApply'),tr('Apply the tilt to the coordinates.','「傾きを設定」で座標表の数値を変えます。'),3,()=>{
        if($('#sheetBendInfo').classList.contains('danger'))return setAngle();
        angle=tilt.valueAsNumber;
        ask($('#sheetApply'),tr('Apply the coordinates to the molecule.','「座標を反映」を押して立体図を更新します。'),4,run);
      });
    },{event:'input',valid:()=>tilt.checkValidity()&&tilt.valueAsNumber!==0});
    const otherEnd=()=>ask(other,tr('Select Cl'+(ends[1]+1)+' as the second end. It will move in the opposite direction.',
      '反対側に傾ける原子に Cl'+(ends[1]+1)+' を選びます。緑の原子が一つずつ上下に動きます。'),1,setAngle,{event:'change',valid:()=>+other.value===ends[1]});
    if(+first.value!==ends[0])ask(first,tr('Select the first chlorine.','最初の塩素を選びます。'),1,otherEnd,{event:'change',valid:()=>+first.value===ends[0]});
    else otherEnd();
  });
  function run(){
    const m=state.m;
    preparedFor={key:active,m};
    const wait=(test,next)=>{
      if(!live())return;
      if(m!==state.m)return cue($('#tutorialResume'),tr('Return to the ring to continue.','元の輪のタブに戻ってください。'),5,8,()=>wait(test,next));
      if(test())next();else requestAnimationFrame(()=>wait(test,next));
    };
    ask($('#next'),tr('Run the calculation in the lower right. Wait for the energy to settle in Tasks.',
      '右下の「計算を実行」を押します。タスクでエネルギーが落ち着くまで待ちます。'),5,()=>{
      const tab=$$('[data-action=taskPanel]').find(el=>el.getClientRects().length);
      if(state.busy&&tab)cue(tab,tr('The orbitals are being calculated. You can check progress here.','軌道を計算中です。ここから進み具合を確認できます。'),5,8,null,null,null,null,null,chapter,null,true);
      wait(()=>!state.busy,()=>{
        const r=state.result;
        if(!r?.basis||r.converged===false)return cue($('#next'),state.failed||tr('Check convergence before reading the orbitals.','収束を確認してから軌道を見ます。'),5,8,run);
        const {h,l}=frontier(r);
        const show=()=>ask($('.tabs [data-key=orbital]'),tr('Select Orbitals. HOMO is the last orbital filled with electrons.','「分子軌道」を押します。最初に開く HOMO は電子が入る最後の軌道です。'),6,()=>{
          wait(()=>!state.grid,()=>{
            if(!view.mesh?.points?.length)return show();
            const pick=$('#mo');
            if(!pick)return show();
            ask(pick,tr('Follow the colored lobes around the ring. Now choose LUMO, the first empty orbital, to compare.',
              '輪に沿って2色のふくらみをたどります。次に「LUMO」を選び、電子が入っていない最初の軌道と比べます。'),7,()=>{
              wait(()=>!state.grid,()=>{
                if(state.result!==r||!view.mesh?.points?.length||state.mo!==l)return show();
                const inspect=()=>cue($('#iso'),tr('Lower the isovalue to see more of the wave. Drag to look from the side. The colors show opposite signs.',
                  '「等値面」の値を下げると波が広く見えます。ドラッグして横からも見ます。2色は波の符号です。'),8,8,()=>{
                  const gap=(r.orbitals[l].energy-r.orbitals[h].energy)*Ha;
                  conclude({value:gap.toFixed(3)+' eV',
                    message:tr('HOMO–LUMO gap at the chosen tilt of ±'+Math.abs(angle)+'°. You are viewing orbital '+(state.mo+1)+' of '+r.orbitals.length+'.',
                      '結合を ±'+Math.abs(angle)+'° 傾けた構造での HOMO と LUMO のエネルギー差です。全'+r.orbitals.length+'本のうち、いま表示中は'+(state.mo+1)+'番です。'),
                    detail:level()+' · '+tr('The Dyson tab holds the authors’ electron-attachment wave. These orbitals describe your trial structure.','「Dyson」タブは論文の電子を受け取るときの波です。ここで求めたのは自分の構造の軌道です。')},inspect);
                },null,null,null,null,chapter);
                inspect();
              });
            },{event:'change',valid:()=>+pick.value===l});
          });
        });
        show();
      });
    });
  }
}
function waterOrbitals(){
  const m=state.m,stage=tr('Water','水の電子');
  const pick=(sel,en,jp,i,next)=>requireAction($(sel),tr(en,jp),i,7,next,{chapter:stage});
  const note=(sel,en,jp,i,next)=>cue($(sel),tr(en,jp),i,7,next,null,null,null,null,stage);
  const ir=()=>requireAction($('#workbar [data-action=ir]'),tr('Choose IR. We will see which movements absorb light.', '「IR」を押します。水が赤外線を吸収するときの動きを調べます。'),1,1,()=>{
    if($('#dynStart'))waterSettings();else if($('#dynMode'))readSpectrum();
  },{chapter:tr('Infrared','赤外線')});
  const measureBond=()=>pick('#workbar [data-action=wbMeasure]','Select Measure. Click oxygen and then a hydrogen in the model.','「距離」を押し、酸素と水素の間隔を測ります。',7,()=>{
    if(!state.measure)measure(true);
    function measured(){
      const ids=view.selected;
      if(ids.length===2&&new Set(ids.map(i=>view.atoms[i].el)).size===2){
        const d=Molecule.distance(...ids.map(i=>view.atoms[i]));
        note('#selection','The O–H bond in this drawing is '+d.toFixed(3)+' Å long. After optimization the length may change.','この図の O–H は '+d.toFixed(3)+' Å。1 Å は1ミリの1千万分の1です。最適化すると長さが変わることがあります。',7,()=>{measure(false);ir()});
      }else{
        const first=ids.length===1;
        requireAction($('#selection'),first?tr('Now select the other element in the model or below.','もう一方の元素を立体図か下のボタンで選びます。'):tr('Pick oxygen, then one hydrogen. You can also use the atom buttons.','酸素 O と水素 H を順に選んでください。立体図でも下のボタンでも選べます。'),7,7,measured,{event:'atomselected',chapter:stage});
      }
    }
    measured();
  });
  const structure=()=>pick('.tabs [data-key=structure]','Return to Structure to see the individual atoms.','「構造」で原子をもう一度見ます。',6,measureBond);
  function surface(kind,i,en,jp,next){
    const sel='#workbar [data-id='+kind+']';
    pick(sel,kind==='esp'?'Click ESP to see how a positive test charge would feel the molecule.':'Click Density to include all occupied orbitals.',
      kind==='esp'?'「静電ポテンシャル」で、プラスの粒が引かれる場所を見ます。':'「電子密度」を押します。電子が入っている軌道を全部合わせます。',i,
      ()=>waitFor(()=>view.mesh||!state.grid,()=>note(sel,en,jp,i,next)));
  }
  const esp=()=>surface('esp',5,'Near oxygen a positive charge is attracted. Near the hydrogens it is repelled. Check the scale for the sign.','酸素の近くではプラスの粒が引かれ、水素の近くでは押されます。色と正負の対応は目盛りで読めます。',structure);
  const density=()=>surface('density',4,'This surface joins places with equal electron density. Changing its level changes the apparent size.','表面は電子の集まり具合が同じ場所をつないだものです。数値を変えると表面の大きさも変わります。',esp);
  const charges=()=>pick('.tabs [data-key=charge]','Choose Charge to see which atoms attract more electron density.','「電荷」を押します。電子はどの原子に偏っているでしょう？',3,()=>{
    const q=state.result.charges,summary=m.atoms.map((a,i)=>a.el+(i+1)+' '+(q[i]>=0?'+':'')+q[i].toFixed(2)).join('  ');
    note('.tabs [data-key=charge]',summary+' e. Mulliken charges divide electron density among atoms. Negative means an excess. The numbers depend on the basis.',summary+' e。電子を原子ごとに分けて見積もったのがマリケン電荷。マイナスは電子が多い側です。基底で値が変わります。',3,density);
  });
  const orbital=()=>pick('.tabs [data-key=orbital]','Click Orbitals. The first shape is the highest occupied orbital (HOMO).','「分子軌道」を押します。最初は電子が入った中でいちばんエネルギーが高い軌道です。',2,()=>{
    waitFor(()=>view.mesh||!state.grid,()=>note('#mo','Each orbital shows a possible pattern of an electron wave. The two colors show its two signs. Pick another orbital to compare.','軌道は電子の波の形です。2色は波の山と谷を表します。番号を変えると別の形も見られます。',2,charges));
  });
  function waitFor(test,fn){
    if(!guided||!practice||active!=='water'||m!==state.m)return;
    if(test())fn();else requestAnimationFrame(()=>waitFor(test,fn));
  }
  function run(){
    pick('#next','Click Run calculation in the lower right. This finds how the electrons are arranged in the water molecule you made.','最初に右下の「計算を実行」を押します。今作った水の中で電子がどこに集まるかを調べます。',1,()=>{
      waitFor(()=>!state.busy,()=>{
        if(!state.result?.basis){cue($('#next'),state.failed||tr('Check the calculation settings.','設定を確認してください。'),1,7,run);return}
        orbital();
      });
    });
  }
  if(state.result?.basis)orbital();else run();
}
function chooseIR(){
  requireAction($('#workbar [data-action=ir]'),tr('Open IR. The calculation will use the molecule you drew.','「IR」を押します。いま描いた分子の振動を計算します。'),1,1,()=>{
    if($('#dynStart'))waterSettings();else if($('#dynMode'))readSpectrum();
  });
}
function readSpectrum(){
  const r=globalThis.lastModes?.r,key=active;
  if(!r?.converged||r.stationary===false||!r.modes?.length||!r.modes.every(m=>m.frequency>0)){
    cue($('#dynAgain')||$('.panelBody'),tr('Check for a stable structure before reading the peaks.','形が安定したか確認してから、振動の山を読みます。'),1,1,chooseIR);return;
  }
  const chapter=tr('Infrared','赤外線');
  const finish=()=>{
    const m=r.modes[+$('#dynMode').value];
    finishLesson(key,{
      value:m.frequency.toFixed(1)+' cm⁻¹',
      message:tr('This peak corresponds to the motion you selected. The higher the wavenumber, the faster the vibration.','選んだ動きに対応する山の位置です。この数値が大きいほど振動は速くなります。'),
      detail:tr('Calculated harmonic frequencies','計算した振動の位置')+' · '+r.modes.map(x=>x.frequency.toFixed(1)).join(' / ')+' cm⁻¹'
    },save);
  };
  function save(){
    const svg=$('#dynSVG'),png=$('#dynPNG');
    const also=()=>{clearStep();finish()};
    png.addEventListener('click',also,{once:true});
    requireAction(svg,tr('Save just the plot as SVG or PNG, or skip saving.','「SVG」か「PNG」で図だけを保存できます。保存せず進んでも大丈夫です。'),4,4,finish,
      {chapter,skipSave:skipSave(),dispose:()=>png.removeEventListener('click',also)});
  }
  const graph=()=>cue($('#dynIR'),tr('Find this motion on the plot. A taller peak means stronger absorption.','選んだ振動に対応する山を見てください。山が高いほど光を強く吸収します。'),2,4,()=>{
    requireAction($('#dynWidth'),tr('Change the width. Only the appearance of the peaks changes.','幅を変えて、同じ位置の山が太くなるのを確かめます。'),3,4,save,{event:'input',chapter});
  },null,null,null,null,chapter);
  requireAction($('#dynMode'),tr('Choose another vibration. Do the bonds stretch together or take turns?','別の振動を選んでください。結合は一緒に伸びますか、交互ですか？'),1,4,graph,{event:'change',chapter});
}
function runStudy(button,words,pos,total,read){
  // The task starts synchronously in the normal Run handler. Capture its ID
  // before dismissing the cue, even when the worker returns in one frame.
  const arm=()=>{
    const ticket=armedTask={key:active,read};
    setTimeout(()=>{if(armedTask===ticket)armedTask=null},0);
  };
  button.addEventListener('click',arm,true);
  requireAction(button,words,pos,total,()=>{},{
    valid:()=>!button.isConnected,dispose:()=>button.removeEventListener('click',arm,true)
  });
}
// The editors are removed at launch. Follow the exact job even
// when someone switches tools, cancelling the desk's automatic presentation.
let armedTask=null,pendingTask=null;
document.addEventListener('click',e=>{
  if(!guided||!practice)return;
  const run=e.target.closest?.('.tutorialTarget:is(#dynStart,[data-action=chatRun])');
  if(!run)return;
  const kind=run.id==='dynStart'?'dynamics':'study';
  armedTask={kind,key:active};
  requestAnimationFrame(()=>{armedTask=null});
},true);
document.addEventListener('aether-task',({detail:job})=>{
  if(!guided||!practice)return;
  if(job.status==='running'&&armedTask?.key===active&&(armedTask.read||armedTask.kind===job.kind)){
    const task=pendingTask={job,lesson:active,read:armedTask.read};
    armedTask=null;
    requestAnimationFrame(()=>{
      if(!guided||pendingTask!==task||task.job.status!=='running'||liveCue)return;
      const tab=$$('[data-action=taskPanel]').find(n=>n.getClientRects().length);
      if(!tab)return;
      cue(tab,tr('Calculating… You can work on something else. This guide continues when the result is ready.','計算中です。別の操作もできます。結果が出たら案内を続けます。'),1,2,null,null,null,null,null,tr('Tasks','タスク'),null,true);
      // A progress message is not an invitation to click the tab or advance.
      tab.classList.remove('tutorialTarget');
    });
    return;
  }
  const task=pendingTask;
  if(!task||task.lesson!==active||task.job.key!==job.key)return;
  task.job=job;
  requestAnimationFrame(()=>followResult(task));
});
function followResult(task){
  if(!guided||!practice||pendingTask!==task||task.lesson!==active)return;
  const {job}=task,water=job.kind==='dynamics';
  if(panel.open&&water&&$('#dynMode')){pendingTask=null;return readSpectrum()}
  if(task.read&&panel.open&&job.ready&&task.read()){pendingTask=null;return}
  if(!water&&!task.read){pendingTask=null;return}
  if(!job.ready){
    pendingTask=null;
    if(water&&panel.open&&$('#dynTask'))return waterSettings();
    return resumePractice();
  }
  const again=()=>followResult(task);
  const card=$('.tdCard[data-key="'+job.key+'"]');
  const tab=$$('[data-action=taskPanel]').find(n=>n.getClientRects().length);
  const options={chapter:tr('Results','計算結果'),retry:again};
  if(!card?.getClientRects().length){
    if(tab)requireAction(tab,tr('Open Tasks to see calculation ','「タスク」を開き、計算結果を確認します。番号 ')+job.id,1,2,again,options);
    return;
  }
  const node=card.querySelector(card.open?'.tdButtons .primary':'summary');
  node?.scrollIntoView({block:'nearest'});
  requireAction(node,card.open?tr('Open the result to continue.','「結果を見る」を押して続けます。'):tr('Expand task ','この番号のタスクを開きます。番号 ')+job.id,card.open?2:1,2,again,options);
}
function waterSettings(){
  const task=$('#dynTask');
  if(!task)return;
  // Do not change the calculation when the user has previous settings.
  function begin(){
    const job=()=>requireAction($('#dynStart'),tr('Click Calculate IR to find the three vibrations of water.','「IRを計算」を押します。水の3種類の振動を探します。'),2,2,()=>{
      if(guided&&panel.open&&$('#dynStart'))begin();
    },{valid:()=>task.value==='optfreq'});
    if($('#dynTask').value!=='optfreq')return requireAction($('#dynTask'),tr('Select Optimize the structure first.','「形を最適化してから計算」を選びます。'),1,2,begin,{event:'change',valid:()=>$('#dynTask').value==='optfreq'});
    cue($('#dynTask'),tr('Keep Optimize the structure first. The bonds will settle before we measure how they vibrate.','「形を最適化してから計算」のまま進みます。形を落ち着かせてから、振動を調べるためです。'),1,2,job);
  }
  begin();
}
function intro(){
  clearStep();
  const screen=document.createElement('dialog');
  screen.id='tutorialIntro';screen.setAttribute('translate','no');screen.setAttribute('aria-labelledby','tutorialTitle');
  screen.innerHTML='<section><img alt="Aether" src="'+$('link[rel="icon"]').href+'"><bdi>TUTORIAL '+number(id)+'.</bdi><h1 id="tutorialTitle">'+esc(title(id))+'</h1><button class="tAdvance" autofocus>'+esc(label(0))+'</button><button class="tSkip">'+esc(label(3))+'</button></section>';
  const guide=document.createElement('button');
  const purpose=document.createElement('p');purpose.textContent=goal(id);
  screen.querySelector('h1').after(purpose);
  const map=document.createElement('ol');
  const begin=screen.querySelector('.tAdvance');
  begin.id='tutorialPractice';begin.type='button';begin.autofocus=true;

  purpose.after(map,begin);
  const localize=()=>{
    begin.textContent=label(0);
    map.innerHTML=overview(id).map((s,i)=>'<li><span>0'+(i+1)+'</span>'+esc(s)+'</li>').join('');
  };
  localize();
  begin.onclick=()=>{practice=true;enter(true)};
  guide.id='tutorialGuide';guide.textContent='‹  '+backText();guide.onclick=()=>globalThis.returnToGuide();
  const select=document.createElement('select');
  select.id='tutorialLanguage';select.setAttribute('aria-label',ja()?'言語':'Language');
  for(const [code,name] of Object.entries(names))select.add(new Option(name,code));
  select.value=names[language()]?language():'en';
  select.onchange=()=>{
    globalThis.setTutorialLanguage(select.value);
    screen.querySelector('h1').textContent=title(id);
    purpose.textContent=goal(id);
    localize();
    screen.querySelector('.tSkip').textContent=label(3);
    guide.textContent='‹  '+backText();resume.textContent=text()[48];
  };
  screen.prepend(guide,select);
  AetherPicker.attach(select);
  document.body.append(screen);screen.showModal();
  function enter(withGuide){
    if(!screen.open||screen.inert)return;
    const launch=()=>{
      if(!screen.open)return;
      guided=withGuide;screen.close();screen.remove();
      if(id==='mobius')return publishedRing();
      practiceStart(isomer(id)?'ether':id);
    };
    if(!screen.animate||matchMedia('(prefers-reduced-motion: reduce)').matches)return launch();
    screen.inert=true;
    const leave=screen.animate([
      {opacity:1,backdropFilter:'blur(13px)'},{opacity:0,backdropFilter:'blur(0px)'}
    ],{duration:260,easing:'cubic-bezier(.2,.7,.4,1)',fill:'both'});
    leave.onfinish=leave.oncancel=launch;
  }

  screen.querySelector('.tSkip').onclick=()=>{guided=false;screen.close();screen.remove()};
  screen.oncancel=e=>{e.preventDefault();guided=false;screen.close();screen.remove()};
}
const recapLabel=()=>({en:'See conclusion',ja:'結論を見る',ko:'결론 보기',zh:'查看结论','zh-TW':'查看結論',de:'Fazit ansehen',fr:'Voir la conclusion',es:'Ver conclusión',ar:'عرض الخلاصة',hi:'निष्कर्ष देखें'})[language()]||'See conclusion';
// Keep the chart and its controls mounted. Going back must not run a calculation,
// restart the animated demonstration or overwrite a slider the reader moved.
function showConclusion(key,result,back,onDone){
  if($('#tutorialConclusion'))return;
  const host=panel.open?panel:null;

  clearStep();
  const {value,message,detail,bars=[]}=result.conclusion();
  const screen=document.createElement('dialog');
  screen.id='tutorialConclusion';screen.lang=ja()?'ja':'en';screen.dir='ltr';
  screen.setAttribute('translate','no');screen.setAttribute('aria-labelledby','tutorialQuestion tutorialAnswer');
  screen.setAttribute('aria-describedby','tutorialMeaning tutorialScope');
  screen.innerHTML='<section><div class="tKicker"><img alt="Aether"><span></span></div><h1 id="tutorialAnswer"></h1><p id="tutorialMeaning"></p><figure></figure><small id="tutorialScope"></small><nav><button type="button" class="tBack"></button><button type="button" class="tAdvance" autofocus></button></nav></section>';
  const get=selector=>screen.querySelector(selector);
  get('img').src=$('link[rel="icon"]').href;
  const question=document.createElement('div');
  question.id='tutorialQuestion';question.textContent=title(key);question.dir='auto';
  get('h1').before(question);
  get('.tKicker span').textContent='TUTORIAL '+number(key)+(ja()?'  /  結論':'  /  CONCLUSION');
  get('h1').textContent=value;get('h1').toggleAttribute('data-long',value.length>12);
  get('h1').toggleAttribute('data-short',value.length<=7);
  get('p').textContent=message;get('small').textContent=detail;
  // Bars begin at zero and show the actual measured values from this lesson.
  const scale=Math.max(...bars.map(b=>b[1]))||1;
  for(const [name,n,formatted,color] of bars){
    const caption=document.createElement('span'),track=document.createElement('div'),ink=document.createElement('i'),reading=document.createElement('b');
    caption.textContent=name;reading.textContent=formatted;
    ink.style.width=100*n/scale+'%';ink.style.setProperty('--bar','var(--'+color+')');
    track.append(ink);get('figure').append(caption,track,reading);
  }
  const dismiss=()=>{
    host?.removeEventListener('close',dismiss);
    if(screen.open)screen.close();
    screen.remove();
  };
  const finish=()=>{
    dismiss();guided=false;
    onDone?.();
  };
  const goBack=()=>{dismiss();back?.()};
  get('.tBack').hidden=!back;get('.tBack').textContent=label(1);get('.tBack').onclick=goBack;
  get('.tAdvance').textContent=label(4);get('.tAdvance').onclick=finish;
  screen.oncancel=e=>{e.preventDefault();goBack()};
  host?.addEventListener('close',dismiss);
  document.body.append(screen);screen.showModal();
}
globalThis.showLessonConclusion=showConclusion;
globalThis.lessonSources=key=>{
  const [name,doi,repo,jp]=packageResources.lessonPapers[key==='ethanol'?'ether':key];
  const refs=document.createElement('span');
  refs.dir='ltr';refs.className='tutorialSources';
  refs.title=ja()?'関連文献':'Related reading';
  function link(url,caption){
    const a=document.createElement('a');
    a.href=url;a.textContent=caption;a.target='_blank';a.rel='noopener noreferrer';
    refs.append(a);
  }
  link('https://doi.org/'+doi,ja()&&jp?jp:name);
  if(repo)link('https://github.com/'+repo,'GitHub');
  return refs;
};
if(lessonSession){
  if(desktopOnly(id)){guided=false;resume.remove();actions.learnAll();notify(desktopLabel())}
  else intro();
}
})();
