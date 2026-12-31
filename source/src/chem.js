/* Aether — RHF, UHF, ROHF, RKS/LDA-X, canonical MP2 and SCS-MP2 for H through Ar.
 * Public coordinates are in Å. Integrals, basis centers, MO coefficients and
 * energies use atomic units. No network, WASM, or DOM dependency.
 *
 * STO-3G: Hehre, Stewart & Pople, J. Chem. Phys. 51, 2657 (1969).
 * Exponents and contractions, H–Ar, as tabulated by PySCF 2.14.0 (BSE).
 * https://github.com/pyscf/pyscf/tree/master/pyscf/gto/basis/pople-basis
 * https://raw.githubusercontent.com/pyscf/pyscf/master/pyscf/gto/basis/sto-3g.dat
 * Hermite expansion: McMurchie & Davidson, J. Comput. Phys. 26, 218 (1978).
 * https://gqcg-res.github.io/knowdes/the-mcmurchie-davidson-integral-scheme.html
 * CODATA 2022 https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf
 * Debye conversion https://cccbdb.nist.gov/debyex.asp
 */
;(() => {
  'use strict';
  const BOHR = 0.529177210544, DEBYE = 2.54174647, MAX_BASIS = 64;
  // The standalone chemistry API and CLI run without the site translation layer.
  const message=(english,japanese)=>globalThis.interfaceLanguage==='ja'?japanese:english;
  const tuningDefaults=Object.freeze({
    maxIterations:80,energyTolerance:1e-10,densityTolerance:1e-9,
    guess:'atomic',diis:true,diisStart:1,diisHistory:8,
    damping:0,dampingSteps:5,levelShift:0,screening:1e-14,symmetry:'auto',stateSearch:'auto'
  });
  const clock=()=>globalThis.performance?.now?.()??Date.now();
  function validateTuning(options={}) {
    if(!options||typeof options!=='object'||Array.isArray(options)||
      ![null,Object.prototype].includes(Object.getPrototypeOf(options)))throw Error('Expected an SCF settings object.');
    for(const key of Object.keys(options))if(key!=='iterationRules'&&!Object.hasOwn(tuningDefaults,key))throw Error('Unknown SCF setting: '+key);
    const t={...tuningDefaults,...options};
    if(Object.hasOwn(options,'iterationRules'))t.iterationRules=JSON.stringify(AetherSCFRules.parse(options.iterationRules));
    for(const [key,lo,hi,integral] of [
      ['maxIterations',1,1000,true],['energyTolerance',1e-13,1e-4],['densityTolerance',1e-12,1e-3],
      ['diisStart',1,100,true],['diisHistory',2,20,true],['damping',0,.95],['dampingSteps',0,100,true],
      ['levelShift',0,5],['screening',0,1e-6]
    ]) {
      const x=t[key];
      if(!Number.isFinite(x)||x<lo||x>hi||(integral&&!Number.isInteger(x)))
        throw Error(key+' must be '+(integral?'an integer ':'')+'between '+lo+' and '+hi+'.');
    }
    if(!['atomic','core'].includes(t.guess))throw Error('Choose an atomic or core SCF guess.');
    if(!['auto','first'].includes(t.stateSearch))throw Error('Set stateSearch to auto or first.');
    if(!['auto','off'].includes(t.symmetry))throw Error('Set symmetry to auto or off.');
    if(typeof t.diis!=='boolean')throw Error('DIIS must be enabled or disabled with a boolean.');
    return t;
  }
  const symbols=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const atomicNumbers = Object.freeze(Object.fromEntries(symbols.map((s,z)=>[s,z]).slice(1)));
  // Index by nuclear charge. Each shell is [l,[exponent,coefficient],...].
  const basisData = {
    'sto-3g':[
      null,
      [[0,[3.42525091,0.15432897],[0.62391373,0.53532814],[0.1688554,0.44463454]]],
      [[0,[6.36242139,0.15432897],[1.158923,0.53532814],[0.31364979,0.44463454]]],
      [[0,[16.119575,0.15432897],[2.9362007,0.53532814],[0.7946505,0.44463454]],[0,[0.6362897,-0.09996723],[0.1478601,0.39951283],[0.0480887,0.70011547]],[1,[0.6362897,0.15591627],[0.1478601,0.60768372],[0.0480887,0.39195739]]],
      [[0,[30.167871,0.15432897],[5.4951153,0.53532814],[1.4871927,0.44463454]],[0,[1.3148331,-0.09996723],[0.3055389,0.39951283],[0.0993707,0.70011547]],[1,[1.3148331,0.15591627],[0.3055389,0.60768372],[0.0993707,0.39195739]]],
      [[0,[48.791113,0.15432897],[8.8873622,0.53532814],[2.405267,0.44463454]],[0,[2.2369561,-0.09996723],[0.5198205,0.39951283],[0.1690618,0.70011547]],[1,[2.2369561,0.15591627],[0.5198205,0.60768372],[0.1690618,0.39195739]]],
      [[0,[71.616837,0.15432897],[13.045096,0.53532814],[3.5305122,0.44463454]],[0,[2.9412494,-0.09996723],[0.6834831,0.39951283],[0.2222899,0.70011547]],[1,[2.9412494,0.15591627],[0.6834831,0.60768372],[0.2222899,0.39195739]]],
      [[0,[99.106169,0.15432897],[18.052312,0.53532814],[4.8856602,0.44463454]],[0,[3.7804559,-0.09996723],[0.8784966,0.39951283],[0.2857144,0.70011547]],[1,[3.7804559,0.15591627],[0.8784966,0.60768372],[0.2857144,0.39195739]]],
      [[0,[130.70932,0.15432897],[23.808861,0.53532814],[6.4436083,0.44463454]],[0,[5.0331513,-0.09996723],[1.1695961,0.39951283],[0.380389,0.70011547]],[1,[5.0331513,0.15591627],[1.1695961,0.60768372],[0.380389,0.39195739]]],
      [[0,[166.67913,0.15432897],[30.360812,0.53532814],[8.2168207,0.44463454]],[0,[6.4648032,-0.09996723],[1.5022812,0.39951283],[0.4885885,0.70011547]],[1,[6.4648032,0.15591627],[1.5022812,0.60768372],[0.4885885,0.39195739]]],
      [[0,[207.01561,0.15432897],[37.708151,0.53532814],[10.205297,0.44463454]],[0,[8.2463151,-0.09996723],[1.9162662,0.39951283],[0.6232293,0.70011547]],[1,[8.2463151,0.15591627],[1.9162662,0.60768372],[0.6232293,0.39195739]]],
      [[0,[250.77243,0.1543289673],[45.678511,0.5353281423],[12.362388,0.4446345422]],[0,[12.040193,-0.09996722919],[2.7978819,0.3995128261],[0.909958,0.7001154689]],[0,[1.4787406,-0.219620369],[0.4125649,0.2255954336],[0.1614751,0.900398426]],[1,[12.040193,0.155916275],[2.7978819,0.6076837186],[0.909958,0.3919573931]],[1,[1.4787406,0.01058760429],[0.4125649,0.5951670053],[0.1614751,0.462001012]]],
      [[0,[299.2374,0.1543289673],[54.50647,0.5353281423],[14.75158,0.4446345422]],[0,[15.12182,-0.09996722919],[3.513987,0.3995128261],[1.142857,0.7001154689]],[0,[1.395448,-0.219620369],[0.389326,0.2255954336],[0.15238,0.900398426]],[1,[15.12182,0.155916275],[3.513987,0.6076837186],[1.142857,0.3919573931]],[1,[1.395448,0.01058760429],[0.389326,0.5951670053],[0.15238,0.462001012]]],
      [[0,[351.4214767,0.1543289673],[64.01186067,0.5353281423],[17.32410761,0.4446345422]],[0,[18.89939621,-0.09996722919],[4.391813233,0.3995128261],[1.42835397,0.7001154689]],[0,[1.395448293,-0.219620369],[0.3893265318,0.2255954336],[0.1523797659,0.900398426]],[1,[18.89939621,0.155916275],[4.391813233,0.6076837186],[1.42835397,0.3919573931]],[1,[1.395448293,0.01058760429],[0.3893265318,0.5951670053],[0.1523797659,0.462001012]]],
      [[0,[407.7975514,0.1543289673],[74.28083305,0.5353281423],[20.10329229,0.4446345422]],[0,[23.19365606,-0.09996722919],[5.389706871,0.3995128261],[1.752899952,0.7001154689]],[0,[1.478740622,-0.219620369],[0.4125648801,0.2255954336],[0.1614750979,0.900398426]],[1,[23.19365606,0.155916275],[5.389706871,0.6076837186],[1.752899952,0.3919573931]],[1,[1.478740622,0.01058760429],[0.4125648801,0.5951670053],[0.1614750979,0.462001012]]],
      [[0,[468.3656378,0.1543289673],[85.31338559,0.5353281423],[23.08913156,0.4446345422]],[0,[28.03263958,-0.09996722919],[6.514182577,0.3995128261],[2.118614352,0.7001154689]],[0,[1.743103231,-0.219620369],[0.4863213771,0.2255954336],[0.1903428909,0.900398426]],[1,[28.03263958,0.155916275],[6.514182577,0.6076837186],[2.118614352,0.3919573931]],[1,[1.743103231,0.01058760429],[0.4863213771,0.5951670053],[0.1903428909,0.462001012]]],
      [[0,[533.1257359,0.1543289673],[97.1095183,0.5353281423],[26.28162542,0.4446345422]],[0,[33.32975173,-0.09996722919],[7.745117521,0.3995128261],[2.518952599,0.7001154689]],[0,[2.029194274,-0.219620369],[0.5661400518,0.2255954336],[0.2215833792,0.900398426]],[1,[33.32975173,0.155916275],[7.745117521,0.6076837186],[2.518952599,0.3919573931]],[1,[2.029194274,0.01058760429],[0.5661400518,0.5951670053],[0.2215833792,0.462001012]]],
      [[0,[601.3456136,0.1543289673],[109.5358542,0.5353281423],[29.64467686,0.4446345422]],[0,[38.96041889,-0.09996722919],[9.053563477,0.3995128261],[2.944499834,0.7001154689]],[0,[2.129386495,-0.219620369],[0.5940934274,0.2255954336],[0.232524141,0.900398426]],[1,[38.96041889,0.155916275],[9.053563477,0.6076837186],[2.944499834,0.3919573931]],[1,[2.129386495,0.01058760429],[0.5940934274,0.5951670053],[0.232524141,0.462001012]]],
      [[0,[674.4465184,0.1543289673],[122.8512753,0.5353281423],[33.24834945,0.4446345422]],[0,[45.16424392,-0.09996722919],[10.495199,0.3995128261],[3.413364448,0.7001154689]],[0,[2.621366518,-0.219620369],[0.731354605,0.2255954336],[0.2862472356,0.900398426]],[1,[45.16424392,0.155916275],[10.495199,0.6076837186],[3.413364448,0.3919573931]],[1,[2.621366518,0.01058760429],[0.731354605,0.5951670053],[0.2862472356,0.462001012]]]
    ],
    '3-21g':[
      null,
      [[0,[5.447178,0.156285],[0.824547,0.904691]],[0,[0.183192,1]]],
      [[0,[13.6267,0.17523],[1.99935,0.893483]],[0,[0.382993,1]]],
      [[0,[36.8382,0.0696686],[5.48172,0.381346],[1.11327,0.681702]],[0,[0.540205,-0.263127],[0.102255,1.14339]],[0,[0.028565,1]],[1,[0.540205,0.161546],[0.102255,0.915663]],[1,[0.028565,1]]],
      [[0,[71.8876,0.0644263],[10.7289,0.366096],[2.22205,0.695934]],[0,[1.29548,-0.421064],[0.268881,1.22407]],[0,[0.07735,1]],[1,[1.29548,0.205132],[0.268881,0.882528]],[1,[0.07735,1]]],
      [[0,[116.434,0.0629605],[17.4314,0.363304],[3.68016,0.697255]],[0,[2.28187,-0.368662],[0.465248,1.19944]],[0,[0.124328,1]],[1,[2.28187,0.231152],[0.465248,0.866764]],[1,[0.124328,1]]],
      [[0,[172.256,0.0617669],[25.9109,0.358794],[5.53335,0.700713]],[0,[3.66498,-0.395897],[0.770545,1.21584]],[0,[0.195857,1]],[1,[3.66498,0.23646],[0.770545,0.860619]],[1,[0.195857,1]]],
      [[0,[242.766,0.0598657],[36.4851,0.352955],[7.81449,0.706513]],[0,[5.42522,-0.413301],[1.14915,1.22442]],[0,[0.283205,1]],[1,[5.42522,0.237972],[1.14915,0.858953]],[1,[0.283205,1]]],
      [[0,[322.037,0.0592394],[48.4308,0.3515],[10.4206,0.707658]],[0,[7.40294,-0.404453],[1.5762,1.22156]],[0,[0.373684,1]],[1,[7.40294,0.244586],[1.5762,0.853955]],[1,[0.373684,1]]],
      [[0,[413.801,0.0585483],[62.2446,0.349308],[13.434,0.709632]],[0,[9.77759,-0.407327],[2.08617,1.22314]],[0,[0.482383,1]],[1,[9.77759,0.24668],[2.08617,0.852321]],[1,[0.482383,1]]],
      [[0,[515.724,0.058143],[77.6538,0.347951],[16.8136,0.710714]],[0,[12.483,-0.409922],[2.66451,1.22431]],[0,[0.60625,1]],[1,[12.483,0.24746],[2.66451,0.851743]],[1,[0.60625,1]]],
      [[0,[547.613,0.0674911],[82.0678,0.393505],[17.6917,0.665605]],[0,[17.5407,-0.111937],[3.79398,0.254654],[0.906441,0.844417]],[0,[0.501824,-0.21966],[0.0609458,1.08912]],[0,[0.0244349,1]],[1,[17.5407,0.128233],[3.79398,0.471533],[0.906441,0.604273]],[1,[0.501824,0.0090665],[0.0609458,0.997202]],[1,[0.0244349,1]]],
      [[0,[652.841,0.0675982],[98.3805,0.391778],[21.2996,0.666661]],[0,[23.3727,-0.110246],[5.19953,0.184119],[1.31508,0.896399]],[0,[0.611349,-0.361101],[0.141841,1.21505]],[0,[0.0464011,1]],[1,[23.3727,0.121014],[5.19953,0.46281],[1.31508,0.606907]],[1,[0.611349,0.0242633],[0.141841,0.986673]],[1,[0.0464011,1]]],
      [[0,[775.737,0.0668347],[116.952,0.389061],[25.3326,0.669468]],[0,[29.4796,-0.107902],[6.63314,0.146245],[1.72675,0.92373]],[0,[0.94616,-0.320327],[0.202506,1.18412]],[0,[0.0639088,1]],[1,[29.4796,0.117574],[6.63314,0.461174],[1.72675,0.605535]],[1,[0.94616,0.0519383],[0.202506,0.97266]],[1,[0.0639088,1]]],
      [[0,[910.655,0.0660823],[137.336,0.386229],[29.7601,0.67238]],[0,[36.6716,-0.104511],[8.31729,0.10741],[2.21645,0.951446]],[0,[1.07913,-0.376108],[0.302422,1.25165]],[0,[0.0933392,1]],[1,[36.6716,0.113355],[8.31729,0.457578],[2.21645,0.607427]],[1,[1.07913,0.067103],[0.302422,0.956883]],[1,[0.0933392,1]]],
      [[0,[1054.9,0.065541],[159.195,0.384036],[34.5304,0.674541]],[0,[44.2866,-0.10213],[10.1019,0.081592],[2.73997,0.969788]],[0,[1.21865,-0.371495],[0.395546,1.27099]],[0,[0.122811,1]],[1,[44.2866,0.110851],[10.1019,0.456495],[2.73997,0.606936]],[1,[1.21865,0.091582],[0.395546,0.934924]],[1,[0.122811,1]]],
      [[0,[1210.62,0.065007],[182.747,0.38204],[39.6673,0.676545]],[0,[52.2236,-0.10031],[11.9629,0.065088],[3.28911,0.981455]],[0,[1.22384,-0.286089],[0.457303,1.22806]],[0,[0.142269,1]],[1,[52.2236,0.109646],[11.9629,0.457649],[3.28911,0.604261]],[1,[1.22384,0.164777],[0.457303,0.870855]],[1,[0.142269,1]]],
      [[0,[1376.4,0.0645827],[207.857,0.380363],[45.1554,0.67819]],[0,[60.8014,-0.0987639],[13.9765,0.0511338],[3.8871,0.991337]],[0,[1.35299,-0.222401],[0.526955,1.18252]],[0,[0.166714,1]],[1,[60.8014,0.108598],[13.9765,0.458682],[3.8871,0.601962]],[1,[1.35299,0.219216],[0.526955,0.822321]],[1,[0.166714,1]]],
      [[0,[1553.71,0.0641707],[234.678,0.378797],[51.0121,0.679752]],[0,[70.0453,-0.0974661],[16.1473,0.0390569],[4.53492,0.999916]],[0,[1.54209,-0.176866],[0.607267,1.1469]],[0,[0.195373,1]],[1,[70.0453,0.107619],[16.1473,0.459576],[4.53492,0.600041]],[1,[1.54209,0.255687],[0.607267,0.789842]],[1,[0.195373,1]]]
    ],
    '6-31g':[
      null,
      [[0,[18.731137,0.0334946],[2.8253937,0.23472695],[0.6401217,0.81375733]],[0,[0.1612778,1]]],
      [[0,[38.421634,0.023766],[5.77803,0.154679],[1.241774,0.46963]],[0,[0.297964,1]]],
      [[0,[642.41892,0.0021426],[96.798515,0.0162089],[22.091121,0.0773156],[6.2010703,0.245786],[1.9351177,0.470189],[0.6367358,0.3454708]],[0,[2.3249184,-0.0350917],[0.6324306,-0.1912328],[0.0790534,1.0839878]],[0,[0.035962,1]],[1,[2.3249184,0.0089415],[0.6324306,0.1410095],[0.0790534,0.9453637]],[1,[0.035962,1]]],
      [[0,[1264.5857,0.0019448],[189.93681,0.0148351],[43.159089,0.0720906],[12.098663,0.2371542],[3.8063232,0.4691987],[1.2728903,0.3565202]],[0,[3.1964631,-0.1126487],[0.7478133,-0.2295064],[0.2199663,1.1869167]],[0,[0.0823099,1]],[1,[3.1964631,0.0559802],[0.7478133,0.2615506],[0.2199663,0.7939723]],[1,[0.0823099,1]]],
      [[0,[2068.8823,0.0018663],[310.64957,0.0142515],[70.683033,0.0695516],[19.86108,0.2325729],[6.2993048,0.4670787],[2.127027,0.3634314]],[0,[4.727971,-0.1303938],[1.1903377,-0.1307889],[0.3594117,1.1309444]],[0,[0.1267512,1]],[1,[4.727971,0.0745976],[1.1903377,0.3078467],[0.3594117,0.7434568]],[1,[0.1267512,1]]],
      [[0,[3047.5249,0.0018347],[457.36951,0.0140373],[103.94869,0.0688426],[29.210155,0.2321844],[9.286663,0.4679413],[3.163927,0.362312]],[0,[7.8682724,-0.1193324],[1.8812885,-0.1608542],[0.5442493,1.1434564]],[0,[0.1687144,1]],[1,[7.8682724,0.0689991],[1.8812885,0.316424],[0.5442493,0.7443083]],[1,[0.1687144,1]]],
      [[0,[4173.511,0.0018348],[627.4579,0.013995],[142.9021,0.068587],[40.23433,0.232241],[12.82021,0.46907],[4.390437,0.360455]],[0,[11.626358,-0.114961],[2.71628,-0.169118],[0.772218,1.145852]],[0,[0.2120313,1]],[1,[11.626358,0.06758],[2.71628,0.323907],[0.772218,0.740895]],[1,[0.2120313,1]]],
      [[0,[5484.6717,0.0018311],[825.23495,0.0139501],[188.04696,0.0684451],[52.9645,0.2327143],[16.89757,0.470193],[5.7996353,0.3585209]],[0,[15.539616,-0.1107775],[3.5999336,-0.1480263],[1.0137618,1.130767]],[0,[0.2700058,1]],[1,[15.539616,0.0708743],[3.5999336,0.3397528],[1.0137618,0.7271586]],[1,[0.2700058,1]]],
      [[0,[7001.71309,0.0018196169],[1051.36609,0.0139160796],[239.28569,0.0684053245],[67.3974453,0.23318576],[21.5199573,0.471267439],[7.4031013,0.356618546]],[0,[20.8479528,-0.108506975],[4.80830834,-0.146451658],[1.34406986,1.12868858]],[0,[0.358151393,1]],[1,[20.8479528,0.0716287243],[4.80830834,0.345912103],[1.34406986,0.722469957]],[1,[0.358151393,1]]],
      [[0,[8425.85153,0.0018843481],[1268.5194,0.0143368994],[289.621414,0.0701096233],[81.859004,0.237373266],[26.2515079,0.473007126],[9.09472051,0.348401241]],[0,[26.532131,-0.107118287],[6.10175501,-0.146163821],[1.69627153,1.1277735]],[0,[0.4458187,1]],[1,[26.532131,0.0719095885],[6.10175501,0.349513372],[1.69627153,0.719940512]],[1,[0.4458187,1]]],
      [[0,[9993.2,0.0019377],[1499.89,0.014807],[341.951,0.072706],[94.6797,0.252629],[29.7345,0.493242],[10.0063,0.313169]],[0,[150.963,-0.0035421],[35.5878,-0.043959],[11.1683,-0.1097521],[3.90201,0.187398],[1.38177,0.646699],[0.466382,0.306058]],[0,[0.497966,-0.248503],[0.084353,-0.131704],[0.066635,1.23352]],[0,[0.0259544,1]],[1,[150.963,0.0050017],[35.5878,0.035511],[11.1683,0.142825],[3.90201,0.33862],[1.38177,0.451579],[0.466382,0.273271]],[1,[0.497966,-0.023023],[0.084353,0.950359],[0.066635,0.059858]],[1,[0.0259544,1]]],
      [[0,[11722.8,0.0019778],[1759.93,0.015114],[400.846,0.073911],[112.807,0.249191],[35.9997,0.487928],[12.1828,0.319662]],[0,[189.18,-0.0032372],[45.2119,-0.041008],[14.3563,-0.1126],[5.13886,0.148633],[1.90652,0.616497],[0.705887,0.364829]],[0,[0.92934,-0.21229],[0.269035,-0.107985],[0.117379,1.17584]],[0,[0.0421061,1]],[1,[189.18,0.0049281],[45.2119,0.034989],[14.3563,0.140725],[5.13886,0.333642],[1.90652,0.44494],[0.705887,0.269254]],[1,[0.92934,-0.022419],[0.269035,0.19227],[0.117379,0.846181]],[1,[0.0421061,1]]],
      [[0,[13983.1,0.00194267],[2098.75,0.0148599],[477.705,0.0728494],[134.36,0.24683],[42.8709,0.487258],[14.5189,0.323496]],[0,[239.668,-0.00292619],[57.4419,-0.037408],[18.2859,-0.114487],[6.59914,0.115635],[2.49049,0.612595],[0.94454,0.393799]],[0,[1.2779,-0.227606],[0.39759,0.00144583],[0.160095,1.09279]],[0,[0.0556577,1]],[1,[239.668,0.00460285],[57.4419,0.033199],[18.2859,0.136282],[6.59914,0.330476],[2.49049,0.449146],[0.94454,0.265704]],[1,[1.2779,-0.017513],[0.39759,0.244533],[0.160095,0.804934]],[1,[0.0556577,1]]],
      [[0,[16115.9,0.00195948],[2425.58,0.0149288],[553.867,0.0728478],[156.34,0.24613],[50.0683,0.485914],[17.0178,0.325002]],[0,[292.718,-0.00278094],[69.8731,-0.0357146],[22.3363,-0.114985],[8.15039,0.0935634],[3.13458,0.603017],[1.22543,0.418959]],[0,[1.72738,-0.24463],[0.572922,0.00431572],[0.222192,1.09818]],[0,[0.0778369,1]],[1,[292.718,0.00443826],[69.8731,0.0326679],[22.3363,0.134721],[8.15039,0.328678],[3.13458,0.44964],[1.22543,0.261372]],[1,[1.72738,-0.0177951],[0.572922,0.253539],[0.222192,0.800669]],[1,[0.0778369,1]]],
      [[0,[19413.3,0.0018516],[2909.42,0.0142062],[661.364,0.0699995],[185.759,0.240079],[59.1943,0.484762],[20.031,0.3352]],[0,[339.478,-0.00278217],[81.0101,-0.0360499],[25.878,-0.116631],[9.45221,0.0968328],[3.66566,0.614418],[1.46746,0.403798]],[0,[2.15623,-0.252923],[0.748997,0.0328517],[0.283145,1.08125]],[0,[0.0998317,1]],[1,[339.478,0.00456462],[81.0101,0.0336936],[25.878,0.139755],[9.45221,0.339362],[3.66566,0.450921],[1.46746,0.238586]],[1,[2.15623,-0.0177653],[0.748997,0.274058],[0.283145,0.785421]],[1,[0.0998317,1]]],
      [[0,[21917.1,0.001869],[3301.49,0.01423],[754.146,0.069696],[212.711,0.238487],[67.9896,0.483307],[23.0515,0.338074]],[0,[423.735,-0.0023767],[100.71,-0.031693],[32.1599,-0.113317],[11.8079,0.05609],[4.6311,0.592255],[1.87025,0.455006]],[0,[2.61584,-0.250374],[0.922167,0.066957],[0.341287,1.05451]],[0,[0.117167,1]],[1,[423.735,0.004061],[100.71,0.030681],[32.1599,0.130452],[11.8079,0.327205],[4.6311,0.452851],[1.87025,0.256042]],[1,[2.61584,-0.014511],[0.922167,0.310263],[0.341287,0.754483]],[1,[0.117167,1]]],
      [[0,[25180.1,0.001833],[3780.35,0.014034],[860.474,0.069097],[242.145,0.237452],[77.3349,0.483034],[26.247,0.339856]],[0,[491.765,-0.0022974],[116.984,-0.030714],[37.4153,-0.112528],[13.7834,0.045016],[5.45215,0.589353],[2.22588,0.465206]],[0,[3.18649,-0.25183],[1.14427,0.061589],[0.420377,1.06018]],[0,[0.142657,1]],[1,[491.765,0.0039894],[116.984,0.030318],[37.4153,0.12988],[13.7834,0.327951],[5.45215,0.453527],[2.22588,0.252154]],[1,[3.18649,-0.014299],[1.14427,0.323572],[0.420377,0.743507]],[1,[0.142657,1]]],
      [[0,[28348.3,0.00182526],[4257.62,0.0139686],[969.857,0.0687073],[273.263,0.236204],[87.3695,0.482214],[29.6867,0.342043]],[0,[575.891,-0.00215972],[136.816,-0.0290775],[43.8098,-0.110827],[16.2094,0.0276999],[6.46084,0.577613],[2.65114,0.488688]],[0,[3.86028,-0.255592],[1.41373,0.0378066],[0.516646,1.08056]],[0,[0.173888,1]],[1,[575.891,0.00380665],[136.816,0.0292305],[43.8098,0.126467],[16.2094,0.32351],[6.46084,0.454896],[2.65114,0.25663]],[1,[3.86028,-0.0159197],[1.41373,0.324646],[0.516646,0.74399]],[1,[0.173888,1]]]
    ]
  };
  function canonicalBasis(value='sto-3g') {
    const key = typeof value==='string' ? value.toLowerCase() : '';
    if (!Object.hasOwn(basisData,key)) throw Error(message(`Choose STO-3G, 3-21G or 6-31G as the basis set.`,'使用できる基底は STO-3G、3-21G、6-31G です。'));
    return key;
  }
  function countBasis(atoms,basisSet) {
    const family = basisData[canonicalBasis(basisSet)];
    return atoms.reduce((count,a)=>{
      if (!a || !Object.hasOwn(atomicNumbers,a.el)) throw Error(message(`Choose an element from H through Ar.`,'H〜Ar までの元素を指定してください。'));
      return count + family[atomicNumbers[a.el]].reduce((n,shell)=>n+(shell[0]?3:1),0);
    },0);
  }
  function makeBasis(nuclei,basisSet) {
    const basis = [];
    for (const [atom, {Z,r}] of nuclei.entries()) {
      const count=[0,1];
      for (const [l,...shell] of basisData[basisSet][Z]) {
        const alpha = shell.map(pair=>pair[0]), c = shell.map(pair=>pair[1]);
        let norm2 = 0;
        for (let i = 0; i < alpha.length; i++) for (let j = 0; j < alpha.length; j++) {
          const t = 2 * Math.sqrt(alpha[i] * alpha[j]) / (alpha[i] + alpha[j]);
          norm2 += c[i] * c[j] * t ** (l+1.5);
        }
        const w = alpha.map((a, i) => c[i] * (2*a/Math.PI)**0.75 *
          Math.sqrt((l === 0 ? 1 : 4*a) / norm2));
        const number=++count[l];
        for(const axis of (l?[0,1,2]:[-1])) {
          const label=number+(l?'p'+'xyz'[axis]:'s');
          basis.push({atom, r, axis, alpha, w, label});
        }
      }
    }
    return basis;
  }
  function basisValue(b,x,y,z) {
    const {r,axis,alpha,w}=b;
    const dx=x-r[0],dy=y-r[1],dz=z-r[2],t=-(dx*dx+dy*dy+dz*dz);
    let p=axis<0?1:axis===0?dx:axis===1?dy:dz;
    if(axis===-2){
      p=0;
      for(let i=0;i<b.terms.length;i++){
        const v=b.terms[i];
        p+=v[0]*dx**v[1]*dy**v[2]*dz**v[3];
      }
    }
    let value=0;
    for(let j=0;j<alpha.length;j++) value+=w[j]*Math.exp(alpha[j]*t);
    return p*value;
  }
  function evaluate(basis, coefficients, x, y, z) {
    x /= BOHR; y /= BOHR; z /= BOHR;
    let value = 0;
    for (let i = 0; i < basis.length; i++) {
      if (Math.abs(coefficients[i]) >= 1e-14) value+=coefficients[i]*basisValue(basis[i],x,y,z);
    }
    return value;
  }
  // Evaluate every AO just once per point. Return e / bohr³.
  function density(basis,orbitals,x,y,z,spin=false) {
    x /= BOHR; y /= BOHR; z /= BOHR;
    const ao = new Float64Array(basis.length);
    for(let i=0;i<basis.length;i++) ao[i]=basisValue(basis[i],x,y,z);
    let rho=0;
    for (const o of orbitals) {
      if (!o.occupation) continue;
      const weight=spin?(o.spin==='alpha'?1:o.spin==='beta'?-1:0):1;
      if (weight) rho+=weight*o.occupation*dot(ao,o.coefficients)**2;
    }
    return rho;
  }
  function spinDensity(basis,orbitals,x,y,z) { return density(basis,orbitals,x,y,z,true); }

  function makeDensityEvaluator(basis,orbitals,spin=false) {
    const ao=new Float64Array(basis.length);
    const occupied=orbitals.filter(o=>o.occupation && (!spin||o.spin)).map(o=>({
      coefficients:Float64Array.from(o.coefficients),
      weight:o.occupation*(spin && o.spin==='beta'?-1:1)
    }));
    if (!occupied.length) return ()=>0;
    return function densityAt(x,y,z) {
      x/=BOHR; y/=BOHR; z/=BOHR;
      for(let i=0;i<ao.length;i++) ao[i]=basisValue(basis[i],x,y,z);
      let rho=0;
      for(const {weight,coefficients} of occupied) rho+=weight*dot(ao,coefficients)**2;
      return rho;
    };
  }

  // Pair-density Coulomb potential at a point, in Hartree per elementary
  // positive charge. Fold all contracted density coefficients into shared
  // Hermite products once. The resulting field uses the analytic nuclear
  // attraction integrals, including the p terms, with no fitted point charges.
  // Imported pure and Cartesian D/F/G orbitals are expanded into normalized
  // monomials at read time. Form Hermite products through total order eight,
  // grouped by Gaussian product center before visiting the surface points.
  function angularPotential(atoms,basis,orbitals){
    if(basis.length>256)throw Error('D/F/G potential preview supports up to 256 AOs. Use a precomputed ESP Cube for larger files.');
    if(!table)initBoys();
    const groups=new Map(),active=orbitals.filter(o=>o.occupation);
    const polys=basis.map(b=>b.terms||[[1,+(b.axis===0),+(b.axis===1),+(b.axis===2)]]);
    const nuclei=atoms.map(a=>[atomicNumbers[a.el]??globalThis.Molecule?.elements.indexOf(a.el),a.x/BOHR,a.y/BOHR,a.z/BOHR]);
    function expansion(i,j,pa,pb,v){
      let a=[1];
      for(let k=0;k<i+j;k++){
        const b=new Float64Array(a.length+1),s=k<i?pa:pb;
        for(let t=0;t<a.length;t++){
          b[t+1]+=v*a[t];b[t]+=s*a[t];if(t)b[t-1]+=t*a[t];
        }
        a=b;
      }
      return a;
    }
    let work=0;
    for(let i=0;i<basis.length;i++)for(let j=0;j<=i;j++){
      let rho=0;
      for(const o of active)rho+=o.occupation*o.coefficients[i]*o.coefficients[j];
      if(!rho)continue;
      const a=basis[i],b=basis[j],d2=a.r.reduce((s,x,k)=>s+(x-b.r[k])**2,0);
      for(let u=0;u<a.alpha.length;u++)for(let v=0;v<b.alpha.length;v++){
        const aa=a.alpha[u],bb=b.alpha[v],p=aa+bb,q=aa*bb/p;
        if(q*d2>100)continue;
        const xyz=a.r.map((x,k)=>(aa*x+bb*b.r[k])/p);
        const key=p+'/'+xyz.join('/');
        if(!groups.has(key))groups.set(key,{p,xyz,coeff:new Map()});
        const group=groups.get(key);
        const weight=-2*Math.PI/p*rho*(i===j?1:2)*a.w[u]*b.w[v]*Math.exp(-q*d2);
        for(const f of polys[i])for(const g of polys[j]){
          if(++work>1500000||groups.size>16000)throw Error('ESP expansion too large. Reduce the basis or supply a Cube.');
          const [x,y,z]=xyz.map((r,k)=>expansion(f[k+1],g[k+1],r-a.r[k],r-b.r[k],.5/p));
          for(let a=0;a<x.length;a++)if(x[a])for(let b=0;b<y.length;b++)if(y[b])for(let c=0;c<z.length;c++)if(z[c]){
            const code=100*a+10*b+c;
            group.coeff.set(code,(group.coeff.get(code)||0)+weight*f[0]*g[0]*x[a]*y[b]*z[c]);
          }
        }
      }
    }
    function derivative(n){
      const pieces=[];let factor=1;
      for(let k=0;2*k<=n;k++){
        pieces.push([n-2*k,k,factor]);factor*=(n-2*k)*(n-2*k-1)/(2*(k+1));
      }
      return pieces;
    }
    const slices=Array.from({length:10},(_,i)=>derivative(i));
    function compile(coeff,increment){
      const map=new Map();
      for(const [index,w] of coeff){
        const code=index+increment,x=Math.floor(code/100),y=Math.floor(code/10)%10,z=code%10;
        for(const [i,a,c] of slices[x])for(const [j,b,d] of slices[y])for(const [k,e,f] of slices[z]){
          const key=i*1000+j*100+k*10+x+y+z-a-b-e;
          map.set(key,(map.get(key)||0)+w*c*d*f);
        }
      }
      const terms=[];let order=0;
      for(const [key,w] of map)if(w){
        const n=key%10;order=Math.max(order,n);
        terms.push(w,Math.floor(key/1000),Math.floor(key/100)%10,Math.floor(key/10)%10,n);
      }
      return {terms:Float64Array.from(terms),order};
    }
    const products=[...groups.values()];
    for(const g of products)g.expansion=[compile(g.coeff,0)];
    const X=new Float64Array(10),Y=new Float64Array(10),Z=new Float64Array(10);
    X[0]=Y[0]=Z[0]=1;
    function at(x,y,z,axis=0){
      x/=BOHR;y/=BOHR;z/=BOHR;
      let value=0;
      for(const a of nuclei){
        const d=(a[1]-x)**2+(a[2]-y)**2+(a[3]-z)**2;
        value+=axis?a[0]*(a[axis]-[0,x,y,z][axis])/d**1.5:a[0]/Math.sqrt(d);
      }
      let electronic=0;
      for(const g of products){
        const {terms,order}=g.expansion[axis]??=compile(g.coeff,[0,100,10,1][axis]);
        const dx=g.xyz[0]-x,dy=g.xyz[1]-y,dz=g.xyz[2]-z;
        radial(g.p,dx*dx+dy*dy+dz*dz,order);
        for(let i=1;i<=order;i++){X[i]=X[i-1]*dx;Y[i]=Y[i-1]*dy;Z[i]=Z[i-1]*dz}
        for(let i=0;i<terms.length;i+=5)
          electronic+=terms[i]*X[terms[i+1]]*Y[terms[i+2]]*Z[terms[i+3]]*R[terms[i+4]];
      }
      return axis?(value-electronic)/BOHR:value+electronic;
    }
    const potential=(x,y,z)=>at(x,y,z);
    potential.gradient=(x,y,z)=>[1,2,3].map(k=>at(x,y,z,k));
    return potential;
  }

  function makePotentialEvaluator({atoms,basis,orbitals}) {
    if(basis.some(b=>b.axis===-2))return angularPotential(atoms,basis,orbitals);
    if (!table) initBoys();
    const nuclei=atoms.map(a=>({Z:atomicNumbers[a.el],x:a.x/BOHR,y:a.y/BOHR,z:a.z/BOHR}));
    const groups=new Map();
    for(let i=0;i<basis.length;i++) for(let j=0;j<=i;j++) {
      let density=0;
      for(const o of orbitals) density+=o.occupation*o.coefficients[i]*o.coefficients[j];
      if (!density) continue;
      const pair=makePair(basis[i],basis[j],[]);
      for(const {p,x,y,z,e,code,weight} of pair.primitives) {
        const key=p+'/'+x+'/'+y+'/'+z;
        let group=groups.get(key);
        if (!group) {group={p,x,y,z,c:new Float64Array(51)};groups.set(key,group);}
        const scale=-2*Math.PI*weight*density*(i===j?1:2);
        for(let k=0;k<e.length;k++) group.c[code[k]]+=scale*e[k];
      }
    }
    const products=[];
    for(const {p,x,y,z,c} of groups.values()) {
      const order=c[2]||c[6]||c[10]||c[26]||c[30]||c[50]?2:c[1]||c[5]||c[25]?1:0;
      if (order||c[0]) products.push({p,x,y,z,c,order,trace:c[2]+c[10]+c[50]});
    }
    function potentialAt(x,y,z) {
      x/=BOHR; y/=BOHR; z/=BOHR;
      let value=0;
      for(const a of nuclei) value+=a.Z/Math.hypot(x-a.x,y-a.y,z-a.z);
      for(const q of products) {
        const dx=q.x-x,dy=q.y-y,dz=q.z-z,c=q.c;
        radial(q.p,dx*dx+dy*dy+dz*dz,q.order);
        value+=c[0]*R[0];
        if(q.order) value+=R[1]*(q.trace+c[1]*dx+c[5]*dy+c[25]*dz);
        if(q.order===2) value+=R[2]*(dx*(c[2]*dx+c[6]*dy+c[26]*dz)+
          dy*(c[10]*dy+c[30]*dz)+c[50]*dz*dz);
      }
      return value;
    }
    // Apply the same analytic s/p expansion to a tile of surface crossings.
    // Product data stay in registers across the tile. The Boys interpolation
    // order, far-field threshold and summation order match the scalar path.
    function boys(k,d){
      return table[k]+d*(table[k+1]+d/2*(table[k+2]+d/3*(table[k+3]+
        d/4*(table[k+4]+d/5*(table[k+5]+d/6*table[k+6])))));
    }
    potentialAt.surface=(points,center)=>{
      const count=points.length/7,out=new Float32Array(count),tile=384;
      const X=new Float64Array(tile),Y=new Float64Array(tile),Z=new Float64Array(tile),V=new Float64Array(tile);
      for(let start=0;start<count;start+=tile){
        const n=Math.min(tile,count-start);
        for(let i=0,k=start*7;i<n;i++,k+=7){
          X[i]=(points[k]+center[0])/BOHR;
          Y[i]=(points[k+1]+center[1])/BOHR;
          Z[i]=(points[k+2]+center[2])/BOHR;
          V[i]=0;
        }
        for(const a of nuclei)for(let i=0;i<n;i++){
          const dx=X[i]-a.x,dy=Y[i]-a.y,dz=Z[i]-a.z;
          V[i]+=a.Z/Math.sqrt(dx*dx+dy*dy+dz*dz);
        }
        for(let j=0;j<products.length;j++){
          const {x,y,z,p,order,c,trace}=products[j];
          const s=c[0],px=c[1],py=c[5],pz=c[25],xx=c[2],xy=c[6],xz=c[26],yy=c[10],yz=c[30],zz=c[50];
          const scale=-2*p;
          for(let i=0;i<n;i++){
            const dx=x-X[i],dy=y-Y[i],dz=z-Z[i],r=dx*dx+dy*dy+dz*dz,t=p*r;
            let f0,f1=0,f2=0;
            if(t>=48){
              f0=.5*Math.sqrt(Math.PI/t);
              if(order)f1=-f0/r;
              if(order===2)f2=-3*f1/r;
            }else{
              const index=Math.round(t*32),k=index*16,d=index/32-t;
              f0=boys(k,d);
              if(order)f1=scale*boys(k+1,d);
              if(order===2)f2=scale*scale*boys(k+2,d);
            }
            let v=V[i]+s*f0;
            if(order)v+=f1*(trace+px*dx+py*dy+pz*dz);
            if(order===2)v+=f2*(dx*(xx*dx+xy*dy+xz*dz)+dy*(yy*dy+yz*dz)+zz*dz*dz);
            V[i]=v;
          }
        }
        for(let i=0;i<n;i++)out[start+i]=V[i];
      }
      return out;
    };
    // Derivative with respect to the observation point, per Å. Increment
    // the Hermite index on the product center, then apply the opposite sign.
    potentialAt.gradient=(x,y,z)=>{
      x/=BOHR; y/=BOHR; z/=BOHR;
      const d=[0,0,0];
      for(const a of nuclei) {
        const dx=a.x-x,dy=a.y-y,dz=a.z-z,t=a.Z/(dx*dx+dy*dy+dz*dz)**1.5;
        d[0]+=t*dx; d[1]+=t*dy; d[2]+=t*dz;
      }
      for(const q of products) {
        const dx=q.x-x,dy=q.y-y,dz=q.z-z;
        radial(q.p,dx*dx+dy*dy+dz*dz,q.order+1);
        for(const k of [0,1,5,25,2,6,10,26,30,50]) if(q.c[k]) {
          d[0]-=q.c[k]*hermite(k+1,dx,dy,dz);
          d[1]-=q.c[k]*hermite(k+5,dx,dy,dz);
          d[2]-=q.c[k]*hermite(k+25,dx,dy,dz);
        }
      }
      return d.map(v=>v/BOHR);
    };
    return potentialAt;
  }

  // Boys integral F_m(T) = integral from 0 to 1 of u^(2m) exp(-T u²) du.
  // Precompute F_0..F_15 by downward recurrence on a 1/32 grid. Local Taylor
  // expansion uses dF_m/dT = -F_(m+1). The largest offset is 1/64.
  let table;
  function initBoys() {
    table = new Float64Array(16 * (48*32 + 1));
    for (let i = 0; i <= 48*32; i++) {
      const t = i/32, e = Math.exp(-t);
      let f = 0;
      for (let m = 150; m >= 0; m--) {
        f = (2*t*f + e) / (2*m + 1);
        if (m <= 15) table[i*16 + m] = f;
      }
    }
  }
  // Scratch space for radial derivatives of a single primitive product.
  const R = new Float64Array(10);
  function radial(rho, d2, order) {
    const t = rho*d2;
    if (t >= 48) {
      // Replacing the upper integration limit by infinity is below roundoff.
      R[0] = 0.5 * Math.sqrt(Math.PI/t);
      for (let m = 1; m <= order; m++) R[m] = -(2*m-1) * R[m-1] / d2;
      return;
    }
    const grid = Math.round(t*32), d = grid/32 - t;
    let scale = 1;
    for (let m = 0, k = grid * 16; m <= order; m++, k++) {
      R[m] = scale * (table[k] + d*(table[k+1] + d/2*(table[k+2] + d/3*(table[k+3]
        + d/4*(table[k+4] + d/5*(table[k+5] + d/6*table[k+6]))))));
      scale *= -2*rho;
    }
  }

  // Derivatives of F_0(rho |P-Q|²) with respect to P. For s/p quartets
  // they stop at order four. Encode dx^i dy^j dz^k as i + 5j + 25k.
  function hermite(code, x, y, z) {
    switch (code) {
      case 0: return R[0];
      case 1: return x*R[1];
      case 5: return y*R[1];
      case 25: return z*R[1];
      case 2: return x*x*R[2] + R[1];
      case 10: return y*y*R[2] + R[1];
      case 50: return z*z*R[2] + R[1];
      case 6: return x*y*R[2];
      case 26: return x*z*R[2];
      case 30: return y*z*R[2];
      case 3: return x*(x*x*R[3] + 3*R[2]);
      case 15: return y*(y*y*R[3] + 3*R[2]);
      case 75: return z*(z*z*R[3] + 3*R[2]);
      case 7: return y*(x*x*R[3] + R[2]);
      case 27: return z*(x*x*R[3] + R[2]);
      case 11: return x*(y*y*R[3] + R[2]);
      case 35: return z*(y*y*R[3] + R[2]);
      case 51: return x*(z*z*R[3] + R[2]);
      case 55: return y*(z*z*R[3] + R[2]);
      case 31: return x*y*z*R[3];
      case 4: return x*x*(x*x*R[4] + 6*R[3]) + 3*R[2];
      case 20: return y*y*(y*y*R[4] + 6*R[3]) + 3*R[2];
      case 100: return z*z*(z*z*R[4] + 6*R[3]) + 3*R[2];
      case 8: return x*y*(x*x*R[4] + 3*R[3]);
      case 28: return x*z*(x*x*R[4] + 3*R[3]);
      case 16: return y*x*(y*y*R[4] + 3*R[3]);
      case 40: return y*z*(y*y*R[4] + 3*R[3]);
      case 76: return z*x*(z*z*R[4] + 3*R[3]);
      case 80: return z*y*(z*z*R[4] + 3*R[3]);
      case 12: return x*x*y*y*R[4] + (x*x+y*y)*R[3] + R[2];
      case 52: return x*x*z*z*R[4] + (x*x+z*z)*R[3] + R[2];
      case 60: return y*y*z*z*R[4] + (y*y+z*z)*R[3] + R[2];
      case 32: return y*z*(x*x*R[4] + R[3]);
      case 36: return x*z*(y*y*R[4] + R[3]);
      case 56: return x*y*(z*z*R[4] + R[3]);
      default: throw new Error(message(`Gaussian integral order is outside the supported range.`,'ガウス積分の次数が範囲外です。'));
    }
  }

  // Gaussian moment of (x-A)^i (x-B)^j for i <= 1 and j <= 3.
  function moment(a, b, v, i, j) {
    if (j === 0) return i ? a : 1;
    if (j === 1) return i ? a*b + v : b;
    if (j === 2) return i ? a*(b*b+v) + 2*v*b : b*b+v;
    return i ? a*b*(b*b+3*v) + 3*v*(b*b+v) : b*(b*b+3*v);
  }

  function makePair(A, B, nuclei) {
    const u = A.axis, v = B.axis, order = Number(u >= 0) + Number(v >= 0);
    const distance2 = A.r.reduce((d, r, i) => d + (r-B.r[i])**2, 0);
    const primitives = [], dip = [0,0,0], codes = [1,5,25];
    const P=[0,0,0],da=[0,0,0],db=[0,0,0],base=[0,0,0],high=[0,0,0];
    let overlap = 0, core = 0, kineticEnergy = 0, embedding = 0;
    for (let g = 0; g < A.alpha.length; g++) for (let h = 0; h < B.alpha.length; h++) {
      const a = A.alpha[g], b = B.alpha[h], p = a+b, variance = 0.5/p;
      if (a*b/p*distance2>90) continue;
      const pref = A.w[g]*B.w[h] * Math.exp(-a*b/p*distance2);
      // Each direction contributes the same order-zero moment to two
      // raised kinetic terms. Evaluate that moment and its raised partner
      // just once. Preserve x, y, z multiplication and subtraction order.
      for(let k=0;k<3;k++){
        const c=P[k]=A.atom===B.atom?A.r[k]:(a*A.r[k]+b*B.r[k])/p;
        da[k]=c-A.r[k];db[k]=c-B.r[k];
        base[k]=moment(da[k],db[k],variance,u===k,Number(v===k));
        high[k]=moment(da[k],db[k],variance,u===k,2+Number(v===k));
      }
      const e = [], code = [];
      function add(c, value) {
        if (value !== 0) { code.push(c); e.push(value); }
      }
      const ua = u < 0 ? 1 : da[u], vb = v < 0 ? 1 : db[v];
      const s = ua*vb + (u >= 0 && u === v ? variance : 0);
      add(0, s);
      if (u >= 0 && u === v) add(codes[u], variance*(ua + vb));
      else {
        if (u >= 0) add(codes[u], variance*vb);
        if (v >= 0) add(codes[v], variance*ua);
      }
      if (order === 2) add(codes[u]+codes[v], variance*variance);
      // Derivatives with respect to Q pick up a minus for each odd order.
      const reverse = e.map((value, k) => code[k] % 2 ? -value : value);
      primitives.push({p, x:P[0], y:P[1], z:P[2], weight:pref/p, code, e, reverse});
      const norm = pref * (Math.PI/p)**1.5;
      overlap += norm*s;
      let kinetic = b*(v >= 0 ? 5 : 3)*s;
      kinetic-=2*b*b*(high[0]*base[1]*base[2]);
      kinetic-=2*b*b*(base[0]*high[1]*base[2]);
      kinetic-=2*b*b*(base[0]*base[1]*high[2]);
      for (let k = 0; k < 3; k++) {
        dip[k] += norm * (P[k]*s + variance*((k === u ? vb : 0) + (k === v ? ua : 0)));
      }
      kineticEnergy += norm*kinetic;
      core += norm*kinetic;
      for (const {r, Z, external} of nuclei) {
        const x = P[0]-r[0], y = P[1]-r[1], z = P[2]-r[2];
        radial(p, x*x+y*y+z*z, order);
        let sum = 0;
        for (let k = 0; k < code.length; k++) sum += e[k]*hermite(code[k], x, y, z);
        const v=Z * pref * (2*Math.PI/p) * sum;
        core -= v;
        if(external) embedding-=v;
      }
    }
    return {order, primitives, dip, overlap, core, kineticEnergy,embedding};
  }

  function repulsion(ab, cd) {
    const order = ab.order + cd.order;
    let sum = 0;
    if(!order){
      for(const P of ab.primitives)for(const Q of cd.primitives){
        const x=P.x-Q.x,y=P.y-Q.y,z=P.z-Q.z,den=P.p+Q.p;
        radial(P.p*Q.p/den,x*x+y*y+z*z,0);
        sum+=P.weight*Q.weight/Math.sqrt(den)*R[0];
      }
      return 2*Math.PI**2.5*sum;
    }
    for (const P of ab.primitives) for (const Q of cd.primitives) {
      const x = P.x-Q.x, y = P.y-Q.y, z = P.z-Q.z, den = P.p+Q.p;
      radial(P.p*Q.p/den, x*x+y*y+z*z, order);
      let product = 0;
      for (let i = 0; i < P.code.length; i++) {
        let row = 0;
        for (let j = 0; j < Q.code.length; j++) {
          row += Q.reverse[j] * hermite(P.code[i]+Q.code[j], x, y, z);
        }
        product += P.e[i]*row;
      }
      sum += P.weight * Q.weight / Math.sqrt(den) * product;
    }
    return 2 * Math.PI**2.5 * sum;
  }

  // Functions in an sp shell share all exponents and product centers. Group
  // them so each primitive quartet needs one radial recurrence, not up to 256.
  // Columns contain the non-zero AO coefficients for a derivative code.
  function assemble(group) {
    const pairs=group.pairs;
    group.order=Math.max(...pairs.map(p=>p.pair.order));
    group.terms=pairs[0].pair.primitives.map(({p,x,y,z},k)=>{
      const columns=new Map();
      for(let i=0;i<pairs.length;i++) {
        const primitive=pairs[i].pair.primitives[k];
        for(let t=0;t<primitive.code.length;t++) {
          const code=primitive.code[t];
          if(!columns.has(code)) columns.set(code,{code,rows:[],values:[]});
          const col=columns.get(code);
          col.rows.push(i);
          col.values.push(primitive.weight*primitive.e[t]);
        }
      }
      return {p,x,y,z,columns:Array.from(columns.values())};
    });
    return group;
  }
  // Screening uses max_i sqrt((ii|ii)) over a block of AO pairs. The first
  // member gives a lower bound. If every pair of lower bounds clears the
  // threshold, no block can be screened. Otherwise recover all exact maxima
  // before any screening or symmetry reuse. Use the same product comparison
  // as the loop, including the case where a value rounds to the threshold.
  function schwarzBounds(blocks,threshold){
    let least=Infinity;
    for(const b of blocks){
      const {pair}=b.pairs[0];
      const diagonal=repulsion(pair,pair);
      b.bound=Math.sqrt(Math.abs(diagonal));
      if(b.pairs.length===1)b.diagonal=diagonal;
      least=Math.min(least,b.bound);
    }
    if(least*least>=threshold)return;
    for(const b of blocks)for(let k=1;k<b.pairs.length;k++){
      const {pair}=b.pairs[k];
      b.bound=Math.max(b.bound,Math.sqrt(Math.abs(repulsion(pair,pair))));
    }
  }
  function contractBlock(a,b,result) {
    const width=b.pairs.length, order=a.order+b.order;
    result.fill(0,0,a.pairs.length*width);
    for(const P of a.terms) for(const Q of b.terms) {
      const x=P.x-Q.x,y=P.y-Q.y,z=P.z-Q.z,den=P.p+Q.p;
      radial(P.p*Q.p/den,x*x+y*y+z*z,order);
      const factor=2*Math.PI**2.5/Math.sqrt(den);
      for(const p of P.columns) for(const q of Q.columns) {
        const h=hermite(p.code+q.code,x,y,z);
        if(!h) continue;
        const scale=(q.code%2?-factor:factor)*h;
        for(let i=0;i<p.rows.length;i++) {
          const offset=p.rows[i]*width,coeff=scale*p.values[i];
          for(let j=0;j<q.rows.length;j++) result[offset+q.rows[j]]+=coeff*q.values[j];
        }
      }
    }
  }

  // Signed Cartesian permutations cover 48 orthogonal transformations,
  // including inversion, axial rotations and reflections. Only accept a
  // bijection of nuclei with matching Z. An s orbital keeps its sign and a
  // Cartesian p orbital follows its axis. Neither geometry nor SCF densities
  // are symmetrized. A nonsymmetric external field affects only one-electron
  // integrals, which are always evaluated explicitly.
  function symmetryPlan(basis,nuclei,blocks,enabled) {
    const operations=['E'],copies=[];
    if(!enabled)return {operations,copies};
    const n=basis.length;
    const origin=[0,1,2].map(k=>nuclei.reduce((sum,a)=>sum+a.r[k],0)/nuclei.length);
    const coords=nuclei.map(a=>a.r.map((x,k)=>x-origin[k]));
    const starts=nuclei.map((_,i)=>basis.findIndex(a=>a.atom===i));
    const pairBlock=new Int32Array(n*n);
    blocks.forEach(({pairs},k)=>{for(const p of pairs)pairBlock[p.ij]=pairBlock[p.ji]=k});
    const seen=new Set([nuclei.map((_,i)=>i).join(',')]);
    // Do not infer symmetry from near-coincident or user-rounded geometries.
    const tol=2e-12; // bohr, per Cartesian component
    for(const axes of [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]]) {
      for(let bits=0;bits<8;bits++) {
        const sign=axes.map((_,i)=>bits&(1<<i)?-1:1);
        const diagonal=axes[0]===0&&axes[1]===1;
        if(diagonal&&!bits)continue;
        const atoms=[];
        for(let i=0;i<coords.length;i++) {
          const r=coords[i],x=r[axes[0]]*sign[0],y=r[axes[1]]*sign[1],z=r[axes[2]]*sign[2];
          const j=coords.findIndex((a,k)=>nuclei[i].Z===nuclei[k].Z&&
            Math.abs(a[0]-x)<=tol&&Math.abs(a[1]-y)<=tol&&Math.abs(a[2]-z)<=tol);
          if(j<0||atoms.includes(j))break;
          atoms.push(j);
        }
        if(atoms.length!==coords.length)continue;
        const atomKey=atoms.join(',');
        const name=diagonal?['E','σ(yz)','σ(xz)','C2(z)','σ(xy)','C2(y)','C2(x)','i'][bits]:
          '('+axes.map((a,k)=>(sign[k]<0?'-':'')+'xyz'[a]).join(',')+')';
        operations.push(name);
        // A fixed atom permutation induces the same shell-pair mapping even
        // when several different axis operations realize it.
        if(seen.has(atomKey))continue;
        seen.add(atomKey);
        const ao=new Int32Array(n),phase=new Int8Array(n);
        for(let i=0;i<n;i++) {
          const {atom,axis}=basis[i];
          const to=axes.indexOf(axis);
          ao[i]=starts[atoms[atom]]+i-starts[atom]+to-axis;
          phase[i]=to<0?1:sign[to];
        }
        const ij=new Int32Array(n*n),parity=new Int8Array(n*n);
        for(let i=0;i<n;i++)for(let j=0;j<n;j++) {
          ij[i*n+j]=ao[i]*n+ao[j];
          parity[i*n+j]=phase[i]*phase[j];
        }
        const perm=Int32Array.from(blocks,b=>pairBlock[ij[b.pairs[0].ij]]);
        if(blocks.every((b,k)=>b.pairs.length===blocks[perm[k]].pairs.length&&
            b.pairs.every(p=>pairBlock[ij[p.ij]]===perm[k])))copies.push({ij,parity,perm});
      }
    }
    // A molecule need not be aligned to the Cartesian axes. Independently
    // verify other orthogonal maps against *unrounded* nuclear coordinates
    // using the integral tolerance, never the editor's tolerance. A general
    // rotation mixes the three p components rather than permuting axes.
    if(nuclei.length>=3){
      if(!globalThis.MolecularSymmetry&&typeof require==='function')require('./molecular-symmetry.js');
      if(!globalThis.MolecularSymmetry)return {operations,copies};
      let site;
      try{
        site=MolecularSymmetry.analyze(nuclei.map(({Z,r:[x,y,z]})=>({el:Z,x,y,z})),
          {origin,tol,exact:true});
      }catch{
        // Ambiguous frame or incomplete group. Retain the checked Cartesian subset.
        return {operations,copies};
      }
      const positions=new Int32Array(n*n);
      blocks.forEach(({pairs})=>pairs.forEach((p,k)=>positions[p.ij]=positions[p.ji]=k));
      for(const {matrix:R,map,kind,order} of site.operations){
        const key=map.join(',');
        if(seen.has(key))continue;
        const ao=basis.map(({atom,axis},i)=>{
          const first=starts[map[atom]]+i-starts[atom];
          return axis<0?[[first,1]]:R.flatMap((row,k)=>row[axis]===0?[]:[[first-axis+k,row[axis]]]);
        });
        const perm=new Int32Array(blocks.length),transform=[];
        let valid=true;
        for(let k=0;k<blocks.length&&valid;k++){
          const ids=[],weight=[],offset=[0];
          let dst=-1;
          for(const {ij} of blocks[k].pairs){
            for(const [a,ca] of ao[Math.floor(ij/n)])for(const [b,cb] of ao[ij%n]){
              const pair=a*n+b;
              if(dst<0)dst=pairBlock[pair];
              if(pairBlock[pair]!==dst)valid=false;
              ids.push(positions[pair]);weight.push(ca*cb);
            }
            offset.push(ids.length);
          }
          if(dst<0||blocks[k].pairs.length!==blocks[dst].pairs.length)valid=false;
          perm[k]=dst;
          transform.push({ids,weight,offset});
        }
        if(!valid)continue;
        seen.add(key);
        copies.push({perm,transform});
        operations.push(kind+' · '+order+' ['+map.map(j=>j+1).join(',')+']');
      }
      return {operations,copies,pointGroup:site.group};
    }
    return {operations,copies};
  }

  // T_left * (previously evaluated integrals) * T_right^T. Work on one
  // shell quartet at a time. Reuse scratch space and avoid a 4-index rotation.
  function rotateBlock(blocks,copy,left,right,read,temp,out){
    const A=copy.transform[left],B=copy.transform[right];
    const a=blocks[copy.perm[left]].pairs,b=blocks[copy.perm[right]].pairs,width=b.length;
    for(let i=0;i<a.length;i++){
      for(let j=0;j<width;j++){
        let value=0;
        for(let k=A.offset[i];k<A.offset[i+1];k++)value+=A.weight[k]*read(a[A.ids[k]].ij,b[j].ij);
        temp[j]=value;
      }
      for(let j=0;j<width;j++){
        let value=0;
        for(let k=B.offset[j];k<B.offset[j+1];k++)value+=B.weight[k]*temp[B.ids[k]];
        out[i*width+j]=value;
      }
    }
  }

  // Canonical upper/lower pair exchange and within-pair symmetry. Keep
  // ordinary dense tensors for exported AO data, MP2, and smaller jobs.
  function packedIndices(n){
    const pairs=n*(n+1)/2;
    const pair=new Int32Array(n*n);
    for(let i=0;i<n;i++)for(let j=0;j<=i;j++)pair[i*n+j]=pair[j*n+i]=i*(i+1)/2+j;
    return {pair,start:Int32Array.from({length:pairs},(_,i)=>i*(i+1)/2),length:pairs*(pairs+1)/2};
  }
  function buildIntegrals({basis,nuclei,nuclearEnergy,external,embeddingNuclearEnergy},tuning) {
    if (!table) initBoys();
    const n = basis.length, n2 = n*n;
    const overlap = new Float64Array(n2), core = new Float64Array(n2);
    const kinetic = new Float64Array(n2), attraction = new Float64Array(n2);
    const centers=external.length?nuclei.concat(external):nuclei;
    const embedding=external.length?new Float64Array(n2):null;
    const dipole = [0,1,2].map(() => new Float64Array(n2));
    const packed=n>MAX_BASIS?packedIndices(n):null;
    const groups = new Map(), length=packed?packed.length:n2*n2;
    // Populate the final integral table in-place. No second O(n^4) allocation.
    const eri=globalThis.AetherRust?.allocate(n,length)??new Float64Array(length);
    const slot=(ij,kl)=>{
      const p=packed.pair[ij],q=packed.pair[kl];
      return p>=q?packed.start[p]+q:packed.start[q]+p;
    };
    const read=packed?(ij,kl)=>eri[slot(ij,kl)]:(ij,kl)=>eri[ij*n2+kl];
    const shell=basis.map(a=>a.atom+":"+a.alpha.join(","));
    // Compute Schwarz bounds once per block. Keep a single, unmodified table
    // in chemist's notation for SCF, MP2, and optional AO export.
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
      const ij = i*n+j, ji = j*n+i;
      const ab = makePair(basis[i], basis[j], centers);
      overlap[ij] = overlap[ji] = ab.overlap;
      core[ij] = core[ji] = ab.core;
      kinetic[ij] = kinetic[ji] = ab.kineticEnergy;
      attraction[ij] = attraction[ji] = ab.core-ab.kineticEnergy;
      if(embedding) embedding[ij]=embedding[ji]=ab.embedding;
      for (let k = 0; k < 3; k++) dipole[k][ij] = dipole[k][ji] = ab.dip[k];
      const key=shell[i]+'|'+shell[j];
      if(!groups.has(key)) groups.set(key,{pairs:[]});
      groups.get(key).pairs.push({pair:ab, ij, ji});
    }
    const blocks=Array.from(groups.values(),assemble);
    schwarzBounds(blocks,tuning.screening);
    const {operations,copies,pointGroup}=symmetryPlan(basis,nuclei,blocks,tuning.symmetry==='auto');
    const diagnostics={symmetryOperations:operations,symmetryScope:'eri',atomPermutations:copies.length+1,
      totalBlocks:blocks.length*(blocks.length+1)/2,computedBlocks:0,reusedBlocks:0,screenedBlocks:0,
      eriBytes:eri.byteLength,eriPointGroup:pointGroup??null,rotatedBlocks:0};
    const maxWidth=Math.max(...blocks.map(group=>group.pairs.length));
    const buffer=new Float64Array(maxWidth*maxWidth),temp=new Float64Array(maxWidth);
    const nativeBlocks=n>=5?globalThis.AetherRust?.eriBlocks?.(blocks,table,maxWidth):null;
    if(nativeBlocks)diagnostics.eriBackend='rust-wasm-fp64';
    for(let left=0;left<blocks.length;left++) for(let right=0;right<=left;right++) {
      const a=blocks[left],b=blocks[right];
      if(a.bound*b.bound<tuning.screening){diagnostics.screenedBlocks++;continue}
      // Reuse only a lexicographically earlier block. Its full eightfold
      // permutation orbit is already in the table, so either order is valid.
      let copy=null;
      for(let q=0;q<copies.length;q++) {
        const p=copies[q].perm,u=p[left],v=p[right],l=Math.max(u,v),r=Math.min(u,v);
        if((l<left||l===left&&r<right)&&blocks[l].bound*blocks[r].bound>=tuning.screening){
          copy=copies[q];break;
        }
      }
      if(copy){
        diagnostics.reusedBlocks++;
        if(copy.transform){
          rotateBlock(blocks,copy,left,right,read,temp,buffer);
          diagnostics.rotatedBlocks++;
          copy=null;
        }
      }else{
        diagnostics.computedBlocks++;
        if(left===right&&a.pairs.length===1)buffer[0]=a.diagonal;
        else if(!nativeBlocks?.(left,right,buffer)){
          if(a.pairs.length===1 && b.pairs.length===1) buffer[0]=repulsion(a.pairs[0].pair,b.pairs[0].pair);
          else contractBlock(a,b,buffer);
        }
      }
      for(let i=0;i<a.pairs.length;i++) for(let j=0;j<b.pairs.length;j++) {
        if(left===right && j>i) continue;
        const {ij,ji}=a.pairs[i],kl=b.pairs[j].ij,lk=b.pairs[j].ji;
        const value=copy?copy.parity[ij]*copy.parity[kl]*read(copy.ij[ij],copy.ij[kl]):buffer[i*b.pairs.length+j];
        if(packed){eri[slot(ij,kl)]=value;continue}
        eri[ij*n2+kl] = eri[ij*n2+lk] = eri[ji*n2+kl] = eri[ji*n2+lk] = value;
        eri[kl*n2+ij] = eri[kl*n2+ji] = eri[lk*n2+ij] = eri[lk*n2+ji] = value;
      }
    }
    return {n,overlap,core,kinetic,attraction,eri,dipole,nuclearEnergy,basis,diagnostics,
      ...(packed?{packed}:{}),...(embedding?{embedding,embeddingNuclearEnergy}:{})};
  }

  // Product quadrature in cos(theta), azimuth and r = (1+t)/(1-t) bohr.
  function legendre(order) {
    const points=[];
    for(let i=0;i<order;i++) {
      let x=Math.cos(Math.PI*(i+.75)/(order+.5));
      for(let step=0;step<20;step++) {
        let b=1,a=x;
        for(let k=2;k<=order;k++) {
          const v=((2*k-1)*x*a-(k-1)*b)/k;
          b=a; a=v;
        }
        const d=order*(b-x*a)/(1-x*x);
        x-=a/d;
        if(Math.abs(a/d)<1e-15) {
          points.push([x,2/((1-x*x)*d*d)]);
          break;
        }
      }
    }
    if(points.length!==order) throw Error(message(`Could not generate the numerical integration grid.`,'数値積分点の生成に失敗しました。'));
    return points;
  }

  // RKS exchange only, Libxc LDA_X. Analytic Hartree term, numerical
  // E_x = -3/4 (3/pi)^(1/3) integral rho^(4/3), v_x = -(3 rho/pi)^(1/3).
  // Becke partition (three polynomial passes) without atomic radius shifts:
  // https://doi.org/10.1063/1.454033
  function exchangeGrid({basis,nuclei,n}) {
    // Tighter third-period cores need a finer mesh on all overlapping grids.
    const third=nuclei.some(a=>a.Z>10),polar=third?28:22,azimuth=2*polar;
    const radial=legendre(third?88:72).filter(([t])=>(1+t)/(1-t)<=32),angular=legendre(polar),dirs=[];
    const dPhi=2*Math.PI/azimuth;
    for(const [cos,w] of angular) {
      const sin=Math.sqrt(1-cos*cos);
      for(let j=0;j<azimuth;j++) dirs.push([sin*Math.cos(dPhi*j),sin*Math.sin(dPhi*j),cos,w*dPhi]);
    }
    const m=nuclei.length,centers=nuclei.map(a=>a.r);
    const inv=centers.map(a=>centers.map(b=>a===b?0:1/Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2])));
    const distances=new Float64Array(m),partition=new Float64Array(m);
    const size=m*dirs.length*radial.length;
    const nativeGrid=globalThis.AetherRust?.grid?.(n,size);
    const weights=nativeGrid?.weights??new Float64Array(size),ao=nativeGrid?.ao??new Float64Array(size*n);
    // makeBasis emits Cartesian p triples with the same exponent and
    // coefficient arrays. The radial contraction is independent of axis.
    const shells=[];
    for(let i=0;i<n;i++){
      shells.push(i);
      if(basis[i].axis===0)i+=2;
    }
    let points=0;
    for(let owner=0;owner<m;owner++) {
      const center=centers[owner];
      for(const [t,wr] of radial) {
        const r=(1+t)/(1-t);
        const volume=wr*2*r*r/((1-t)*(1-t));
        for(const [u,v,w,solid] of dirs) {
          const x=center[0]+r*u,y=center[1]+r*v,z=center[2]+r*w;
          for(let i=0;i<m;i++) {
            const a=centers[i];
            distances[i]=Math.sqrt((x-a[0])**2+(y-a[1])**2+(z-a[2])**2);
            partition[i]=1;
          }
          for(let i=1;i<m;i++) for(let j=0;j<i;j++) {
            let p=(distances[i]-distances[j])*inv[i][j];
            for(let k=0;k<3;k++) p*=1.5-.5*p*p;
            partition[i]*=.5*(1-p);
            partition[j]*=.5*(1+p);
          }
          if(partition[owner]<1e-18) continue;
          let sum=0,max=0;
          for(let i=0;i<m;i++) sum+=partition[i];
          for(let k=0;k<shells.length;k++) {
            const i=shells[k],b=basis[i],j=points*n+i;
            const dx=x-b.r[0],dy=y-b.r[1],dz=z-b.r[2],t=-(dx*dx+dy*dy+dz*dz);
            let phi=0;
            for(let a=0;a<b.alpha.length;a++)phi+=b.w[a]*Math.exp(b.alpha[a]*t);
            if(b.axis<0){
              ao[j]=phi;max=Math.max(max,Math.abs(phi));
            }else{
              ao[j]=dx*phi;ao[j+1]=dy*phi;ao[j+2]=dz*phi;
              max=Math.max(max,Math.abs(ao[j]),Math.abs(ao[j+1]),Math.abs(ao[j+2]));
            }
          }
          if(max<1e-12) continue;
          weights[points++]=volume*solid*partition[owner]/sum;
        }
      }
    }
    const factor=-Math.cbrt(3/Math.PI);
    if(nativeGrid)return P=>nativeGrid.exchange(P,points,factor);
    return function exchange(P) {
      const V=new Float64Array(n*n);
      let exchangeEnergy=0,gridElectrons=0;
      for(let g=0,b=0;g<points;g++,b+=n) {
        let rho=0;
        for(let i=0;i<n;i++) {
          let row=0;
          for(let j=0;j<i;j++) row+=P[i*n+j]*ao[b+j];
          rho+=ao[b+i]*(2*row+P[i*n+i]*ao[b+i]);
        }
        if(rho<1e-20) continue;
        const v=factor*Math.cbrt(rho)*weights[g];
        exchangeEnergy+=.75*v*rho;
        gridElectrons+=weights[g]*rho;
        for(let i=0;i<n;i++) {
          const t=v*ao[b+i];
          for(let j=0;j<=i;j++) V[i*n+j]+=t*ao[b+j];
        }
      }
      return {V,exchangeEnergy,gridElectrons,gridPoints:points};
    };
  }

  // J(P_alpha+P_beta) - K(P_sigma), or J(P) + v_x for RKS.
  function fock({n,eri,core,packed},P,Q,xc) {
    if(packed)return packedFock(n,eri,core,packed,P,Q);
    const n2=n*n, A=core.slice(), B=Q?core.slice():null;
    const density=Q ? P.map((v,k)=>v+Q[k]) : P;
    for (let i=0;i<n;i++) for(let j=0;j<=i;j++) {
      const ij=i*n+j, ji=j*n+i;
      let coulomb=0, ka=0, kb=0;
      for (let k=0;k<n;k++) {
        const direct=ij*n2+k*n, exchange=(i*n+k)*n2+j*n;
        for (let l=0;l<n;l++) {
          const kl=k*n+l, x=eri[exchange+l];
          coulomb+=eri[direct+l]*density[kl];
          ka+=x*P[kl];
          if(Q) kb+=x*Q[kl];
        }
      }
      A[ij]=A[ji]=core[ij]+coulomb+(xc?xc.V[ij]:Q?-ka:-ka/2);
      if(Q) B[ij]=B[ji]=core[ij]+coulomb-kb;
    }
    return Q?[A,B]:[A];
  }

  // Preserve the dense k,l summation order and precision. In particular,
  // exchange uses (ik|jl), not the direct pair order (ij|kl).
  function packedFock(n,eri,core,{pair,start},P,Q) {
    const A=core.slice(),B=Q?core.slice():null;
    const density=Q?P.map((v,k)=>v+Q[k]):P;
    for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
      const ij=i*n+j,ji=j*n+i,p=pair[ij],po=start[p];
      let coulomb=0,ka=0,kb=0;
      for(let k=0;k<n;k++){
        const u=pair[i*n+k],uo=start[u];
        for(let l=0;l<n;l++){
          const kl=k*n+l,q=pair[kl],v=pair[j*n+l];
          const x=eri[u>=v?uo+v:start[v]+u];
          coulomb+=eri[p>=q?po+q:start[q]+p]*density[kl];
          ka+=x*P[kl];
          if(Q)kb+=x*Q[kl];
        }
      }
      A[ij]=A[ji]=core[ij]+coulomb-(Q?ka:ka/2);
      if(Q)B[ij]=B[ji]=core[ij]+coulomb-kb;
    }
    return Q?[A,B]:[A];
  }

  function dot(a, b) {
    let sum = 0;
    for (let i = 0; i < a.length; i++) sum += a[i]*b[i];
    return sum;
  }

  function matmul(a, b, transposeLeft = false) {
    const n = Math.sqrt(a.length), c = new Float64Array(n*n);
    for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) {
      const v = a[transposeLeft ? k*n+i : i*n+k];
      for (let j = 0; j < n; j++) c[i*n+j] += v*b[k*n+j];
    }
    return c;
  }

  // Cyclic Jacobi diagonalization of a small real symmetric matrix.
  function eigen(matrix) {
    const n = Math.sqrt(matrix.length), a = matrix.slice(), v = new Float64Array(n*n);
    for (let i = 0; i < n; i++) v[i*n+i] = 1;
    for (let sweep = 0; sweep < 64; sweep++) {
      let done = true;
      for (let p = 0; p < n; p++) for (let q = p+1; q < n; q++) {
        const off = a[p*n+q];
        if (Math.abs(off) < 2e-14) continue;
        done = false;
        const tau = (a[q*n+q] - a[p*n+p]) / (2*off);
        const t = (tau < 0 ? -1 : 1) / (Math.abs(tau) + Math.sqrt(1+tau*tau));
        const c = 1 / Math.sqrt(1+t*t), s = t*c;
        a[p*n+p] -= t*off;
        a[q*n+q] += t*off;
        a[p*n+q] = a[q*n+p] = 0;
        for (let k = 0; k < n; k++) {
          const u = v[k*n+p], w = v[k*n+q];
          v[k*n+p] = c*u - s*w;
          v[k*n+q] = s*u + c*w;
          if (k === p || k === q) continue;
          const x = a[k*n+p], y = a[k*n+q];
          a[k*n+p] = a[p*n+k] = c*x - s*y;
          a[k*n+q] = a[q*n+k] = s*x + c*y;
        }
      }
      if (done) {
        const indices = Array.from({length:n}, (_, i) => i).sort((i, j) => a[i*n+i]-a[j*n+j]);
        const vectors = new Float64Array(n*n);
        for (let k = 0; k < n; k++) for (let i = 0; i < n; i++) vectors[i*n+k] = v[i*n+indices[k]];
        return {vectors, values:indices.map(i => a[i*n+i])};
      }
    }
    throw new Error(message(`Matrix diagonalization failed. Check the distances between atoms.`,'行列の対角化に失敗しました。原子間距離を確認してください。'));
  }

  function orthogonalizer(S) {
    const {vectors, values} = eigen(S), n = values.length;
    if (!(values[0] > 1e-8)) throw new Error(message(`The basis functions are nearly linearly dependent. Check the distances between atoms.`,'基底関数がほぼ線形従属です。原子間距離を確認してください。'));
    for (let k = 0; k < n; k++) for (let i = 0; i < n; i++) vectors[i*n+k] /= Math.sqrt(values[k]);
    return vectors;
  }

  function solveOrbitals(F, X, occupied, weight=2, mix=0) {
    const {vectors, values} = eigen(matmul(X, matmul(F, X), true));
    const C = matmul(X, vectors), n = values.length, P = new Float64Array(n*n);
    // A small opposite rotation of HOMO/LUMO allows broken-symmetry
    // singlet UHF to relax away from an unstable restricted stationary point.
    if (mix && occupied && occupied<n) {
      const s=Math.sin(mix),c=Math.cos(mix);
      for(let i=0;i<n;i++) {
        const k=i*n+occupied, h=C[k-1],l=C[k];
        C[k-1]=c*h+s*l; C[k]=c*l-s*h;
      }
    }
    for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
      let d = 0;
      for (let k = 0; k < occupied; k++) d += C[i*n+k]*C[j*n+k];
      P[i*n+j] = P[j*n+i] = weight*d;
    }
    return {C, values, P};
  }

  // Build an atomic starting density in the tighter valence shells.
  // Orthogonalize occupied functions on each center and spread the p
  // populations equally across x, y and z.
  function initialDensity(nuclei,basis,S) {
    const n=basis.length,P=new Float64Array(n*n);
    for(const [atom,{Z}] of nuclei.entries()) {
      const occupied=[];
      const pop={'1s':Math.min(Z,2),'2s':Math.min(2,Z-2),'2p':Math.min(6,Z-4)/3,
        '3s':Math.min(2,Z-10),'3p':Math.min(6,Z-12)/3};
      for(let k=0;k<n;k++) {
        if (basis[k].atom!==atom) continue;
        const w=pop[basis[k].label.slice(0,2)];
        if (!(w>0)) continue;
        const v=new Float64Array(n); v[k]=1;
        for(const {u,su} of occupied) {
          const projection=dot(su,v);
          for(let i=0;i<n;i++) v[i]-=projection*u[i];
        }
        const sv=new Float64Array(n);
        for(let i=0;i<n;i++) for(let j=0;j<n;j++) sv[i]+=S[i*n+j]*v[j];
        const norm=Math.sqrt(dot(v,sv));
        for(let i=0;i<n;i++) {v[i]/=norm;sv[i]/=norm;}
        occupied.push({u:v,su:sv});
        for(let i=0;i<n;i++) for(let j=0;j<n;j++) P[i*n+j]+=w*v[i]*v[j];
      }
    }
    return P;
  }

  // Pulay DIIS with a common set of coefficients for both UHF channels.
  function extrapolate(history,F,P,S,X,limit,native) {
    const n = Math.sqrt(S.length), error = new Float64Array(n*n*F.length);
    for(let spin=0;spin<F.length;spin++) {
      if(native?.residual){native.residual(F[spin],P[spin],error,spin*n*n);continue}
      const fps=matmul(F[spin], matmul(P[spin],S));
      const e=new Float64Array(n*n);
      for(let i=0;i<n;i++) for(let j=0;j<n;j++) e[i*n+j]=fps[i*n+j]-fps[j*n+i];
      error.set(matmul(X,matmul(e,X),true),spin*n*n);
    }
    return mixResidual(history,F,error,limit);
  }

  // The electronic and quantum-nuclear Fock matrices can have different
  // dimensions. The coefficients are shared, but each block owns its size.
  function mixResidual(history,F,error,limit) {
    const gram=history.gram;
    const slot=gram&&history.length?(history[history.length-1].slot+1)%limit:0;
    history.push({F,error,slot});
    if (history.length > limit) history.shift();
    // Residuals of retained DIIS entries never change. Update only the new
    // row and column. The ring index travels with the entry when an unstable
    // prefix is dropped, and after a clear no previous row can be referenced.
    if(gram)for(const h of history)gram[slot][h.slot]=gram[h.slot][slot]=dot(h.error,error);
    while (history.length > 1) {
      const m = history.length;
      let scale=0;
      for(const h of history)scale=Math.max(scale,gram?gram[h.slot][h.slot]:dot(h.error,h.error));
      if (scale < 1e-26) return F;
      const A=Array(m+1);
      for(let i=0;i<m;i++){
        const row=A[i]=Array(m+2),h=history[i];
        for(let j=0;j<m;j++){
          const g=history[j];
          row[j]=(gram?gram[h.slot][g.slot]:dot(g.error,h.error))/scale;
        }
        row[m]=1;row[m+1]=0;
      }
      A[m]=Array(m+2).fill(1);A[m][m]=0;
      let singular = false;
      for (let k = 0; k <= m; k++) {
        let pivot = k;
        for (let i = k+1; i <= m; i++) if (Math.abs(A[i][k]) > Math.abs(A[pivot][k])) pivot = i;
        [A[k], A[pivot]] = [A[pivot], A[k]];
        const d = A[k][k];
        if (Math.abs(d) < 1e-13) { singular = true; break; }
        for (let j = k; j <= m+1; j++) A[k][j] /= d;
        for (let i = 0; i <= m; i++) if (i !== k) {
          const factor = A[i][k];
          for (let j = k; j <= m+1; j++) A[i][j] -= factor*A[k][j];
        }
      }
      if (!singular && A.slice(0,m).every(row => Math.abs(row[m+1]) < 20)) {
        return F.map((matrix,spin)=>{
          const out = new Float64Array(matrix.length);
          for (let i = 0; i < m; i++) for(let j=0;j<out.length;j++) out[j]+=A[i][m+1]*history[i].F[spin][j];
          return out;
        });
      }
      history.shift();
    }
    return F;
  }

  // Canonical RMP2, with optional frozen core. Contract the leading AO index with a
  // coefficient block, appending its MO index as the fastest-running axis.
  // Four passes build just (ia|jb) instead of all four-index MO integrals.
  // https://pycrawfordprogproj.readthedocs.io/en/latest/Project_04/Project_04.html
  function mp2(raw, {C, values}, occupied, frozen) {
    const n = values.length, virtual = n-occupied;
    if (!virtual) throw new Error(message(`MP2 requires a virtual orbital. Use RHF for this basis and electron count.`,'MP2 には空軌道が必要です。この基底と電子数では RHF を選択してください。'));
    if (values[occupied] - values[occupied-1] < 1e-8) {
      throw new Error(message(`The occupied and virtual orbitals are nearly degenerate. MP2 is unsuitable for this calculation.`,'占有軌道と空軌道がほぼ縮退しているため MP2 を適用できません。'));
    }
    function contract(input, start, count) {
      const stride = input.length/n, out = new Float64Array(stride*count);
      for (let k = 0; k < n; k++) {
        const row = k*n+start;
        for (let i = 0; i < stride; i++) {
          const value = input[k*stride+i], dst = i*count;
          for (let j = 0; j < count; j++) out[dst+j] += value*C[row+j];
        }
      }
      return out;
    }
    const active=occupied-frozen;
    let g = raw;
    for (let k = 0; k < 2; k++) g = contract(contract(g, frozen, active), occupied, virtual);
    const idx = (i,a,j,b) => ((i*virtual+a)*active+j)*virtual+b;
    let sameSpinEnergy=0, oppositeSpinEnergy=0;
    for (let i = 0; i < active; i++) for (let j = 0; j < active; j++) {
      for (let a = 0; a < virtual; a++) for (let b = 0; b < virtual; b++) {
        const t = g[idx(i,a,j,b)];
        const den = values[i+frozen]+values[j+frozen]-values[occupied+a]-values[occupied+b];
        oppositeSpinEnergy+=t*t/den;
        sameSpinEnergy+=t*(t-g[idx(i,b,j,a)])/den;
      }
    }
    if (!Number.isFinite(oppositeSpinEnergy+sameSpinEnergy)) throw new Error(message(`Could not calculate the MP2 correlation energy.`,'MP2 の相関エネルギーを計算できませんでした。'));
    return {sameSpinEnergy,oppositeSpinEnergy};
  }

  // Shared AO setup has no restriction on multiplicity or parity so the
  // integral API can also serve external electronic solvers.
  function prepare({atoms,charge=0,basisSet='sto-3g',pointCharges=[]},limit=MAX_BASIS) {
    basisSet=canonicalBasis(basisSet);
    if (!Array.isArray(atoms) || !atoms.length) throw new Error(message(`Enter at least one atom.`,'原子を入力してください。'));
    if (atoms.length > MAX_BASIS) throw new Error(message(`The local calculation supports up to ${MAX_BASIS} atoms.`,'ローカル計算の上限は原子 '+MAX_BASIS+' 個です。'));
    if (!Number.isSafeInteger(charge)) throw new Error(message(`Enter an integer molecular charge.`,'分子の電荷は整数で指定してください。'));
    const nuclei = atoms.map((atom, i) => {
      const {el, x, y, z} = atom || {};
      if (typeof el !== 'string' || !Object.hasOwn(atomicNumbers, el)) {
        throw new Error(message(`Atom ${i+1} is unsupported. Choose an element from H through Ar.`,'原子 ' + (i+1) + ' は未対応です。H から Ar までの元素を指定してください。'));
      }
      if (![x,y,z].every(v => Number.isFinite(v) && Math.abs(v) <= 1e5)) {
        throw new Error(message(`Check the coordinates of atom ${i+1}. Use Å.`,'原子 ' + (i+1) + ' の座標を確認してください。単位は Å です。'));
      }
      return {Z:atomicNumbers[el], r:[x/BOHR, y/BOHR, z/BOHR]};
    });
    const electrons = nuclei.reduce((s,a) => s + a.Z, 0) - charge;
    const n=countBasis(atoms,basisSet);
    if (n > limit) throw new Error(message(`This calculation has ${n} basis functions. The local limit is ${limit}.`,'基底関数が ' + n + ' 個あります。ローカル計算の上限は '+limit+' 個です。'));
    const basis=makeBasis(nuclei,basisSet);
    let nuclearEnergy = 0;
    for (let i = 0; i < nuclei.length; i++) for (let j = 0; j < i; j++) {
      const a = nuclei[i], b = nuclei[j];
      const dist = Math.hypot(...a.r.map((r,k) => r-b.r[k]));
      if (dist*BOHR < 0.1) throw new Error(message(`Atoms ${j+1} and ${i+1} must be at least 0.1 Å apart.`,'原子 ' + (j+1) + ' と ' + (i+1) + ' の間隔を 0.1 Å 以上にしてください。'));
      nuclearEnergy += a.Z*b.Z/dist;
    }
    // Electrostatic embedding. Each external charge contributes to both the
    // one-electron Hamiltonian and nuclear repulsion, never to the QM count.
    // MM–MM interactions are the caller's responsibility.
    if(!Array.isArray(pointCharges)||pointCharges.length>2048) throw Error(message(`Provide an array of up to 2,048 point charges.`,'点電荷は 2048 個までの配列で指定してください。'));
    let embeddingNuclearEnergy=0;
    const external=[];
    for(const a of pointCharges) {
      if(!a||![a.x,a.y,a.z,a.q].every(v=>Number.isFinite(v)&&Math.abs(v)<=1e5)) {
        throw Error(message(`Check the point-charge coordinates x, y and z (Å) and charge q (e).`,'点電荷の座標 x、y、z（Å）と電荷 q（e）を確認してください。'));
      }
      const r=[a.x/BOHR,a.y/BOHR,a.z/BOHR];
      for(const b of nuclei) {
        const d=Math.hypot(r[0]-b.r[0],r[1]-b.r[1],r[2]-b.r[2]);
        if(d*BOHR<.1) throw Error(message(`Keep each quantum nucleus at least 0.1 Å from each point charge.`,'QM 核と点電荷の間隔を 0.1 Å 以上にしてください。'));
        embeddingNuclearEnergy+=a.q*b.Z/d;
      }
      external.push({r,Z:a.q,external:true});
    }
    nuclearEnergy+=embeddingNuclearEnergy;
    return {basis,basisSet,n,nuclearEnergy,electrons,nuclei,external,embeddingNuclearEnergy};
  }
  function integrals(input) {
    return buildIntegrals(prepare(input),validateTuning(input.tuning));
  }

  function populations(P,S,basis,nuclei) {
    const out=nuclei.map(()=>0),n=basis.length;
    for(let i=0;i<n;i++) for(let j=0;j<n;j++) out[basis[i].atom]+=P[i*n+j]*S[i*n+j];
    return out;
  }
  // <S²> = Sz(Sz+1) + Nβ - sum_ij |<iα|jβ>|².
  // https://pyscf.org/_modules/pyscf/scf/uhf.html
  function spinSquare(mos,S,nAlpha,nBeta) {
    const n=mos[0].values.length,sz=(nAlpha-nBeta)/2;
    const ab=matmul(mos[0].C,matmul(S,mos[1].C),true);
    let s2=sz*(sz+1)+nBeta;
    for(let i=0;i<nAlpha;i++) for(let j=0;j<nBeta;j++) s2-=ab[i*n+j]**2;
    return Math.max(0,s2);
  }
  function restarter(previous,key,n,channels) {
    const invalid=message(`Invalid restart density matrix. Check atom order, basis, charge, multiplicity and reference method.`,'再開用の密度行列が無効です。原子の順序、基底、電荷、多重度と参照手法を確認してください。');
    if (previous?.format!=='aether.density.v1' || previous.key!==key ||
      !Array.isArray(previous.matrices) || previous.matrices.length!==channels) throw Error(invalid);
    return previous.matrices.map(values=>{
      if(!Array.isArray(values) || values.length!==n*n || !values.every(v=>Number.isFinite(v)&&Math.abs(v)<1e9)) {
        throw Error(invalid);
      }
      for(let i=0;i<n;i++) for(let j=0;j<i;j++) {
        if(Math.abs(values[i*n+j]-values[j*n+i])>1e-9) throw Error(invalid);
      }
      return Float64Array.from(values);
    });
  }

  // Common spatial orbitals for the high-spin restricted open-shell determinant.
  // C/O, O/V and C/V blocks of the effective Fock matrix are Fb, Fa and
  // (Fa + Fb)/2 respectively. P S is the projector in a nonorthogonal AO basis.
  function openFock([a,b],[pa,pb],S){
    const n=Math.sqrt(S.length),closed=matmul(pb,S),alpha=matmul(pa,S);
    const open=alpha.map((v,i)=>v-closed[i]);
    const cv=alpha.map((v,i)=>v+closed[i]-(i%(n+1)===0?1:0));
    const d=b.map((v,i)=>(v-a[i])/2);
    const term=matmul(cv,matmul(d,open),true);
    return a.map((v,i)=>(v+b[i])/2+term[i]+term[(i%n)*n+Math.floor(i/n)]);
  }
  function occupiedDensity(C,n,occ){
    const p=new Float64Array(n*n);
    for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
      let v=0;
      for(let k=0;k<occ;k++)v+=C[i*n+k]*C[j*n+k];
      p[i*n+j]=p[j*n+i]=v;
    }
    return p;
  }
  // Davidson on the REAL internal orbital Hessian. Work in occupied/empty
  // rotations, apply the exact J/K response and never store a (nAO^2)^2 Hessian.
  function lowestCurvature(diag,action){
    const dim=diag.length,subspace=[],images=[];
    const budget=Math.min(dim,dim>1500?18:40);
    if(!dim)return {status:'no_rotations',dimension:0,steps:0};
    const small=diag.indexOf(Math.min(...diag));
    // Nonzero components in every symmetry sector, including the spin-odd sector.
    let x=diag.map((d,i)=>Math.sin((i+1)*13.7643)/Math.max(.15,Math.abs(d)));
    x[small]+=1;
    let value,residual,direction,previousRitz;
    for(let it=0;it<budget;it++){
      for(let pass=0;pass<2;pass++)for(const q of subspace){
        const c=dot(x,q);
        for(let j=0;j<dim;j++)x[j]-=c*q[j];
      }
      const norm=Math.sqrt(dot(x,x));
      if(norm<1e-13)break;
      for(let j=0;j<dim;j++)x[j]/=norm;
      subspace.push(x);images.push(action(x));
      const m=images.length,ritz=new Float64Array(m*m);
      // Davidson appends one immutable vector at a time. Only the last
      // row is new. Keep the same lower-triangle dot products and order.
      const last=m-1;
      for(let j=0;j<last;j++)ritz.set(previousRitz.subarray(j*last,(j+1)*last),j*m);
      for(let k=0;k<m;k++)ritz[last*m+k]=ritz[k*m+last]=dot(subspace[last],images[k]);
      previousRitz=ritz;
      const {vectors,values}=eigen(ritz);
      value=values[0];direction=new Float64Array(dim);
      const r=new Float64Array(dim);
      for(let j=0;j<m;j++){
        const w=vectors[j*m];
        for(let k=0;k<dim;k++){
          direction[k]+=w*subspace[j][k];
          r[k]+=w*(images[j][k]-value*subspace[j][k]);
        }
      }
      residual=Math.sqrt(dot(r,r));
      if(residual<2e-7)break;
      x=r.map((v,i)=>v/Math.max(.12,diag[i]-value));
    }
    if(!Number.isFinite(value)||!Number.isFinite(residual))throw Error('Non-finite orbital curvature.');
    const status=value< -1e-5?'unstable':residual>=2e-7?'inconclusive':value<1e-5?'near_zero':'no_negative_mode_found';
    return {status,dimension:dim,steps:images.length,curvatureHa:value,residualHa:residual,direction};
  }
  function stability(mos,occ,ro,F,build,H){
    const n=mos[0].values.length,n2=n*n;
    const project=(C,M)=>matmul(C,matmul(M,C),true);
    const operators=mos.map(({C},s)=>project(C,F[s]));
    const pairs=[],diag=[];
    // A ROHF rotation is shared by the two spin spaces. Include closed/open,
    // open/virtual and closed/virtual variations once each.
    for(let s=0;s<2;s++)for(let a=occ[s];a<n;a++)for(let i=0;i<occ[s];i++){
      if(ro&&s===1&&a>=occ[0])continue;
      const mask=ro&&a>=occ[0]&&i<occ[1]?3:1<<s;
      let gap=0;
      for(let t=0;t<2;t++)if(mask&(1<<t)){
        gap+=operators[t][a*n+a]-operators[t][i*n+i];
      }
      pairs.push({a,i,mask});diag.push(2*gap);
    }
    const apply=x=>{
      const K=[new Float64Array(n2),new Float64Array(n2)];
      const L=[new Float64Array(n2),new Float64Array(n2)];
      pairs.forEach(({a,i,mask},k)=>{
        for(let s=0;s<2;s++){
          if(ro||(mask&(1<<s))){K[s][a*n+i]=x[k];K[s][i*n+a]=-x[k]}
          if(mask&(1<<s))L[s][a*n+i]=L[s][i*n+a]=x[k];
        }
      });
      const dp=mos.map(({C},s)=>{
        const cl=matmul(C,L[s]),p=new Float64Array(n2);
        for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
          let v=0;
          for(let k=0;k<n;k++)v+=cl[i*n+k]*C[j*n+k];
          p[i*n+j]=p[j*n+i]=v;
        }
        return p;
      });
      const delta=build(dp[0],dp[1]);
      const response=mos.map(({C},s)=>{
        const fk=matmul(operators[s],K[s]);
        const g=project(C,delta[s].map((v,i)=>v-H[i]));
        for(let a=0;a<n;a++)for(let i=0;i<n;i++)g[a*n+i]+=fk[a*n+i]+fk[i*n+a];
        return g;
      });
      return Float64Array.from(pairs,({a,i,mask})=>2*((mask&1?response[0][a*n+i]:0)+(mask&2?response[1][a*n+i]:0)));
    };
    const {direction,...info}=lowestCurvature(Float64Array.from(diag),apply);
    function rotate(scale){
      return mos.map(({C},s)=>{
        // Orthogonal Givens steps preserve idempotency and both electron counts.
        const co=C.slice();
        pairs.forEach(({a,i,mask},j)=>{
          if(!ro&&!(mask&(1<<s)))return;
          const angle=scale*direction[j],u=Math.cos(angle),v=Math.sin(angle);
          for(let k=0;k<n;k++){
            const l=k*n+i,h=k*n+a,ci=co[l],ca=co[h];
            co[l]=u*ci+v*ca;co[h]=u*ca-v*ci;
          }
        });
        return occupiedDensity(co,n,occ[s]);
      });
    }
    return {info,rotate};
  }

  // A single, worker-local cache entry. The key is based on normalized physical inputs.
  // Never expose mutable integral buffers to callers, or cache calculations with external charges.
  const sessions=new WeakSet();
  function singlePoints(){
    const cache={};sessions.add(cache);
    return (args,progress)=>run(args,progress,cache);
  }
  function run(input,onProgress,cache) {
    return solveSCF(input,onProgress,cache,true);
  }
  // A force evaluation consumes only the UHF state. Keep its full stability
  // search. The independent ROHF comparison belongs to single-point reports.
  function uhfGradientReference(input){
    return solveSCF({...input,method:'uhf'},null,null,false);
  }
  function solveSCF(input,onProgress,cache,reportSpinPair) {
    const tuning=validateTuning(input.tuning);
    const {method='rhf',multiplicity=1,maxIterations=tuning.maxIterations,frozenCore=false,custom,restart}=input;
    const mode=typeof method==='string'?method.toLowerCase():'';
    const restrictedOpen=mode==='rohf',unrestricted=mode==='uhf'||restrictedOpen, scs=mode==='scs-mp2', correlated=mode==='mp2'||scs;
    const lda=mode==='lda';
    if (!unrestricted && !correlated && !lda && mode!=='rhf' && custom?.type!=='correction') {
      throw Error(message(`For local calculations, choose RHF, UHF, ROHF, LDA, MP2 or SCS-MP2.`,'ローカルの電子状態計算では RHF、UHF、ROHF、LDA、MP2 または SCS-MP2 を選択してください。'));
    }
    if (!unrestricted && multiplicity!==1) throw Error(message(`Use UHF or ROHF unless the system is a closed-shell singlet (multiplicity 1).`,'閉殻一重項（多重度 1）以外には UHF または ROHF を選択してください。'));
    if (!Number.isInteger(maxIterations) || maxIterations<1 || maxIterations>1000) {
      throw Error(message(`Set the iteration limit to an integer from 1 through 1,000.`,'反復上限は 1〜1000 の整数で指定してください。'));
    }
    tuning.maxIterations=maxIterations;
    if(!globalThis.AetherSCFRules&&typeof require==='function')require('./scf-rules.js');
    const compact=!input.includeIntegrals&&!custom&&(mode==='rhf'||unrestricted);
    const limit=compact?globalThis.AetherSCFRules?.basisLimit(mode,input.task)??MAX_BASIS:MAX_BASIS;
    const setup=prepare(input,limit);
    const {n,nuclei,basis,basisSet,nuclearEnergy,electrons}=setup;
    if(lda&&n>24) throw Error(message(`LDA quadrature supports up to 24 basis functions.`,'LDA の数値積分は 24 基底関数までです。'));
    if(!unrestricted && (electrons<2 || electrons>2*n || electrons%2)) {
      throw Error(message(`The electron count is ${electrons}. A closed shell requires an even count from 2 through ${2*n}.`,'電子数は '+electrons+' です。閉殻系では 2〜'+2*n+' の偶数にしてください。'));
    }
    const nAlpha=(electrons+multiplicity-1)/2,nBeta=electrons-nAlpha;
    if(!Number.isInteger(multiplicity) || multiplicity<1 || electrons<1 || !Number.isInteger(nAlpha) ||
        nAlpha>n || nBeta<0) throw Error(message(`Electron count, spin multiplicity and number of basis functions are inconsistent.`,'電子数・スピン多重度・基底関数の数が一致しません。'));
    const occupancy=unrestricted?[nAlpha,nBeta]:[nAlpha];
    let frozen=0;
    if(correlated) {
      frozen=frozenCore===true?nuclei.reduce((c,a)=>c+(a.Z<=2?0:a.Z<=10?1:5),0):
        frozenCore===false?0:frozenCore;
      if(!Number.isInteger(frozen)||frozen<0||frozen>=nAlpha) throw Error(message(`Check the number of frozen core orbitals.`,'凍結する内殻軌道の数を確認してください。'));
      if(nAlpha===n) throw Error(message(`MP2 requires a virtual orbital. Use RHF for this basis and electron count.`,'MP2 には空軌道が必要です。この基底と電子数では RHF を選択してください。'));
    }
    const key=[restrictedOpen?'ROHF':unrestricted?'UHF':lda?'LDA_X':'RHF',basisSet,nAlpha,nBeta,...nuclei.map(a=>a.Z)].join('/');
    const previous=restart==null?null:restarter(restart,key,n,occupancy.length);
    const integralStart=clock();
    const cacheable=sessions.has(cache)&&!input.includeIntegrals&&!setup.external.length;
    const cacheKey=cacheable&&JSON.stringify([basisSet,nuclei,input.charge||0,tuning.screening,tuning.symmetry]);
    const cacheHit=cacheable&&cache.key===cacheKey;
    if(cacheable&&!cacheHit){delete cache.data;delete cache.key;delete cache.reference}
    const data=cacheHit?cache.data:buildIntegrals(setup,tuning);
    if(cacheable&&!cacheHit){cache.key=cacheKey;cache.data=data}
    const scfStart=clock();
    const {overlap:S,core:H,dipole:D,eri}=data;
    // A worker session holds at most one closed-shell reference. An RHF
    // determinant does not depend on the subsequent frozen-core partition.
    // Restarts, embedding, custom models and state searches never use it.
    const reusable=cacheable&&!previous&&!custom&&!unrestricted&&!lda;
    const referenceKey=reusable&&JSON.stringify([key,tuning]);
    const saved=reusable&&cacheHit&&cache.reference;
    if(saved&&saved.key===referenceKey&&saved.backend===globalThis.AetherRust){
      const {diagnostics,energies}=saved.state;
      const info={...diagnostics,symmetryOperations:[...diagnostics.symmetryOperations],
        integralCacheHit:true,integralMs:scfStart-integralStart,referenceCacheHit:true,scfMs:0,totalCycles:0};
      return report({...saved.state,diagnostics:info,energies:energies.slice()},saved);
    }
    function report({ro,matrices,mos,energy,electronicEnergy,diagnostics,energies,iteration,xc},saved){
      const P=unrestricted?matrices[0].map((v,i)=>v+matrices[1][i]):matrices[0];
      const spin=unrestricted?matrices[0].map((v,i)=>v-matrices[1][i]):null;
      const charges=populations(P,S,basis,nuclei).map((p,i)=>nuclei[i].Z-p);
      const spinPopulations=spin?populations(spin,S,basis,nuclei):nuclei.map(()=>0);
      const spinSquared=unrestricted?spinSquare(mos,S,nAlpha,nBeta):0;
      const dipole=D.map((M,k)=>DEBYE*(nuclei.reduce((s,a)=>s+a.Z*a.r[k],0)-dot(P,M)));
      const orbitals=mos.flatMap((mo,s)=>mo.values.map((e,k)=>({
        energy:e,occupation:k<occupancy[s]?(unrestricted?1:2):0,
        ...(unrestricted?{spin:s?'beta':'alpha'}:{}),
        coefficients:Array.from({length:n},(_,i)=>mo.C[i*n+k])
      })));
      if(unrestricted) orbitals.sort((a,b)=>b.occupation-a.occupation || a.energy-b.energy);
      const fields={};
      if(data.embedding) {
        fields.embeddingNuclearEnergy=data.embeddingNuclearEnergy;
        fields.embeddingEnergy=data.embeddingNuclearEnergy+dot(P,data.embedding);
        // Hellmann–Feynman derivatives at stationary SCF density. MP2
        // gradients require a relaxed correlated density not available here.
        if(!correlated) {
          const esp=makePotentialEvaluator({atoms:input.atoms,basis,orbitals});
          fields.pointChargeGradients=input.pointCharges.map(({x,y,z,q})=>esp.gradient(x,y,z).map(v=>q*v));
        }
      }
      let contributions={};
      if(correlated){
        // The spin components are independent of the SCS weights.
        if(saved?.mp2?.frozen===frozen){
          contributions=saved.mp2.components;
          diagnostics.correlationCacheHit=true;
        }else{
          contributions=mp2(eri,mos[0],nAlpha,frozen);
          if(saved)saved.mp2={frozen,components:contributions};
        }
      }
      const correction=correlated?contributions.sameSpinEnergy*(scs?1/3:1)+
        contributions.oppositeSpinEnergy*(scs?1.2:1):0;
      const result={
        energy:energy+correction,scfEnergy:energy,correlationEnergy:correlated?correction:null,
        ...fields,tuning,diagnostics,
        ...(xc?{functional:'LDA_X',exchangeEnergy:xc.exchangeEnergy,gridElectrons:xc.gridElectrons,gridPoints:xc.gridPoints}:{}),
        ...contributions,frozenCore:frozen,energies,nuclearEnergy,electronicEnergy:electronicEnergy+correction,
        orbitals,charges,basis,basisSet,electrons,nAlpha,nBeta,spinSquared,spinPopulations,
        iterations:iteration,converged:true,dipole,dipoleDebye:Math.hypot(...dipole),
        restart:{format:'aether.density.v1',key:ro?key.replace(/^UHF/,'ROHF'):key,matrices:matrices.map(p=>Array.from(p))},
        ...(input.includeIntegrals?{integrals:data}:{})
      };
      return result;
    }
    const X=orthogonalizer(S),native=globalThis.AetherRust?.scf?.(n,X,S);
    const exchange=lda?exchangeGrid(setup):null;
    const nativeFock=globalThis.AetherRust?.prepare(data);
    const buildFock=nativeFock||((p,q,xc)=>fock(data,p,q,xc));
    const checkState=unrestricted&&multiplicity>1&&nBeta>0&&tuning.stateSearch==='auto';
    const base=previous||(tuning.guess==='core'?null:[initialDensity(nuclei,basis,S)]);
    let totalCycles=0;
    function iterate(ro,seed,label,start=0){
      const guess=label;
      let diisStart=Math.max(start,unrestricted&&!previous?4:1,tuning.diisStart);
      const diagnostics={...data.diagnostics,symmetryOperations:[...data.diagnostics.symmetryOperations],integralCacheHit:cacheHit,integralMs:scfStart-integralStart,guess,
        effectiveDiisStart:tuning.diis?diisStart:null,diisSteps:0,shiftedSteps:0,dampedSteps:0};
      const history=[],energies=[];
      history.gram=Array.from({length:tuning.diisHistory},()=>new Float64Array(tuning.diisHistory));
      if(native)diagnostics.orbitalBackend='rust-wasm-fp64';
      function diagonalize(F,k,mix=0) {
        const result=native?.solve?.(F,occupancy[k],unrestricted?1:2,mix);
        if(result)return result;
        return solveOrbitals(F,X,occupancy[k],unrestricted?1:2,mix);
      }
      function orbitals(operators){
        if(!ro)return operators.map((f,k)=>diagonalize(f,k));
        const a=diagonalize(operators[0],0);
        return [a,{...a,P:occupiedDensity(a.C,n,nBeta)}];
      }
      if(nativeFock)diagnostics.fockBackend='rust-wasm-fp64';
      let F0=seed?buildFock(seed[0],seed[1],exchange?.(seed[0])):[H];
      if(ro&&F0.length===2)F0=[openFock(F0,seed,S)];
      const rules=tuning.iterationRules&&JSON.parse(tuning.iterationRules);
      if(rules)diagnostics.ruleMatches=0;
      let oldF=F0,shift=tuning.levelShift;
      let matrices=ro?orbitals(F0).map(m=>m.P):occupancy.map((_,k)=>{
        const mix=!previous&&unrestricted&&multiplicity===1?(k===0 ? .15 : -.15):0;
        return diagonalize(F0[k]||F0[0],k,mix).P;
      });
      // Only intervene in an automatic, stalled open-shell search. Keep the
      // original budget and guess. DIIS needs a fresh history *after* damping.
      const canRecover=checkState&&!ro&&!previous&&label==='atomic'&&!rules&&
        tuning.diis&&tuning.diisStart===1&&tuning.diisHistory===8&&!tuning.damping&&!tuning.levelShift&&maxIterations>=80;
      const original=canRecover?matrices:null;
      let recoveryEnd=0;
      for(let iteration=1;iteration<=maxIterations;iteration++) {
        totalCycles++;
        const xc=exchange?.(matrices[0]);
        const F=buildFock(matrices[0],matrices[1],xc);
        // Half of Tr[P v_x] accounts for 2/3 E_x in the Fock contraction.
        const electronicEnergy=matrices.reduce((e,P,k)=>e+0.5*(dot(P,H)+dot(P,F[k])),xc?xc.exchangeEnergy/3:0);
        const energy=electronicEnergy+nuclearEnergy;
        if(!Number.isFinite(energy)) throw Error(message(`The calculation failed numerically. Check the input geometry.`,'数値計算に失敗しました。入力構造を確認してください。'));
        const delta=iteration===1?null:energy-energies[iteration-2];
        energies.push(energy);
        onProgress?.({iteration,energy,delta,...(checkState?{phase:label,totalCycles,method:ro?'rohf':'uhf'}:{})});
        const effective=ro?[openFock(F,matrices,S)]:F;
        if (delta!==null && Math.abs(delta)<tuning.energyTolerance) {
          const mos=orbitals(effective);
          let maxDelta=0;
          matrices.forEach((P,k)=>{
            for(let i=0;i<P.length;i++) maxDelta=Math.max(maxDelta,Math.abs(P[i]-mos[k].P[i]));
          });
          if(maxDelta<tuning.densityTolerance) {
            diagnostics.scfMs=clock()-scfStart;
            diagnostics.energyResidual=Math.abs(delta);
            diagnostics.densityResidual=maxDelta;
            if(xc&&Math.abs(xc.gridElectrons-electrons)>1e-4) throw Error(message(`LDA integration failed the accuracy check. Check the distances between atoms.`,'LDA の積分精度が不十分です。原子間距離を確認してください。'));
            const args={ro,matrices,mos,energy,electronicEnergy,diagnostics,energies,iteration,xc};
            if(reusable&&cache.data===data){
              // Own every array that might be transferred to the UI or backed
              // by a temporary native solver buffer. Never retain a result object.
              cache.reference={
                key:referenceKey,backend:globalThis.AetherRust,
                state:{...args,diagnostics:{...diagnostics,symmetryOperations:[...diagnostics.symmetryOperations]},
                  energies:energies.slice(),matrices:[matrices[0].slice()],
                  mos:[{C:mos[0].C.slice(),values:mos[0].values.slice()}]}
              };
            }
            const result=report(args,reusable&&cache.data===data?cache.reference:null);
            return {result,mos,F};
          }
        }
        // Give the unrestricted density a few physical Fock steps before
        // extrapolation; early DIIS can collapse an emerging broken symmetry.
        if(canRecover&&iteration===32){
          const window=energies.slice(-8);
          const spread=Math.max(...window)-Math.min(...window);
          const rises=window.slice(1).filter((v,i)=>v>window[i]).length;
          if(rises>0&&rises<7&&spread>Math.max(1e-6,100*tuning.energyTolerance)){
            history.length=0;
            matrices=original;
            oldF=F0;
            shift=.5;
            recoveryEnd=iteration+24;
            diisStart=recoveryEnd+1;
            diagnostics.effectiveDiisStart=diisStart;
            diagnostics.recovery={iteration,spread,levelShift:shift,damping:.55,diisStart};
            continue;
          }
        }
        const rule=rules&&AetherSCFRules.match(rules,iteration,energies,tuning.energyTolerance);
        if(rule)diagnostics.ruleMatches++;
        if(rule?.clear)history.length=0;
        let next=effective;
        if((rule?.diis??tuning.diis)&&iteration>=diisStart){
          const density=ro?[matrices[0].map((v,i)=>v+matrices[1][i])]:matrices;
          next=extrapolate(history,effective,density,S,X,tuning.diisHistory,native);
        }
        if(next!==effective)diagnostics.diisSteps++;
        const damping=rule?.damping??(iteration<=recoveryEnd ? diagnostics.recovery.damping :
          iteration<=tuning.dampingSteps ? tuning.damping : 0);
        if(damping){
          const w=damping;
          next=next.map((f,k)=>{
            const last=oldF[k]||oldF[0];
            return f.map((v,i)=>(1-w)*v+w*last[i]);
          });
          diagnostics.dampedSteps++;
        }
        oldF=next;
        // Shift only virtual levels during the early iterations. The energy,
        // convergence check and final orbitals always use the physical Fock.
        // https://pyscf.org/_modules/pyscf/scf/hf.html#level_shift
        if(delta!==null&&Math.abs(delta)<Math.max(1e-6,10*tuning.energyTolerance))shift=0;
        if(shift){
          diagnostics.shiftedSteps++;
          next=next.map((f,k)=>{
            const occupied=matmul(S,matmul(matrices[k],S));
            return f.map((v,i)=>v+shift*(S[i]-occupied[i]/(unrestricted?1:2)));
          });
        }
        matrices=orbitals(next).map(m=>m.P);
      }
      throw Error(message(`SCF did not converge in ${maxIterations} iterations. Check geometry, charge, method and multiplicity.`,'SCF が '+maxIterations+' 回で収束しませんでした。構造、電荷、手法と多重度を確認してください。'));
    }
    // A free diatomic admits a continuum of rotations about its axis, and
    // for identical centres also inversion. Select a reproducible SCF seed
    // from the spin density, independently of charge and electric dipole.
    function spinFrame(matrices){
      if(nuclei.length!==2||setup.external.length||basis.some(b=>b.axis< -1||b.axis>2))return;
      const [a,b]=nuclei, equal=a.Z===b.Z;
      const unit=v=>v.map(x=>x/Math.hypot(...v));
      const cross=([x,y,z],[u,v,w])=>[y*w-z*v,z*u-x*w,x*v-y*u];
      let axis=unit(b.r.map((x,k)=>x-a.r[k]));
      const indices=[0,1,2].sort((i,j)=>Math.abs(axis[i])-Math.abs(axis[j]));
      if(equal&&axis[indices[2]]<0)axis=axis.map(x=>-x);
      const perp=v=>v.map((x,k)=>x-axis[k]*dot(axis,v));
      const spin=matrices[0].map((x,k)=>x-matrices[1][k]);
      const moment=D.map((M,k)=>dot(spin,M)-.5*(a.r[k]+b.r[k])*dot(spin,S));
      // Do not orient numerically vanishing spin moments (units of bohr).
      const invert=equal&&dot(axis,moment)< -1e-7;
      const transverse=perp(invert?moment.map(x=>-x):moment);
      const rotate=Math.hypot(...transverse)>1e-7;
      if(!rotate&&!invert&&(!equal||Math.abs(dot(axis,moment))<=1e-7))return;
      const target=unit(perp([0,1,2].map(i=>Number(i===indices[0]))));
      const u=rotate?unit(transverse):target,v=cross(axis,u),w=cross(axis,target);
      const T=new Float64Array(n*n);
      for(let i=0;i<n;i++){
        const row=invert?(i+n/2)%n:i,k=basis[i].axis;
        if(k===-1)T[row*n+i]=1;
        else for(let j=0;j<3;j++)
          T[row*n+i-k+j]=(invert?-1:1)*(target[k]*u[j]+w[k]*v[j]+axis[k]*axis[j]);
      }
      const seed=matrices.map(p=>{
        const tmp=matmul(T,p),out=new Float64Array(n*n);
        for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let k=0;k<n;k++)
          out[i*n+j]+=tmp[i*n+k]*T[j*n+k];
        return out;
      });
      return {seed,info:{axis,moment,transverseTarget:rotate?target:null,invert}};
    }
    function solveState(ro,initial,label){
      let current=iterate(ro,initial,label);
      if(!checkState)return current.result;
      const method=ro?'rohf':'uhf',summary=r=>({energy:r.energy,spinSquared:r.spinSquared,iterations:r.iterations,charges:r.charges});
      const first=summary(current.result),attempts=[],checks=[];
      let accepted=0;
      for(;;){
        const probe=stability(current.mos,occupancy,ro,current.F,buildFock,H);
        checks.push(probe.info);
        if(probe.info.status!=='unstable'||accepted>=3)break;
        let best=current;
        for(const sign of [-1,1]){
          const record={round:accepted+1,sign};
          attempts.push(record);
          let trial;
          // Guard a finite step by the exact unshifted variational energy.
          for(let step=.85;step>=.025;step*=.5){
            const p=probe.rotate(sign*step);
            const f=buildFock(...p);
            const e=nuclearEnergy+p.reduce((v,P,s)=>v+.5*(dot(P,H)+dot(P,f[s])),0);
            if(e<current.result.energy-1e-12){trial=p;record.step=step;record.trialEnergy=e;break}
          }
          if(!trial){record.status='no_descent';continue}
          try{
            const candidate=iterate(ro,trial,'orbital-rotation',9);
            Object.assign(record,summary(candidate.result),{status:'converged'});
            if(candidate.result.energy<best.result.energy)best=candidate;
          }catch(error){
            if(!/SCF did not converge|SCF が/.test(error.message))throw error;
            record.status='not_converged';
          }
        }
        if(best.result.energy>=current.result.energy-1e-9)break;
        accepted++;
        current=best;
      }
      const frame=spinFrame(current.result.restart.matrices);
      if(frame){
        // Rebuild both Focks and solve the original equations in the lab
        // coordinates. Never rotate the reported observables.
        const trial=iterate(ro,frame.seed,'spin-frame');
        const delta=trial.result.energy-current.result.energy;
        let drift=0;
        trial.result.restart.matrices.forEach((p,s)=>p.forEach((x,k)=>{
          drift=Math.max(drift,Math.abs(x-frame.seed[s][k]));
        }));
        const keep=Math.abs(delta)<=1e-9&&drift<=1e-6;
        Object.assign(frame.info,{energyChangeHa:delta,maxDensityChange:drift,accepted:keep});
        if(keep){
          current=trial;
          checks.push(stability(current.mos,occupancy,ro,current.F,buildFock,H).info);
        }
      }
      const r=current.result;
      r.stateSearch={method,space:'real_internal',first,attempts,checks,accepted,status:checks.at(-1).status,
        ...(frame?{frame:frame.info}:{})};
      return r;
    }
    const r=solveState(restrictedOpen,base,previous?'restart':tuning.guess);
    if(checkState){
      const sz=(nAlpha-nBeta)/2;
      if(reportSpinPair&&!restrictedOpen&&r.spinSquared-sz*(sz+1)>.05){
        try{
          const pure=solveState(true,[initialDensity(nuclei,basis,S)],'spin-pure');
          r.spinPureReference={method:'rohf',converged:true,energy:pure.energy,spinSquared:pure.spinSquared,
            charges:pure.charges,dipole:pure.dipole,iterations:pure.iterations,stateSearch:pure.stateSearch};
        }catch(error){
          if(!/SCF did not converge|SCF が/.test(error.message))throw error;
          r.spinPureReference={method:'rohf',converged:false,reason:error.message};
        }
      }
      r.diagnostics.totalCycles=totalCycles;
      r.diagnostics.scfMs=clock()-scfStart;
    }
    return r;
  }
  // Reuse the canonical RHF coefficients and AO integrals from this exact SCF.
  function mp2FromReference(r){
    const n=r.orbitals.length,C=new Float64Array(n*n);
    for(let j=0;j<n;j++)for(let i=0;i<n;i++)C[i*n+j]=r.orbitals[j].coefficients[i];
    const {sameSpinEnergy,oppositeSpinEnergy}=mp2(r.integrals.eri,{C,values:r.orbitals.map(o=>o.energy)},r.nAlpha,0);
    return r.energy+sameSpinEnergy+oppositeSpinEnergy;
  }
  globalThis.Chem=Object.freeze({run,uhfGradientReference,mp2FromReference,singlePoints,evaluate,density,spinDensity,makeDensityEvaluator,makePotentialEvaluator,integrals,countBasis,atomicNumbers,eigen,
    // Shared FP64 kernels for the coupled browser NEO-HF solver. Build the
    // clamped reference first, which also initializes the Boys table.
    neo:Object.freeze({BOHR,makePair,repulsion,orthogonalizer,solveOrbitals,matmul,fock,extrapolate,dot,
      mixResidual,assemble,contractBlock,eriBlocks:(blocks,width)=>globalThis.AetherRust?.eriBlocks?.(blocks,table,width)}),
    validateTuning,tuningDefaults,
    basisSets:Object.freeze(Object.keys(basisData)),maxBasis:MAX_BASIS});
})();
