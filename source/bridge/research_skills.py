"""Progressive discovery and goal execution over Study. Pure data never grants execution rights."""
import functools
import json
from pathlib import Path
import re
import math
import hashlib

HERE=Path(__file__).resolve().parent
# title | scope and exclusion | decision before interpretation | local theory reference
PROFILES="""rhf|Hartree–Fock closed shell SCF 基底状態|A restricted determinant pairs electrons. Avoid near degeneracy.|Check occupation and stability, then vary basis and evaluate correlation.|aether-scf
uhf|Open shell radical 開殻 ラジカル|Independent spin orbitals can lower symmetry. A small energy change does not fix the spin.|Compare S² with S(S+1), inspect occupations and test other initial states.|aether-scf
b3lyp|Hybrid DFT density functional 密度汎関数|Hybrid exchange and approximate correlation. Avoid inferring a fundamental gap from eigenvalues.|Refine integration grid and basis, compare a second functional.|pyscf
mp2|MP2 electron correlation 電子相関|Second-order perturbation about HF. Avoid near-zero denominators.|Match frozen cores, check the reference and increase polarization before extrapolating.|pyscf
ccsd|CCSD coupled cluster|Singles and doubles on one reference. Do not assume a multireference state is described.|Inspect amplitudes and compare with active-space results.|pyscf
ccsd(t)|CCSD(T) perturbative triples|Perturbative triples need a good reference. Two electrons do not exercise triples.|Test a many-electron system before assessing the triples correction.|pyscf
casci|CASCI active space|Diagonalize in fixed orbitals. Misses external dynamical correlation.|Track orbital character, root and natural occupations across active spaces.|pyscf-advanced
casscf|CASSCF multireference 多参照|Optimize orbitals and CI coefficients together. Avoid untracked state crossings.|Compare roots by character and expand the active space.|pyscf-advanced
ir|IR vibrational modes 振動 赤外|Harmonic Hessian. Unoptimized structures are diagnostics only.|Verify stationary point and projected imaginary frequencies. Separate fundamentals from harmonic values.|water-hd
nmr|NMR magnetic shielding 遮蔽|Absolute RHF shielding is not a chemical shift.|Match reference, solvent and conformer populations before comparing spectra.|pyscf
tda|Tamm–Dancoff excited states UV Vis 励起 光吸収|Linear excitation in a truncated space. Not a dynamical trajectory.|Inspect oscillator strengths and state character. Reduce roots if the space is too small.|photophysics
neo-hf|Molecular NEO proton density 水素結合 核量子効果 分子NEO|Static product of electronic and nuclear mean fields. No explicit electron–proton correlation or time evolution.|Compare H and D at identical geometry and quantized sites. Test nuclear angular functions and density extent separately.|neo-extended
neo-dft|NEO DFT EPC 電子核相関|Coupled densities with approximate correlation. Never infer D parameter validity from an H fit.|Record EPC choice per isotope. Converge grid and nuclear basis and compare with the no-EPC control.|neo-extended
neo-fci|NEO FCI exact finite space|Coupled electron and nucleus states in a finite basis. Not a complete-basis prediction.|Verify particle counts and enlarge both bases while tracking root character.|neo-extended
neo-mp2|NEO MP2 correlated proton|Perturbation to a multicomponent reference. Avoid small gaps.|Check component correlation energies and virtual-space convergence.|neo-extended
neo-casci|NEO CASCI|Fixed orbital multicomponent active space. No orbital relaxation guarantee.|Vary selected orbitals and nuclear basis independently.|neo-extended
neo-casscf|NEO CASSCF|Variational orbital relaxation in a finite multicomponent space. Local stationary solutions may differ.|Inspect occupation, orbital gradient and root identity.|neo-extended
neo-tddft|NEO TDDFT electron proton response 光誘起|Coupled linear response. A transition is not a proton transfer rate.|Track electronic versus nuclear transition character, EPC and oscillator strength.|neo-td-fast
periodic-neo|Periodic NEO H/D isotope effects semiconductor band gap LiH LiD 同位体 半導体 バンドギャップ 重水素|Periodic coupled electron and quantum nucleus SCF. A sampled Kohn–Sham gap is not an optical threshold.|Verify D minus H in meV from like-for-like gaps in eV. Vary mesh, cutoff, electronic and nuclear bases independently and track band edges.|periodic-neo
ice-rules|Ice Ic Ice Ih water hydrogen bond network 氷 水素結合網|Proton ordering and geometry only. A valid ice-rule configuration is not a free energy.|Compare equal formula units across proton orderings and cell sizes before estimating an isotope shift.|ice-rules
phase-diagram|Phase diagram convex hull battery 相図 凸包 電池|Formation energies relative to a common reservoir. Do not mix incompatible functional offsets.|Add competing phases, verify per-atom normalization and recompute the hull.|phase-diagram
instanton|Proton tunnelling action トンネル作用|Optimize a fixed-end imaginary-time path. Action alone is not a splitting.|Refine beads and duration and compare distinct paths including heavy atoms.|instanton
instanton-splitting|Tunnelling splitting トンネル分裂|Semiclassical fluctuation model. No absolute prediction from an unverified model barrier.|Check negative and zero modes, prefactor stability, symmetry and PES provenance.|instanton
pcet-anharmonic|PCET proton coupled electron transfer KIE 速度 同位体効果|Vibronic overlaps weighted by a supplied coupling and reorganization model. Not an ab initio coupling.|Converge thermal levels, proton grid and temperature. Compare conditional H and D rates with matched driving forces.|neo-pcet
porous|MOF CO2 adsorption 吸着 多孔質|Rigid host and model interactions. Geometric accessibility is not experimental selectivity.|Check guest identity, finite cell, pressure, temperature, sampling and force-field validation.|porous
mlp-search|MLIP MLP training machine learning potential 学習ポテンシャル|Local pair radial fit. Not a foundation model or transferable DFT replacement.|Hold out structures, compare forces and per-atom energies, reject extrapolation.|mlp-search
quantum-observation|Photochemistry photolysis quantum yield Lindblad pulse dynamics 光化学 光分解 開放系 光パルス 非平衡|Reduced dynamical model with competing channels. A detector signal is not itself a yield.|Check probability balance and missing channels before comparison with experiment.|observation-sample
isotope-sweep|Isotope substitution patterns 同位体配置|Enumerate mass substitutions on a supplied potential. No automatic electronic relaxation.|Check symmetry weights and distinguish donor and spectator masses.|isotope-sweep
transfer-routes|Proton transfer malonaldehyde プロトン移動 マロンアルデヒド|Compare candidate paths on the supplied model. Not exhaustive mechanism discovery.|Check endpoints, competing paths and model dimension before ranking.|transfer-routes
tunnel-dynamics|Proton dynamics wave packet プロトンダイナミクス|Time propagation on a reduced Hamiltonian. Not a static NEO energy.|Check norm or lost flux and refine time step, grid and duration.|tunnel-dynamics
dmrg-hubbard|DMRG correlated chain|Finite lattice entanglement truncation. Not molecular orbital DMRG.|Increase bond dimension and compare small systems with exact diagonalization.|dmrg
diamond-bands|Band structure crystal 固体 バンド構造|Periodic orbital spectrum. Symmetry lines can miss extrema.|Scan the full Brillouin zone and vary basis and grid.|bands
optical-bulk|Optical response dielectric 光物性 誘電関数|Spectral response for supplied transitions. Missing excitons can shift peaks.|Refine k sampling and unoccupied bands before varying broadening.|optical-bulk
wannier-eph|Electron phonon Wannier|Interpolate supplied hopping derivatives. Missing matrix elements cannot be inferred.|Check grid and interpolation against direct values.|wannier-eph
solid-defects|Defect formation energy 欠陥|Formation energies depend on reservoirs. Not a raw total-energy difference.|Match stoichiometry and charge corrections and vary supercell size.|solid-properties
solid-transport|Electronic transport conductivity 電気伝導|Transport from band velocities and supplied scattering. No parameter-free mobility.|Refine energy sampling and test sensitivity to relaxation time.|solid-properties
solid-magnetism|Magnetism spin orbit 磁性|A reduced p-shell model. Not a material-specific magnetic ordering prediction.|Check electron filling and vary hopping and exchange.|solid-properties
crystal-symmetry|Crystal symmetry 結晶対称性|Operations preserving decorated geometry. Near symmetry is tolerance dependent.|Vary tolerance and verify mapped species and coordinates.|crystal-symmetry
material-response|Material response 材料応答|Response from supplied model inputs. Do not conflate with bulk measurements.|Verify normalization, units and perturbation regime.|material-response
vibronic|Vibronic spectra 振電|Harmonic vibrational overlaps. Not full reaction dynamics.|Test mode matching, intensity sums and thermal truncation.|vibronic
atom-pimd|PIMD path integral nuclear distribution 経路積分|Imaginary-time equilibrium sampling. Not real-time kinetics.|Refine beads and equilibration and report autocorrelation-aware uncertainty.|atom-pimd
selected-ci|Selected CI determinant selection|Truncated determinant expansion. Not full CI without convergence.|Lower selection threshold and inspect variational and perturbative contributions separately.|selected-ci
active-space|Active space selection 活性空間|Candidate orbitals from a reference. A heuristic cannot certify completeness.|Inspect valence, diffuse and near-degenerate orbitals and repeat larger spaces.|cas-resources
lattice-lih|Lattice phonons フォノン|Lattice response for a supplied model. Not a thermal expansion calculation.|Check acoustic modes, symmetry and grid convergence.|phonon
instanton-sampling|Active learning tunnelling 能動学習|Model uncertainty along selected paths. No guaranteed experimental error bound.|Validate selected points independently and propagate uncertainty to action.|instanton-sampling
hubbard-ring|Hubbard ring lattice|Finite interacting lattice. No direct material identification.|Check number sector, symmetry and interaction limits.|hubbard-ring
nuclear-path|Nuclear path 核の経路|Model nuclear path. Distinguish discretization from potential uncertainty.|Refine coordinate and boundary conditions before interpretation.|nuclear-path
orca|ORCA electronic energy and vibrations 外部計算|Local ORCA. Confirm license, basis and charge. No raw decks.|Check spin, SCF and geometry. Compare the same reference and use stationary points for spectroscopy.|local-research
psi4|Psi4 electronic energy and vibrations 外部計算|Local Psi4. Fixed geometry, conventional integrals.|Check spin and basis conventions. Frequency jobs differentiate gradients and need a stationary point.|local-research
insertion-voltage|Battery insertion voltage 電池 電圧|Reviewed script for mean insertion voltage from supplied endpoint energies in eV.|Match reference metal, stoichiometry and charge. No experimental operating curve follows.|local-research"""
INDEX={r[0]:r[1:] for r in (line.split('|') for line in PROFILES.splitlines())}
@functools.lru_cache(maxsize=1)
def examples():
    return json.loads((HERE/'research_examples.json').read_bytes())

def search(text='',limit=8):
    if not isinstance(text,str) or type(limit)!=int or not 1<=limit<=200:raise ValueError('Use a query and limit 1–200')
    q=text.lower().strip()
    def match(k):
        title=INDEX[k][0].lower()
        return (100 if q==k else 0)+sum(2+len(w) for w in set(re.findall('[a-z0-9]+|[一-龥ぁ-んァ-ンー]+',title+' '+k)) if len(w)>1 and w in q)
    ranked=sorted(INDEX,key=lambda k:-match(k))
    return [dict(id=k,title=INDEX[k][0]) for k in ranked if not q or match(k)][:limit]

def skill(k):
    if k not in INDEX:raise ValueError('Unknown skill. Search by goal or method.')
    title,scope,test,doc=INDEX[k]
    job=json.loads(json.dumps(examples()[k]))
    kind=job['kind']
    route=('external PySCF' if kind=='pyscf' else 'Aether + PySCF' if kind.startswith('NEO-') or kind in ('TDA','NMR','IR','bands','periodicNEO','selectedCI','activeSpace') else 'Aether model or analysis')
    if kind in ('orca','psi4'):route='External solver • '+kind
    if kind=='isolatedSkill':route='Isolated external analysis • '+job['skill']
    return dict(id=k,title=title,scope=scope,check=test,reference='docs/'+doc+'.md',route=route,example=job,
                validation='Pilot inputs only. No automatic claim of physical convergence or agreement with experiment.')

# Natural language suggests a route. Numerical settings must come from a declared input.
GOALS=[
 ('isotope-spectrum','NEO.?TDDFT|電子.?核','centroid|重心',['neo-tddft'],'Set windowEV, common electronic and nuclear bases and EPC. Require roots beyond the integration interval.'),
 ('isotope-pulse','赤外光|パルス|pulse','振動|vibration',['rhf','quantum-observation'],'Run solve with the matched curve and drive settings in examples/hd-pulse.json. Compare dark and isolated controls.'),
 ('tunnel-doublet','分裂|splitting','トンネル|インスタントン|instanton|tunnel',['instanton-splitting'],'Supply wells and deuteration sites. Compare the fluctuation result with a spectral reference where available.'),
 ('pcet-rates','PCET|プロトン共役電子移動','',['pcet-anharmonic'],'Supply electronic coupling, reorganization energy, driving force, temperature and paired proton wells.'),
 ('driven-density','lindblad|open.system|開放系|散逸','',['quantum-observation'],'Set engine open, Hamiltonian, jumps, initial state, duration and time refinement.'),
 ('isotope-screen','同位体|重水素|isotope|deuter','半導体|バンド|band|semiconductor',['periodic-neo','diamond-bands','optical-bulk'],'Supply candidate cells and sites, a fixed gap definition and one-factor convergence series per material.'),
 ('proton-transfer','malonaldehyde|マロンアルデヒド|proton transfer|プロトン移動','',['neo-hf','transfer-routes','instanton-splitting'],'Supply verified minima, PES and independent splitting at matched isotope and conditions.'),
 ('ice','ice i|氷','',['ice-rules','periodic-neo'],'Generate both phases, sample proton orderings and normalize to formula units. Geometry alone cannot rank the phases.'),
 ('adsorption','mof|吸着|adsorption','',['porous'],'Supply structures, CO₂ interactions, loading definition, pressure and temperature.'),
 ('mlip','mlip|machine learning potential|学習ポテンシャル','',['mlp-search'],'Separate training and validation structures, compare each candidate with independent DFT energies and forces.'),
 ('replication','論文|reproduce|replay|replicat','',['rhf'],'Supply the actual published input and source, then vary exactly one condition.')]
def suggest(goal):
    for name,a,b,ids,note in GOALS:
        if re.search(a,goal,re.I) and re.search(b,goal,re.I):
            return dict(route=name,skills=ids,required=note)
    return dict(route='search',skills=[i['id'] for i in search(goal)],required='Supply matched structures, models and target observable.')

def needs(condition,msg):
    if not condition:raise ValueError(msg)

def validate_job(k,q):
    ref=examples()[k]
    needs(isinstance(q,dict) and q.get('kind')==ref['kind'],'Use the declared kind for '+k)
    if q['kind']=='isolatedSkill':needs(q.get('skill')==ref['skill'],'Use the selected analysis only')
    if q['kind']=='pyscf':needs(q.get('method')==ref['method'],'Method does not match skill')
    needs(q.get('device','cpu')=='cpu' and not any(q.get(x) for x in ('gpu','mpi','remote','command','credentials','url','shell','external','executable')),'Only local CPU jobs are allowed')
    needs((q.get('pyscf') or {}).get('device','cpu')=='cpu','CPU only')
    atoms=q.get('atoms')
    if q['kind'] in ('pyscf','IR','TDA','NMR') or q['kind'].startswith('NEO-'):
        needs(isinstance(atoms,list) and atoms,'Supply atoms in angstrom')
        symbols='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split()
        charge=q.get('charge',0)
        mult=q.get('multiplicity',1)
        needs(type(charge)==type(mult)==int and mult>=1,'Use integer charge and positive multiplicity')
        n=-charge
        for a in atoms:
            needs(a.get('el') in symbols,'Unknown element. Check basis and pseudopotential support.')
            needs(all(type(a.get(d)) in (float,int) and math.isfinite(a[d]) for d in 'xyz'),'Use finite Cartesian coordinates')
            n+=symbols.index(a['el'])+1
        needs(n>0 and n>=mult-1 and (n+1-mult)%2==0,'Electron count and multiplicity conflict')
        needs(k!='rhf' or mult==1,'Use a supported open-shell reference')
    if k=='periodic-neo':
        b=q.get('bands',{})
        needs(b.get('atoms') and b.get('cell') and q.get('sites'),'Provide periodic atoms, cell and quantum sites')
        needs(len(set(q['sites']))==len(q['sites']) and all(type(i)==int and 1<=i<=len(b['atoms']) and b['atoms'][i-1]['el']=='H' for i in q['sites']),'Check one-based hydrogen sites')
    return q

def audit_result(record):
    result=record['result']
    notes=list(result.get('warnings') or [])
    if record['status']!='complete':notes.append(record.get('error') or record['status'])
    if result.get('converged') is False:
        if record['method']=='pyscf':notes.append('SCF failed. Review orbital state and mixing before using energy.')
        else:notes.append('Review numerical convergence of the selected observable.')
    if record['method']=='periodicNEO':
        notes.append('Test band edges, k mesh, precision and bases separately. SCF alone cannot validate an isotope shift.')
    frequencies=list(result.get('frequenciesCm') or [])
    frequencies.extend(m.get('frequency') for m in result.get('modes') or [] if isinstance(m,dict))
    if any(x<0 for x in frequencies if type(x) in (int,float)):notes.append('Inspect imaginary modes and stationary point identity.')
    if 'spinSquare' in record['metrics']:
        spin=(record['input'].get('multiplicity',1)-1)/2
        notes.append('Inspect spin purity. S² minus S(S+1) = '+str(record['metrics']['spinSquare']-spin*(spin+1)))
    return dict(id=record['id'],status=record['status'],digest=record['digest'],metrics=record['metrics'],
                origin='local-calculation',warnings=notes,wallSeconds=record.get('wallSeconds'))

def isotope_pair(jobs,rows):
    """Only a single H/D mass intervention can be attributed to isotope replacement."""
    if len(jobs)!=2 or any(j['skill']!='neo-hf' for j in jobs):return None
    keyed={}
    settings=[]
    for job in jobs:
        result=rows.get(job['id'])
        if not result or result['status']!='complete' or 'energyHa' not in result['metrics']:return None
        q=job['input'].copy()
        nuclei=q.get('nuclei')
        if not isinstance(nuclei,list) or len(nuclei)!=1:return None
        site=dict(nuclei[0])
        isotope=site.pop('isotope',None)
        q['nuclei']=[site]
        settings.append(q)
        keyed[isotope]=result
    if set(keyed)!={'H','D'}:return None
    if settings[0]!=settings[1]:
        return dict(status='incomparable',reason='Match geometry, site, electronic and nuclear settings before differencing.')
    return dict(status='matched-inputs',quantity='static NEO-HF total energy difference',unit='Ha',
                formula='energy(D) - energy(H)',value=keyed['D']['metrics']['energyHa']-keyed['H']['metrics']['energyHa'],
                sources={k:dict(id=v['id'],digest=v['digest']) for k,v in keyed.items()},
                limitation='Finite basis at a fixed geometry. No rate or tunnelling splitting follows.')

def compile_plan(study,spec):
    needs(isinstance(spec,dict) and not set(spec)-{'goal','steps','metric','axes','tolerance','pilot','hypothesis'},'Unknown field in workflow')
    goal=spec.get('goal')
    needs(isinstance(goal,str) and goal.strip(),'Specify a scientific goal')
    needs(type(spec.get('pilot',False))==bool,'pilot must be boolean')
    suggestions=suggest(goal)
    steps=spec.get('steps',[])
    needs(isinstance(steps,list),'Expected step list')
    if not steps:return dict(goal=goal,**suggestions,state='needs-input',jobs=[])
    seen=set()
    jobs=[]
    for d in steps:
        needs(isinstance(d,dict) and not set(d)-{'id','skill','input','after'},'Unknown step field')
        i,k,after=d.get('id'),d.get('skill'),d.get('after',[])
        needs(isinstance(i,str) and re.fullmatch('[a-zA-Z0-9_.-]+',i) and i not in seen,'Invalid or duplicate step id')
        needs(isinstance(after,list) and all(x in seen for x in after),'Dependencies must refer to earlier steps')
        needs(k in INDEX,'Unknown skill')
        q=d.get('input',examples()[k] if spec.get('pilot') else None)
        jobs.append(dict(id=i,skill=k,after=after,input=study._workflow_input(validate_job(k,q))))
        seen.add(i)
    if 'axes' in spec or 'tolerance' in spec:
        needs(isinstance(spec.get('metric'),str) and spec['metric'] and isinstance(spec.get('axes'),list) and spec['axes'] and all(isinstance(x,str) and x for x in spec['axes']),'Specify metric and axes together')
        tol=spec.get('tolerance')
        needs(tol is None or type(tol) in (int,float) and math.isfinite(tol) and tol>=0,'Specify a nonnegative tolerance')
    payload={**spec,'steps':jobs}
    token=hashlib.sha256(json.dumps(payload,sort_keys=True,allow_nan=False).encode()).hexdigest()
    estimates=study.estimate([j['input'] for j in jobs])
    return dict(goal=goal,**suggestions,workflow=token,spec=payload,state='preview',jobs=jobs,estimate=estimates)

def execute(study,spec,max_new=0,workers=1,max_cores=None,max_memory_mb=None):
    needs(type(max_new)==int and max_new>=0,'Use a nonnegative maxNew')
    if isinstance(spec,dict) and set(spec)=={'resume'}:
        plans=[e['text']['spec'] for e in study.events() if e['category']=='workflow-plan' and e['text'].get('workflow')==spec['resume']]
        needs(plans,'Unknown saved workflow')
        spec=plans[-1]
    plan=compile_plan(study,spec)
    if not plan['jobs']:return plan
    if not max_new:
        study._workflow_limits(plan['jobs'],workers,max_cores,max_memory_mb)
        return plan
    # Check CPU reservations before the first job can be claimed.
    study._workflow_limits(plan['jobs'],workers,max_cores,max_memory_mb)
    token=plan['workflow']
    study.note('workflow-plan',dict(workflow=token,spec=plan['spec']))
    jobs=plan['jobs']
    rows={}
    while True:
        ready=[j for j in jobs if j['id'] not in rows and all(rows.get(x,{}).get('status')=='complete' for x in j['after'])]
        if not ready or not max_new:break
        # Schedule only released dependencies. Never queue their children before success.
        ready=ready[:max_new]
        batch=study.plan([j['input'] for j in ready])
        ids=batch.ids
        before={i:study.get(i)['status'] for i in ids}
        study.resume(ids,max_new=max_new,workers=workers,max_cores=max_cores,max_memory_mb=max_memory_mb)
        docs=[study.get(i) for i in ids]
        max_new-=sum(status!='complete' for status in before.values())
        lookup={d['inputHash']:d for d in docs}
        for j in ready:
            # Study normalizes aliases. Match the canonical input using the same planner.
            h=study._workflow_digest(j['input'])
            d=lookup[h]
            rows[j['id']]={**audit_result(d),'reused':before[d['id']]=='complete'}
    records=[study.get(k) for k in dict.fromkeys(v['id'] for v in rows.values())]
    assessment=study.convergence(records,spec.get('metric'),spec.get('tolerance'),spec.get('axes')) if spec.get('axes') else []
    missing=[j['id'] for j in jobs if j['id'] not in rows]
    state='blocked' if any(v['status']!='complete' for v in rows.values()) else 'paused' if missing else 'complete'
    next_step='Inspect excluded calculations and correct inputs.' if state=='blocked' else 'Resume using the workflow id.' if missing else 'Refine the failed axis.' if any(v['status']=='refine' for v in assessment) else 'Check independent controls and physical convergence before making a claim.'
    out=dict(workflow=token,goal=spec['goal'],state=state,pilot=bool(spec.get('pilot')),results=rows,remaining=missing,
             convergence=assessment,physicalConvergence='unresolved',next=next_step)
    pair=isotope_pair(jobs,rows)
    if pair:out['comparison']=pair
    study.note('workflow-progress',out)
    return out
