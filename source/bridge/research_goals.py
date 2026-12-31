"""Compile a stated observable into trusted Study inputs before consuming a job.
Only use the operator's conditions and registered scientific methods. Never parse executable text.
"""
import copy
import re
import math
import runpy
from pathlib import Path

eng=runpy.run_path(str(Path(__file__).with_name('local_engines.py')))
def need(ok,why):
    if not ok:raise ValueError(why)

def request_part(goal):
    # A separate interpretation question must not substitute a different observable.
    need(type(goal)==str and 0<len(goal.strip())<=1500,'Supply one research question')
    parts=re.split(r'(?<=[.?。？])\s*(?=(?:is|does|can|are|do|would|will)\b|これは|この値は)',goal.strip(),maxsplit=1,flags=re.I)
    if len(parts)>1:
        need(not re.search(r'\b(?:calculate|compute|report|give|find)\b|計算し|求めて',parts[1],re.I),'Separate independent calculation requests')
    return parts[0],parts[1] if len(parts)>1 else ''

METHODS={
 'action':'Stationary fixed-end imaginary-time path on a supplied potential. S/hbar controls the exponent only.',
 'splitting':'Symmetric model doublet with a fluctuation prefactor. A splitting is an energy, not a thermal rate.',
 'kie':'Ratio of the supplied nonadiabatic PCET model rates k(H)/k(D). Check thermal and proton grid convergence.',
 'pulse':'One fixed Born–Oppenheimer curve and projected dipole shared by H and D. Driven anharmonic motion with specified Lindblad rates.',
 'energy':'Single point at the supplied geometry. Include nuclear repulsion. No thermal correction.',
 'orbitals':'Single point with occupied and virtual levels. Subtract HOMO from LUMO. No optical measurement.',
 'vibrations':'Evaluate the Hessian and normal modes. Fixed-geometry harmonic curvature. Check stationarity before interpreting spectroscopy.',
 'dipole':'Norm of the SCF reference dipole at fixed coordinates in debye.',
 'voltage':'Average insertion voltage from the given common-reference endpoint energies.',
 'isotopes':'Two static NEO-HF calculations. Vary only the mass label and subtract H from D. No splitting or rate.',
 'spectrum':'H and D oscillator-strength centroids in a common energy interval. Nuclear transitions can dominate. No assignment of individual lines or measured peaks.',
 'excitation':'Coupled electronic and nuclear linear response. No nonequilibrium propagation.',
 'open':'Trace-preserving reduced model with explicit initial populations, couplings, times and environment.',
 'pcet':'Use a PCET rate model with declared electronic coupling, driving force and environmental terms.',
 'periodic':'Compare sampled D and H gaps with identical reference, grid and sites. No optical onset follows.'}
def classify(goal):
    s=goal.lower()
    if re.search(r'\b(?:experimental|measured|experimentalist)\b|実測|実験値',s):return None
    if re.search(r'neo[- ]?tddft|電子.?核.{0,8}(?:励起|線形応答)',s) and re.search(r'centroid|重心',s):
        if re.search(r'optical gap|peak|band gap|peak height|ピーク|ギャップ|実時間|pulse|kinetics|速度|kinetic|emission|蛍光',s):return None
        if re.search(r'isotop|h/d|d₂o|重水素|同位体',s):return 'spectrum'
        return None
    # Select different physical models before looking for a scalar in a ground state.
    hits=[]
    if re.search(r'instanton|tunnell?ing|トンネル|インスタントン',s):
        if re.search(r'\brate|pcet|decay|pulse|速度|実時間|非平衡|光|散逸',s):return None
        action=bool(re.search(r'\baction\b|作用',s))
        split=bool(re.search(r'\bsplitting\b|分裂',s))
        if action==split:return None
        return 'action' if action else 'splitting'
    if (re.search(r'h/d|deuter|同位体|重水素',s) and re.search(r'パルス|pulse|赤外光',s)
        and re.search(r'振動|vibrational',s) and re.search(r'励起確率|占有|population|excited fraction',s)
        and not re.search(r'neo|electronic|電子|非断熱|rate constant|分解|収率|pcet|dft|mp2|ccsd|熱分布|thermal',s)):
        return 'pulse'
    if re.search(r'pcet|プロトン共役電子移動',s):
        if re.search(r'kie|kinetic isotope effect|速度論的同位体効果',s):hits.append('kie')
        elif re.search(r'rate|速度',s):hits.append('pcet')
        else:return None
    if re.search(r'lindblad|dissipat|decoherence|dephasing|open system|open-system|散逸|位相緩和|開放系',s):
        if not re.search(r'population|占有|存在確率|状態確率',s):return None
        hits.append('open')
    if re.search(r'neo.tddft|電子.?核.{0,8}(?:励起|線形応答)|(?:coupled|nuclear).{0,15}(?:excitation|linear response)',s):hits.append('excitation')
    if re.search(r'isotop|h/d|\bd[-−]h\b|重水素|同位体|e\(d\)',s):
        if re.search(r'band gap|bandgap|バンドギャップ',s):hits.append('periodic')
        elif re.search(r'energy|エネルギー',s):hits.append('isotopes')
    if len(hits)>1 or re.search(r'splitting|tunnel|absorption|photon yield|光吸収|光学|トンネル|分裂|収率|非断熱',s):return None
    if hits:
        action=hits[0]
        if action in ('open','excitation') and re.search(r'h/d|isotope shift|同位体差|同位体シフト',s):return None
        if action=='periodic' and re.search(r'\bh\s*(?:minus|[-−])\s*d\b|optical|exciton|光学|励起子',s):return None
        if action=='isotopes' and re.search(r'free energy|kinetic|barrier|vibration|activation|real.time|動力学|振動|障壁|自由エネルギー|速度|運動エネルギー|e\(h\)\s*[-−]\s*e\(d\)|h minus d',s):return None
        return action
    if re.search(r'non.equilibrium|dynamics|time.dependent|excited state|optical|非平衡|実時間|励起状態|自由エネルギー',s):return None
    return eng['identify'](goal)

def molecular(action,q,goal,spec,env):
    unit=eng['OBSERVABLES'][action][1]
    declared=set(re.findall(r'(?<![\w])(?:Ha|eV|meV|cm\^-1|kcal/mol|kJ/mol|Hz|GHz|nm)\b',goal))
    need(not declared or declared=={unit},'Check requested units. This observable is reported in '+unit)
    need(q.get('atoms') and q.get('basis') and type(q.get('charge'))==int and type(q.get('multiplicity'))==int,
         'Provide atoms in angstrom, basis, charge and multiplicity')
    need(isinstance(q['atoms'],list) and q['multiplicity']>0,'Check the structure and spin')
    need(not any(q.get(k) for k in ('gpu','remote','command','executable','url','mpi')),'Local CPU only')
    # An explicit input always takes priority over defaults. Do not turn an unsupported method into HF.
    named=set(re.findall(r'\b(?:rhf|uhf|mp2|b3lyp|pbe0|ccsd|casscf|casci)\b',goal.lower()))
    need(len(named)<=1,'Specify one electronic method per request')
    if not q.get('method'):
        need(not re.search(r'\b(?:dft|coupled cluster|neo|td[- ]?dft|pbe|ccsd|casci|casscf)\b',goal,re.I),'Specify the electronic model explicitly')
        q['method']=next(iter(named),'rhf' if q['multiplicity']==1 else 'uhf')
    need(not named or q['method'] in named,'Requested electronic method conflicts with input')
    need(q['method'] in ('rhf','uhf','mp2','b3lyp'),'Use an explicit workflow for this method')
    need(q['multiplicity']==1 or q['method']=='uhf','Check the requested spin and reference')
    task='freq' if action=='vibrations' else 'sp'
    need(q.get('task',task)==task,'Explicit job.task conflicts with requested observable. Remove task to select automatically.')
    q['task']=task
    if 'kind' not in q:
        choices=['pyscf'] if action=='dipole' or q['method']=='b3lyp' else ['pyscf','orca','psi4']
        q['kind']=next((k for k in choices if (env.get(k) if k=='pyscf' else isinstance(env.get(k),dict))),None)
    engine=q.get('kind')
    need(engine in ('orca','psi4','pyscf'),'Specify a compatible local engine')
    if action=='vibrations':
        need(q['method']=='rhf' and len(q['atoms'])>=2,'Use a supported RHF harmonic calculation')
        if len(q['atoms'])>2:need('modeIndex' in spec,'Identify a mode index, or calculate the full spectrum first')
    if action=='orbitals':need(q['method']=='rhf','This gap reader requires closed-shell RHF')
    if action=='dipole':need(engine=='pyscf' and q['method'] in ('rhf','uhf','b3lyp'),'Use a PySCF mean-field reference for dipoles')
    if engine=='pyscf':
        need((q.get('pyscf') or {}).get('device','cpu')=='cpu','Local CPU only')
        skill=q['method']
    else:skill=engine
    return unit,[dict(id='calculation',skill=skill,input=q)]

def compile_goal(spec,env):
    need(type(spec)==dict and not set(spec)-{'goal','job','unit','modeIndex','proposal','windowEV'},'Use goal, job and optional unit, modeIndex, windowEV or proposal')
    goal,interpretation=request_part(spec.get('goal'))
    action=classify(goal)
    need(action,'Give one supported observable. Distinguish static energies, optical response and dynamical quantities.')
    q=copy.deepcopy(spec.get('job'))
    need(type(q)==dict,'Supply scientific input in job')
    if 'atoms' in q:
        need(type(q['atoms']) is list and all(type(a) is dict for a in q['atoms']),'Supply a list of atomic coordinate records')
    if 'pyscf' in q:need(type(q['pyscf']) is dict,'Supply PySCF settings as an object')
    need(not any(q.get(k) for k in ('command','remote','executable','gpu','deviceName','credentials','url','mpi','shell')),
         'Use local inputs without remote commands')
    if 'windowEV' in spec:need(action=='spectrum','An excitation interval requires the H/D NEO-TDDFT centroid route')
    if 'modeIndex' in spec:need(action=='vibrations' and type(spec['modeIndex'])==int and spec['modeIndex']>=0,'Check zero-based mode index')
    if action=='pulse':
        pulse=runpy.run_path(str(Path(__file__).with_name('isotope_pulse.py')))
        unit,steps='1',pulse['scan'](q)
    elif action=='spectrum':
        w=spec.get('windowEV')
        need(isinstance(w,list) and len(w)==2 and all(type(x) in (float,int) and math.isfinite(x) for x in w)
             and 0<=w[0]<w[1],'Specify windowEV as [low,high] in eV')
        need(q.get('kind','NEO-TDDFT')=='NEO-TDDFT' and q.get('atoms') and q.get('basis') and q.get('method')
             and not any(q.get(k) for k in ['optimize','neoOptimize','optimizeNuclearBasis']),
             'Use one fixed geometry, basis and functional for H and D')
        need(q.get('epc') in ('none','mass-epc17-2'),'Choose common epc=none or experimental mass-epc17-2 explicitly')
        need(type(q.get('roots'))==int and 2<=q['roots']<=12,'Specify 2–12 roots covering the energy interval')
        nuclei=q.get('nuclei')
        need(isinstance(nuclei,list) and 1<=len(nuclei)<=4 and all(type(n)==dict and
             set(n)<={'atom','isotope'} and type(n.get('atom'))==int and n.get('isotope','H')=='H'
             and 1<=n['atom']<=len(q['atoms']) and q['atoms'][n['atom']-1].get('el')=='H' for n in nuclei)
             and len({n['atom'] for n in nuclei})==len(nuclei),'Select unique H sites in the H reference')
        unit='eV'
        steps=[dict(id=x,skill='neo-tddft',input={**q,'kind':'NEO-TDDFT',
                    'nuclei':[{**n,'isotope':x} for n in nuclei]}) for x in ('H','D')]
    elif action=='isotopes':
        need(q.get('kind','NEO-HF')=='NEO-HF' and q.get('basis') and q.get('atoms')
             and not any(q.get(k) for k in ['optimize','neoOptimize','optimizeNuclearBasis']),
             'Use molecular NEO-HF, common basis and fixed geometry')
        need(not re.search('dft|mp2|ccsd|coupled cluster|periodic|周期|neo.fci|casci|casscf|neo.ci',goal,re.I),'Unsupported isotope model')
        nuc=q.get('nuclei')
        need(isinstance(nuc,list) and len(nuc)==1 and type(nuc[0])==dict,'Select one quantum hydrogen nucleus')
        need(set(nuc[0])<={'atom','isotope'},'Unknown nuclear input')
        site=nuc[0].get('atom')
        need(type(site)==int and 1<=site<=len(q['atoms']) and q['atoms'][site-1]['el']=='H','Choose a one-based H site')
        need(nuc[0].get('isotope','H') in ('H','D') and 'mass' not in nuc[0],'Use only a H/D pair')
        unit='Ha'
        steps=[dict(id=x,skill='neo-hf',input={**q,'kind':'NEO-HF','nuclei':[{**nuc[0],'isotope':x}]}) for x in ('H','D')]
    elif action in ('action','splitting'):
        split=action=='splitting'
        need(q.get('kind','instanton')=='instanton' and q.get('fluctuations',split) is split,
             'Check the instanton model and fluctuation setting')
        coords=q.get('coordinates')
        need(type(coords)==list and all(type(x)==dict for x in coords)
             and any(x.get('deuterate') is True for x in coords),'Mark H sites for the H/D calculation')
        if q.get('spectralCheck'):
            need(split and len(coords)==2 and sum('barrierEV' in x for x in coords)==1
                 and all(x.get('startA')==x.get('endA') for x in coords if 'barrierEV' not in x),
                 'Use one transfer and one even spectator for the spectral comparison')
        unit='eV' if split else '1'
        steps=[dict(id='calculation',skill='instanton-splitting' if split else 'instanton',
                    input={**q,'kind':'instanton','fluctuations':split})]
    elif action in ('voltage','periodic','excitation','pcet','kie','open'):
        kind,skill,unit={'voltage':('isolatedSkill','insertion-voltage','V'),
            'periodic':('periodicNEO','periodic-neo','meV'),'excitation':('NEO-TDDFT','neo-tddft','eV'),
            'kie':('PCET','pcet-anharmonic','1'),'pcet':('PCET','pcet-anharmonic','s^-1'),'open':('quantumObservation','quantum-observation','1')}[action]
        need(q.get('kind',kind)==kind,'Check the supplied model for '+action)
        if action in ('pcet','kie'):
            need(isinstance(q.get('pcet'),dict) and q['pcet'].get('protonPotential'),
                 'Provide an anharmonic PCET potential, coupling and thermal parameters')
        if action=='periodic':
            need(q.get('bands') and q.get('sites'),'Provide crystal and quantum sites')
            need('smearingHa' not in q and 'smearingHa' not in q['bands'],
                 'A band-gap isotope shift requires insulating occupations. Use periodicNEO directly for finite-width free energies.')
        if action=='open':
            need(q.get('engine')=='open' and type(q.get('model'))==dict and q['model'].get('jumps'),'Supply an open-system model with jumps and times')
            need(q.setdefault('refineTime',True) is True,'Enable refineTime to verify the evolution')
        if action=='excitation':need(q.get('basis') and q.get('atoms') and q.get('nuclei'),'Set electronic basis, coordinates and quantum sites')
        if action=='voltage':need(q.get('skill')=='voltage','Use the reviewed endpoint model')
        steps=[dict(id='calculation',skill=skill,input={**q,'kind':kind})]
    else:
        unit,steps=molecular(action,q,goal,spec,env)
    need(spec.get('unit',unit)==unit,'For this route specify '+unit)
    proposal=spec.get('proposal')
    need(proposal is None or (isinstance(proposal,str) and proposal in METHODS),'Invalid proposed action')
    facts={}
    if action in ('energy','orbitals','dipole','vibrations'):
        facts=dict(geometry='fixed-input',geometryOptimization=False,thermalCorrections=False,
                   observable=action,harmonic=action=='vibrations',opticalMeasurement=False)
    else:
        facts=dict(observable=action,realTime=action in ('pulse','open'),
                   finiteTemperatureRate=action=='pcet',experimentalMeasurement=False)
    return dict(goal=goal,interpretation=interpretation,methodFacts=facts,action=action,unit=unit,reason=METHODS[action],
                steps=steps,proposal=proposal,corrected=proposal is not None and proposal!=action)

def research_output(action,row):
    r=row['result']
    m=row['metrics']
    if action in ('action','splitting'):
        key='splittingEV' if action=='splitting' else 'actionOverHbar'
        if r.get('converged') is True and all(k+'.'+key in m for k in ('H','D')):
            obs=dict(status='matched',unit='eV' if action=='splitting' else '1',scope=METHODS[action],
                     quantity=key,values={k:m[k+'.'+key] for k in ('H','D')},warnings=r['warnings'])
            if all('spectralCheck' in r[k] for k in ('H','D')):
                obs['reference']={k:r[k]['spectralCheck'] for k in ('H','D')}
            return obs
    if action=='periodic':
        if r.get('occupationModel')=='fermi-dirac' or 'smearingHa' in row.get('input',{}):
            return dict(status='withheld',reason='Fermi-Dirac occupations do not define an insulating gap shift')
        return dict(status='matched',value=m['deltaGapMeV'],unit='meV',formula='1000 * (gap(D) - gap(H))',
                    hGapEV=m['H.gapEV'],dGapEV=m['D.gapEV'],scope=METHODS[action])
    if action=='excitation':
        states=r.get('states',[])
        if states and all(math.isfinite(s['excitationEV']) and 0<=s['residualHa']<1e-8 for s in states):
            return dict(status='matched',unit='eV',states=[{k:s[k] for k in ('root','excitationEV','oscillatorStrength','protonMetric','residualHa')} for s in states],
                        residualHa=r['residualHa'],scope=METHODS[action])
    if action=='kie' and 'kie' in m:
        return dict(status='matched',unit='1',value=m['kie'],formula='k(H)/k(D)',scope=METHODS[action])
    if action=='pcet' and all(k in m for k in ('H.ratePerSecond','D.ratePerSecond','kie')):
        return dict(status='matched',unit='s^-1',rates={k:m[k+'.ratePerSecond'] for k in ('H','D')},kieDimensionless=m['kie'],scope=METHODS[action])
    if action=='open' and r.get('converged') and r['metadata']['maxTraceError']<=1e-8:
        return dict(status='matched',unit='1',populations=r['populations'],timeFs=r['trace'][-1]['time'],
                    maxAbsDelta=r['maxAbsDelta'],diagnostics=r['metadata'],scope=METHODS[action])
    return dict(status='withheld',reason='Missing response states, numerical controls or physical quantities')

def spectral_shift(rows,window):
    low,high=window
    obs=dict(status='matched',unit='eV',windowEV=window,formula='centroid(D) - centroid(H)',
             scope=METHODS['spectrum'])
    for label in ('H','D'):
        row=rows[label]
        r=row['result']
        data=research_output('excitation',row)
        states=data.get('states',[])
        if not states or states[-1]['excitationEV']<=high or any(
                not (0<a['excitationEV']<=b['excitationEV']) for a,b in zip(states,states[1:])):
            return dict(status='withheld',reason=label+' needs resolved ordered roots beyond the upper limit. Increase roots.')
        if any(abs(x['excitationEV']-edge)<1.e-6 for edge in window for x in states):
            return dict(status='withheld',reason='A spectral line lies on the window boundary. Check interval sensitivity.')
        selected=[x for x in states if low<x['excitationEV']<high]
        f=math.fsum(x['oscillatorStrength'] for x in selected)
        if not math.isfinite(f) or f<=1.e-12 or any(x['oscillatorStrength']<0 for x in selected):
            return dict(status='withheld',reason=label+' has no resolved oscillator strength in the interval')
        centroid=math.fsum(x['excitationEV']*x['oscillatorStrength'] for x in selected)/f
        obs[label]=dict(id=row['id'],digest=row['digest'],centroidEV=centroid,oscillatorSum=f,lines=selected,
                        lastRootEV=states[-1]['excitationEV'],maxResidualHa=r['residualHa'],
                        solver=r['responseSolver'],kernel=r.get('responseKernel'),fallback=r.get('responseFallback'),
                        warnings=r.get('warnings',[]))
    obs['value']=obs['D']['centroidEV']-obs['H']['centroidEV']
    return obs


def solve(study,spec,*,max_new=0,workers=1,max_cores=None,max_memory_mb=None):
    need(type(max_new)==int and max_new>=0,'Use a nonnegative job budget')
    try:
        plan=compile_goal(spec,study.env)
    except ValueError as e:
        return dict(state='needs-input',reason=str(e),jobs=[])
    if plan['action']=='pulse':
        pulse=runpy.run_path(str(Path(__file__).with_name('isotope_pulse.py')))
        return pulse['run'](study,spec,plan,dict(max_new=max_new,workers=workers,max_cores=max_cores,max_memory_mb=max_memory_mb))
    wf=dict(goal=plan['goal'],steps=plan['steps'])
    opts=dict(max_new=max_new,workers=workers,max_cores=max_cores,max_memory_mb=max_memory_mb)
    result=study.workflow(wf,**opts)
    reply={**plan,'state':result['state'],'workflow':result['workflow'],'physicalConvergence':'unresolved'}
    if plan['action']=='spectrum':reply['windowEV']=spec['windowEV']
    if not max_new:
        reply['estimate']=result['estimate']
        return reply
    action=plan['action']
    reply['results']=result['results']
    reply['remaining']=result['remaining']
    if reply['state']=='complete':
        if action=='spectrum':
            obs=spectral_shift({k:study.get(result['results'][k]['id']) for k in ('H','D')},spec['windowEV'])
            if obs['status']=='matched':reply['measurement']=obs
            else:reply.update(state='needs-review',reason=obs['reason'])
        elif action=='isotopes':
            pair=result.get('comparison') or {}
            need(pair.get('status')=='matched-inputs','Isotope controls were not matched')
            reply['measurement']=pair
        else:
            row=study.get(result['results']['calculation']['id'])
            if action in ('periodic','excitation','pcet','kie','open','action','splitting'):
                obs=research_output(action,row)
            else:
                query={k:plan[k] for k in ('goal','action','unit')}
                if 'modeIndex' in spec:query['modeIndex']=spec['modeIndex']
                obs=eng['observable'](row,query)
            if obs['status']!='matched':reply.update(state='needs-review',reason=obs['reason'])
            else:reply['measurement']={**obs,'id':row['id'],'digest':row['digest']}
    study.note('goal-result',reply)
    return reply
