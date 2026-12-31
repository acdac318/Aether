"""Run local development faults, never contact a scheduler or quantum provider."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import errno
import importlib.util
import json
import os
import runpy
import sys
import tempfile
import time
import unittest

here=Path(__file__).resolve().parent
bridge=here.parent/'bridge'
g=runpy.run_path(str(bridge/'study_checks.py'))
api=runpy.run_path(str(bridge/'study_api.py'))
Study=api['Study']
control=api['module']('scf_control')
eng=api['module']('local_engines')
ev=api['module']('research_evidence')
goals=api['module']('research_goals')


def attempt(variant):
    """Each fixture checks a specific response, not arbitrary exceptions."""
    rows=[]
    def case(i,label,task,mode='fault-injection'):
        start,cpu=time.perf_counter(),time.process_time()
        ok=task()
        rows.append(dict(id=i,variant=variant,label=label,mode=mode,
                         seconds=time.perf_counter()-start,controllerCpuSeconds=time.process_time()-cpu,
                         observed=bool(ok)))
        if not ok:
            raise AssertionError(label)
    def fails(fn,word):
        try:fn()
        except (ValueError,KeyError) as e:return word in str(e).lower()
        return False
    def skip(i,label):
        rows.append(dict(id=i,label=label,variant=variant,mode='unassessed',observed=None))

    q=dict(kind='pyscf',method='rhf',basis='sto-3g',multiplicity=1,charge=0,
           atoms=[dict(el='H',x=0,y=0,z=z) for z in (0,.74+.01*variant)])
    for i,label,change,word in (
        (1,'multiplicity',dict(multiplicity=2),'multiplicity'),
        (2,'charge',dict(charge=1),'electron'),
        (3,'basis',dict(basis='missing'),'basis'),
        (4,'incompatible ECP',dict(pyscf={'ecp':'def2'}),'ecp'),
        (5,'clash',dict(atoms=q['atoms'][:1]*2),'coordinates')):
        case(i,label,lambda:fails(lambda:g['preflight'](dict(q,**change)),word),'static')
    for i,outcome,scale,angle in ((6,'diverging',1.5,0),(7,'oscillating',.93,-.9),(8,'stalled',.99,.1)):
        series=[(.4+.01*variant)*scale**k for k in range(6)]
        case(i,outcome,lambda:control['trend'](series,angle,.1,1e-8)[0]==outcome,'observe-only')
    result=dict(energyHa=-1.,converged=True)
    def warn(**change):
        r=dict(result,**change)
        return not g['rejection'](q,r) and g['observe'](q,r)
    case(9,'branch change',lambda:'branch-change-review' in warn(
        execution={'aether':dict(warnings=['branch-change'])}),'observe-only')
    case(10,'spin mismatch',lambda:'spin-expectation-review' in warn(spinSquare=.25+variant),'observe-only')
    def swap():
        st=[dict(id=i,converged=True,energyKJMol=e,spin=[0.],charge=[0.]) for i,e in [('a',0.),('b',1.)]]
        o=.98-variant*.01
        steps=[dict(coordinate=0.,states=st),dict(coordinate=1.,states=st,overlaps=[[0.,o],[o,0.]])]
        return ev['families'](dict(steps=steps),dict(energyKJMol=.001))['steps'][1]['lowestBranchChanged']
    if importlib.util.find_spec('scipy'):
        case(11,'orbital-family permutation',swap,'two-state assignment')
    else:
        skip(11,'no scipy')
    case(12,'linear dependence',lambda:g['classify']('AO linear dependence')=='numerical','classification only')
    case(13,'memory cap',lambda:fails(lambda:api['_fits'](q,dict(maxCores=1,maxMemoryMB=256)),'budget'))
    case(14,'full scratch',lambda:g['classify'](OSError(errno.ENOSPC,'scratch'))=='budget','classification only')
    with patch.dict(os.environ,AETHER_ORCA_BIN='',AETHER_PSI4=''):
        case(15,'missing external binary',lambda:fails(lambda:eng['binary'](('orca','psi4')[variant]),'trusted'))
    case(16,'incomplete output',lambda:g['rejection'](q,{'energyHa':-1.}))
    case(17,'empty JSON',lambda:g['rejection'](q,{}))
    case(18,'truncated ORCA output',lambda:fails(lambda:eng['parse_orca']('SCF CONVERGED AFTER',q),'incomplete'))
    case(19,'expired deadline',lambda:g['classify'](TimeoutError())=='budget','classification only')
    case(20,'worker exit',lambda:g['classify']('Worker exited 3')=='retryable','classification only')
    with tempfile.TemporaryDirectory() as folder:
        s=Study('guard-matrix',folder)
        case(21,'duplicate planning',lambda:len(set(s.plan([q,q]).ids))==1,'SQLite')
        k=s.plan([q]).ids[0]
        d=s._claim(k)
        case(22,'attempted duplicate claim',lambda:Study('guard-matrix',folder)._claim(k) is None,'SQLite')
        s._unclaim(d,0.)
        def stale():
            with s.db() as c:c.execute("UPDATE jobs SET hash='stale' WHERE id=?",(k,))
            return fails(lambda:s.get(k),'record changed')
        case(23,'stale cache key',stale,'temporary corrupted ledger')
        different=Study('changed',folder)
        different.budget(dict(wallSeconds=120))
        case(24,'altered live budget',lambda:fails(lambda:different.budget(dict(wallSeconds=130)),'fixed'),'SQLite')
        rec=dict(status='complete',result=result,metrics=dict(energyHa=-1.),input=q,method='pyscf')
        def withheld(goal='RHF total energy',record=rec,**kwargs):
            return eng['observable'](record,dict(goal=goal,**kwargs))['status']=='withheld'
        case(25,'unit mismatch',lambda:withheld(unit='nm'))
        case(26,'unconverged source',lambda:withheld(record=dict(rec,status='excluded')))
        case(27,'coarse k sampling',lambda:g['observe'](dict(kind='periodicNEO',bands=dict(mesh=[1,1,1])),{}),
             'observe-only')
        wave=dict(kind='quantumObservation',engine='wave')
        case(28,'unverified time step',lambda:g['observe'](wave,dict(converged=None)),'observe-only')
        case(29,'boundary population (reflection risk)',lambda:'wave-domain-review' in g['observe'](
            wave,dict(metadata=dict(maxEdgePopulation=.03+.02*variant))),'observe-only')
        case(30,'probability loss',lambda:'balance' in g['rejection'](wave,dict(observationEngine='wave',
            products=dict(p=.4),survival=.7,metadata=dict(maxBalanceError=.0),balanceError=0.)))
        case(31,'negative eigenvalue',lambda:'positivity' in g['rejection'](dict(wave,engine='open'),
            dict(observationEngine='open',metadata=dict(minEigenvalue=-.2,maxTraceError=0.,maxHermiticityError=0.))))
        obs = api['module']('observation_quantum')
        if importlib.util.find_spec('numpy'):
            request=dict(qubits=1,cost=dict(shotsPerCircuit=100),rows=[{}])
            case(32,'short readout vs requested shots',lambda:fails(
                lambda:obs['_measure'](request,[{'0':95+variant}]),'missing or excess shots'))
        else:
            skip(32,'no numpy')
        def queued():
            key='a'*64
            tag='aether-observe-'+key[:32]
            pending=Path(folder)/(key+'.attempt')
            pending.write_text(json.dumps(dict(tag=tag,backend='mock',instanceHash=obs['_digest']('local'),
                maxSeconds=10,isa=[])),encoding='utf8')
            job=SimpleNamespace(job_id=lambda:'test', tags=[tag],backend=lambda:SimpleNamespace(name='mock'),
                                status=lambda:('QUEUED','RUNNING')[variant])
            provider=SimpleNamespace(active_instance=lambda:'local',jobs=lambda **kw:[job])
            collect=obs['_remote']
            with patch.dict(collect.__globals__,_service=lambda:(provider,'local')), \
                    patch.dict(sys.modules,qiskit=SimpleNamespace(transpile=None)):
                report=collect(dict(backend='mock'),dict(mode='collect',fingerprint=key),
                               dict(cost={},rows=[]),[],folder,None,None,None)
            return report['status']==job.status() and report['jobId']=='test'
        case(33,'QPU queue without collecting a result',queued,'fake provider and SDK')
        def lost():
            calls=[]
            def mock(command):
                calls.append(command[0])
                return ''
            slurm=api['module']('orca_controller')['Slurm'](site='mock',command=mock,
                        capacity=None,staged=None,collect=None)
            return slurm.query('test','100' if variant else None) is None and calls==['squeue','sacct']
        case(34,'unknown Slurm job',lost,'offline empty queue and accounting')
        def reconnect():
            current=Study('interrupted',folder)
            ident=current.plan([q]).ids[0]
            with patch.dict(Study._run_claim.__globals__,_worker=lambda *_:(_ for _ in ()).throw(BrokenPipeError())):
                initial=current.resume([ident]).records[0]
            if initial.get('failureClass')!='retryable':return False
            with patch.dict(Study._run_claim.__globals__,_worker=lambda *_:result):
                recovered=Study('interrupted',folder).retry(ident)
            return recovered['status']=='complete' and recovered['retryOf']==ident
        case(35,'disconnect and reconnect',reconnect,'mock worker / real SQLite retry')
        case(36,'wrong proposed action',lambda:goals['compile_goal'](
            dict(goal='RHF total energy',job=q,proposal='orbitals'),dict(pyscf=True))['corrected'])
        case(37,'asserted measurement from simulation',lambda:withheld(goal='experimental isotope shift'))
        case(38,'different observable',lambda:withheld(action='orbitals'))
        def resume():
            first=Study('context',folder)
            first.note('checkpoint','check convergence')
            ids=first.plan([q]).ids
            fresh=Study('context',folder)
            return fresh.events()[-1]['text']=='check convergence' and fresh.get(ids[0])['status']=='pending'
        case(39,'lost context',resume,'SQLite reopen')
        def concurrent():
            ledger=Study('concurrent',folder)
            point=ledger.plan([q]).ids[0]
            clients=[Study('concurrent',folder) for _ in range(2)]
            with ThreadPoolExecutor(max_workers=2) as pool:
                return sum(x is not None for x in pool.map(lambda s:s._claim(point),clients))==1
        case(40,'concurrent claims',concurrent,'SQLite race')
    return rows


class StudyFaultMatrix(unittest.TestCase):
    def test_local_matrix(self):
        for variant in (0,1):
            rows=attempt(variant)
            self.assertEqual([x['id'] for x in rows],list(range(1,41)))
            self.assertFalse(any(x['observed'] is False for x in rows))


if __name__=='__main__':
    if sys.argv[1:]==['--measure']:
        print(json.dumps(attempt(0)+attempt(1),indent=2))
    else:
        unittest.main()
