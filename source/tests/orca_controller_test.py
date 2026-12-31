"""Synthetic failover exercises. No network, external processes or ORCA files."""
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bridge'))
import orca_controller as c


def limits():
    return dict(jobs=2, cpus=32, perJobCpus=16, memoryMiB=8192,
                storageBytes=32*1024**3, generations={'scan':6})


def job(name, **changes):
    spec = dict(id=name, generation='scan', inputKey=c.input_key(name.encode(), 'a'*64),
                requires=['stability','geometry','target','seed'], depends={},
                cpus=16, minutes=10, memoryMiB=4096, reserveBytes=1024**3)
    return dict(spec, **changes)


class Site:
    def __init__(self):
        self.queue = {}
        self.reviews = {}
        self.results = {}
        self.offline = self.lose_ack = self.hide = self.bad_input = False
        self.room = dict(freeCpus=32,freeMemoryMiB=8192,freeBytes=32*1024**3,usedBytes=0)
        self.api = c.Slurm(site='simulator', command=self.command, capacity=lambda:self.room,
                           staged=lambda k: 'changed' if self.bad_input else k, collect=self.collect)

    def command(self, argv):
        if self.offline:
            raise ConnectionError('test disconnect')
        if argv[0]=='sbatch':
            if 'aether-orca-review.sh' in argv:
                token, jid = argv[-2:]
                assert self.queue[token][0]==jid and '--dependency=afterany:'+jid in argv
                assert token not in self.reviews
                self.reviews[token] = jid
                return str(len(self.reviews)+900)
            token, key = argv[-2:]
            assert argv[-3]=='aether-orca-worker.sh' and token not in self.queue
            jid = str(100+len(self.queue))
            self.queue[token] = [jid, 'RUNNING', key]
            if self.lose_ack:
                self.lose_ack = False
                raise TimeoutError('scheduler accepted then connection lost')
            return jid+';mock'
        assert argv[0] in ('squeue','sacct')
        if self.hide:
            return ''
        for token,(jid,state,_) in self.queue.items():
            if ('--name='+token in argv or jid in argv) and (argv[0]=='squeue')==(state=='RUNNING'):
                return '|'.join((jid,token,state))
        return ''

    def complete(self, index=0, state='COMPLETED', **flags):
        token = list(self.queue)[index]
        jid, _, key = self.queue[token]
        self.queue[token][1] = state
        data = ('test result '+jid).encode()
        status = dict.fromkeys(('normal','scf','stability','geometry','target','seed','parserVerified'),True)
        status.update(flags)
        record = dict(jobId=jid,inputKey=key,sha256=c.digest(data),result=status,
                      metrics=dict(wallSeconds=42,cpuSeconds=194,peakMiB=238))
        self.results[jid] = record,data

    def collect(self, token, jid):
        assert self.queue[token][0]==jid
        return self.results[jid]


class Reliability(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.site = Site()
        self.path = Path(self.tmp.name)/'project.db'
        self.plan = [job('first'),job('second'),
                     job('both',depends={'first':'verified','second':'verified'}),
                     job('newseed',depends={'first':'unstable'})]
        self.restart()
        self.permit = dict(project=self.ctrl.project, planSHA256=self.ctrl.sha, site='simulator',
                           noAdditionalCost=True, maxCost=0, afterany=True)

    def restart(self):
        self.ctrl = c.Controller(self.path,self.plan,limits())

    def step(self):
        return self.ctrl.advance(self.site.api,self.permit)['jobs']

    def test_client_shutdown_restart_two_simultaneous_completions(self):
        self.step()
        before = self.ctrl.path.read_bytes()
        report = c.snapshot(self.ctrl.path, self.ctrl.sha)
        self.assertIn('ACCEPTED',c.table(report))
        self.assertEqual(report['reserved']['jobs'],2)
        self.assertEqual(before,self.ctrl.path.read_bytes())
        with self.assertRaises(ValueError):
            c.snapshot(self.ctrl.path,'f'*64)
        self.assertEqual(len(self.site.reviews),2)
        self.restart()
        self.assertEqual(self.step()['first']['state'],'RUNNING')
        self.assertEqual(len(self.site.queue),2)
        del self.ctrl
        self.site.complete(0)
        self.site.complete(1)
        self.restart()
        self.assertEqual(self.step()['both']['state'],'ACCEPTED')
        self.assertEqual(len(self.site.queue),3)
        self.site.complete(2)
        self.assertEqual(self.step()['both']['state'],'verified')
        self.restart()
        self.step()
        for k in ('first','second','both'):
            log = [e for e in self.ctrl.monitor()['history'] if e['id']==k]
            self.assertEqual(sum(e['state']=='SUBMIT_UNKNOWN' for e in log),1)
            self.assertEqual(log[-1]['metrics']['wallSeconds'],42)

    def test_ssh_cut_and_lost_acceptance(self):
        self.site.lose_ack=True
        with self.assertRaises(TimeoutError):
            self.step()
        self.restart()
        self.assertEqual(self.ctrl.monitor()['jobs']['first']['state'],'SUBMIT_UNKNOWN')
        self.site.offline=True
        with self.assertRaises(ConnectionError):
            self.step()
        self.site.offline=False
        self.site.hide=True
        self.assertEqual(self.step()['first']['state'],'SUBMIT_UNKNOWN')
        self.site.hide=False
        self.assertEqual(self.step()['first']['jobId'],'100')
        self.assertEqual(len(self.site.queue),2)
        self.assertEqual(len(self.site.reviews),2)
        self.site.complete()
        self.assertEqual(self.step()['first']['state'],'verified')

    def test_storage_cpu_and_ram_preflight(self):
        self.site.room.update(freeBytes=1)
        self.step()
        self.site.room.update(freeBytes=64*1024**3,usedBytes=32*1024**3)
        self.step()
        self.site.room.update(usedBytes=0,freeMemoryMiB=4095)
        self.step()
        self.site.room.update(freeMemoryMiB=8192,freeCpus=15)
        self.step()
        self.assertFalse(self.site.queue)
        self.site.room.update(freeCpus=32,usedBytes=31*1024**3)
        self.step()
        self.assertEqual(len(self.site.queue),1)
        self.site.room.update(usedBytes=0)
        self.step()
        self.assertEqual(len(self.site.queue),2)

    def test_unstable_scf_and_alternative_branch(self):
        self.step()
        self.site.complete(0,stability=False)
        self.site.complete(1,scf=False)
        current=self.step()
        self.assertEqual(current['first']['state'],'unstable')
        self.assertEqual(current['second']['state'],'scf-unconverged')
        self.assertEqual(current['both']['state'],'waiting')
        self.assertEqual(current['newseed']['state'],'ACCEPTED')
        self.site.complete(2,target=False)
        self.assertEqual(self.step()['newseed']['state'],'state-mismatch')

    def test_timeout_and_oom(self):
        self.step()
        self.site.complete(0,'TIMEOUT')
        self.site.complete(1,'OUT_OF_MEMORY')
        rows=self.step()
        self.assertEqual(rows['first']['state'],'TIMEOUT')
        self.assertEqual(rows['second']['state'],'OUT_OF_MEMORY')
        self.assertEqual(len(self.site.queue),2)

    def test_orca_error_and_geometry_limit(self):
        self.step()
        self.site.complete(0,normal=False)
        self.site.complete(1,normal=True,geometry=False,iterations=36)
        rows=self.step()
        self.assertEqual(rows['first']['state'],'engine-failed')
        self.assertEqual(rows['second']['state'],'optimization-unconverged')
        self.assertEqual(len(self.site.queue),2)
        self.assertEqual(c.classify(job('x'),dict(normal=True,scf=True)),'review')

    def test_ownership_permit_and_plan_immutability(self):
        owner=sqlite3.connect(str(self.path)+'.owner')
        try:
            owner.execute('BEGIN IMMEDIATE')
            with self.assertRaises(sqlite3.OperationalError):
                self.step()
        finally:
            owner.close()
        for change in (dict(site='different'),dict(noAdditionalCost=False),dict(maxCost=1),
                       dict(project='duplicate'),dict(planSHA256='invalid'),dict(afterany=False)):
            with self.assertRaises(ValueError):
                self.ctrl.advance(self.site.api,dict(self.permit,**change))
        with self.assertRaises(ValueError):
            c.Controller(self.path,[job('other')],limits())
        self.assertFalse(self.site.queue)

    def test_input_output_and_parent_integrity(self):
        self.site.bad_input=True
        with self.assertRaises(ValueError):
            self.step()
        self.assertFalse(self.site.queue)
        self.site.bad_input=False
        self.step()
        self.site.complete(0)
        record,data=self.site.results['100']
        self.site.results['100']=record,b'corrupt'
        with self.assertRaises(ValueError):
            self.step()
        self.site.results['100']=record,data
        self.step()
        self.site.results['100']=record,b'changed after admission'
        self.site.complete(1)
        with self.assertRaises(ValueError):
            self.step()
        self.assertEqual(len(self.site.queue),2)

    def test_manifest_and_finite_plan_validation(self):
        one=c.input_key(b'example','b'*64,{'seed.gbw':'5'*64})
        two=c.input_key(b'example','b'*64,{'seed.gbw':'6'*64})
        self.assertNotEqual(one,two)
        for plan in ([job('x'),job('y',inputKey=job('x')['inputKey'])],
                     [job('x',cpus=17)], [job('x',script='not allowed')],
                     [job('x',depends={'y':'verified'})],
                     [job('x'+str(n)) for n in range(7)]):
            with self.assertRaises(ValueError):
                c.validate(plan,limits())

    def test_orca_review_gates(self):
        review = dict(inputMatched=True, terminated=True, scf=True, stability='stable',
                      requestedRoots=3, optimized=True, verified=True, readSeed=True, rejected=[])
        task = job('r')
        self.assertEqual(c.classify(task,c.from_review(review)), 'review')
        def result(**diff):
            r=c.from_review(dict(review,**diff),seed_digest_matches=True,state_matches=True)
            return c.classify(task,r)
        self.assertEqual(result(),'verified')
        self.assertEqual(result(optLimit=True,verified=False),'optimization-unconverged')
        self.assertEqual(result(rejected=['basis-count'],verified=False),'review')
        self.assertEqual(result(rejected=['stability-scope'],verified=False),'review')
        self.assertEqual(result(stability='unstable',verified=False),'unstable')
        with self.assertRaises(ValueError):
            result(inputMatched=False)


class Allocation(unittest.TestCase):
    def test_capped_local_predictions(self):
        features=dict(site='mock',task='gradient',method='RHF',basis='STO-3G',grid='fine',
                      openShell=False,solvent='none',seeded=True,atoms=8,electrons=30,
                      basisFunctions=44,scfIterations=12)
        history=[]
        for cores,wall,wait in [(4,620,20),(8,330,10),(16,241,15)]:
            for d in (-2,0,2):
                history.append(dict(features=features,cpus=cores,wallSeconds=wall+d,waitSeconds=wait,
                                    cpuSeconds=wall*cores*.7,peakMiB=1333,storageBytes=8192,
                                    outcome='verified'))
        history.append(dict(history[-1],features=dict(features,solvent='water'),wallSeconds=2))
        cap=dict(limits(),cpus=16)
        predict=lambda **kw:c.recommend(features,history,[4,8,16],cap,count=4,**kw)
        result=predict()
        self.assertEqual((result['individualCpus'],result['waveCpus']),(16,8))
        self.assertEqual([r['samples'] for r in result['forecasts']],[3,3,3])
        self.assertEqual(predict(samples=4)['mode'],'calibration')
        self.assertEqual(predict(free_bytes=512)['mode'],'no-capacity')
        self.assertLess(result['forecasts'][-1]['efficiencyVsSmallest'],1)
        self.assertEqual(result['forecasts'][0]['cpuSeconds'],620*4*.7)
        variants = [job('v'+str(cpu),cpus=cpu,minutes=12) for cpu in (4,8,16)]
        chosen = c.choose_variant(variants,features,history,cap,count=4)
        self.assertEqual(chosen['selection'],variants[1])
        self.assertEqual(c.choose_variant(variants,features,history,cap,count=4,
                                         objective='individual')['selection'],variants[2])
        self.assertIsNone(c.choose_variant(variants,features,[],cap)['selection'])
        self.assertIsNone(c.choose_variant(variants,features,history,cap,free_bytes=1)['selection'])


if __name__=='__main__':
    unittest.main()
