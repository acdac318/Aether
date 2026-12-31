"""Label production with the installed FFT-KRKS solver, plus group controls."""
import json
from pathlib import Path
import runpy
import unittest

import numpy as np

root = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(root/'bridge/periodic_labels.py'))


def neutral():
    return dict(atoms=[dict(el='H',x=x,y=0.,z=0.) for x in (-.42,.42)],
                basis='gth-szv',pseudo='gth-pade',mesh=[1]*3,cell=np.diag([2.6]*3).tolist(),
                xc='lda,vwn',precision=1.e-4,cores=1)


class PeriodicLabels(unittest.TestCase):
    def test_ks_stencil(self):
        job = neutral()
        r = api['ks_labels'](job)
        json.dumps(r, allow_nan=False)
        self.assertTrue(r['complete'])
        self.assertEqual(r['geometrySolves'],49)
        self.assertEqual(len(r['scf']),49)
        self.assertTrue(all(t['converged'] and t['fftMesh']==r['fftMesh'] for t in r['scf']))
        force = np.array(r['label']['forcesEVPerA'])
        np.testing.assert_allclose(force.sum(axis=0),0.,atol=1.e-6)
        np.testing.assert_allclose(force[:,1:],0.,atol=1.e-6)
        self.assertGreater(abs(force[0,0]),.01)
        s = r['label']['stressGPa']
        self.assertAlmostEqual(s[1],s[2],places=4)
        np.testing.assert_allclose(s[3:],0.,atol=1.e-4)
        # Independently difference point energies, opposite displacement on the second atom.
        a,b = neutral(),neutral()
        a['atoms'][1]['x'] += .001
        b['atoms'][1]['x'] -= .001
        pp = runpy.run_path(str(root/'bridge/periodic_probes.py'))
        plus,minus = [pp['ks_probe'](q,tolerance_Ha=1.e-10,fft_mesh=r['fftMesh']) for q in (a,b)]
        fd = -(plus['energyHa']-minus['energyHa'])/.002*pp['HA_EV']
        self.assertAlmostEqual(fd,force[1,0],places=5)
        self.assertLess(max(a['spread']['electronic'] for a in r['force']),1.e-4)
        self.assertLess(max(a['spread']['electronic'] for a in r['stress']),.1)

    def test_incomplete(self):
        q = neutral()
        q['atoms'][1]['el'] = 'Li'
        r = api['ks_labels'](dict(q,maxCycles=1),partial=True)
        self.assertFalse(r['complete'])
        self.assertNotIn('label',r)
        self.assertFalse(r['scf'][-1]['converged'])
        self.assertTrue(r['scf'][-1]['trace'])

    def test_holdout(self):
        seed = dict(energyEV=2.,nAtoms=1,surface='energyHa',forcesEVPerA=[[1,0,0]])
        rows = [dict(id=str(i),group=g,trajectory=g,label=dict(seed),composition='A')
                for i,g in enumerate(('perfect','defect','defect','strained'))]
        split = api['group_holdout'](rows,['strained'],test_groups=['defect'],shared_keys=['trajectory'])
        self.assertEqual([r['id'] for r in split['test']],['1','2'])
        predicted = {'1':dict(seed,energyEV=1.9),'2':dict(seed,energyEV=2.2,forcesEVPerA=[[1,0,1]])}
        ev = api['label_errors'](split['test'],predicted,barriers=[('1','2')])
        self.assertAlmostEqual(ev['pooled']['barrierEV']['mae'],.3)
        self.assertAlmostEqual(ev['pooled']['energyMeVPerAtom']['mae'],150.)
        self.assertAlmostEqual(ev['byGroup']['defect']['forcesEVPerA']['rmse'],np.sqrt(1/6))
        with self.assertRaisesRegex(ValueError,'surface'):
            api['label_errors'](split['test'],dict(predicted, **{'1':dict(seed,surface='freeEnergyHa')}))
        with self.assertRaisesRegex(ValueError,'IDs'):
            api['label_errors'](split['test'],{'1':seed})
        rows[1]['trajectory']='perfect'
        with self.assertRaisesRegex(ValueError,'shared'):
            api['group_holdout'](rows,['defect'],shared_keys=['trajectory'])
        with self.assertRaisesRegex(ValueError,'distinct'):
            api['group_holdout'](rows,['defect'],test_groups=['defect'])


if __name__=='__main__':
    unittest.main()
