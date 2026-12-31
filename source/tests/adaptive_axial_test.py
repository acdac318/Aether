"""Signed displacement, force evidence and atomic PES checkpoints."""
import sys,os,unittest,json,math
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'final' if (here/'final/relax.py').is_file() else here.parent/'bridge'))
import adaptive,relax

@patch.dict(os.environ,AETHER_AXIAL_PROBE='auto')
class Transfer(unittest.TestCase):
    def setUp(self):
        self.p=dict(engine='pyscf',method='HF',coordinate=[0,1,2],frozen=[0,2],multiplicity=1,
                    optimizer='lbfgs',gradient=1.e-5)
        self.lane=dict(steps=1,rejected=0,trust=.06,q=.2)
        self.x=np.array([[-1.,0.,0.],[.1,.03,0.],[1.,0.,0.]])
        self.g=np.zeros((3,3))
        self.g[1,1]=.006

    def test_rotate_reverse(self):
        p,q,x,g=self.p,self.lane,self.x,self.g
        z=relax._axial_probe(x,g,q,p)
        self.assertTrue(0 < z[1,1] < x[1,1])
        np.testing.assert_array_equal(z[[0,2]],x[[0,2]])
        self.assertAlmostEqual(relax.coordinate(z,p['coordinate'])[0],q['q'],places=11)
        U=np.array([[0.,1.,0.],[.6,0.,.8],[.8,0.,-.6]])
        rev=relax._axial_probe(x@U+3,g@U,dict(q,q=-q['q']),dict(p,coordinate=[2,1,0]))
        np.testing.assert_allclose(z@U+3,rev,atol=1.e-14,rtol=0.)

    def test_guards(self):
        p,q,x,g=self.p,self.lane,self.x,self.g
        for extra in (dict(charges=[[1,2,3,4]]), dict(frozen=[0]), dict(multiplicity=2),
                      dict(engine="orca"),dict(optimizer="steepest"),dict(method="PBE0"),
                      dict(gradient=1.e-8),dict(coordinate=[0,1])):
            self.assertIsNone(relax._axial_probe(x,g,q,dict(p,**extra)))
        for changes in (dict(steps=2),dict(rejected=1),dict(q=1.2),dict(trust=.015)):
            self.assertIsNone(relax._axial_probe(x,g,dict(q,**changes),p))
        for f in (-g, g*.01, g[:,::-1].copy()*0, np.roll(g,1,axis=1)):
            self.assertIsNone(relax._axial_probe(x,f,q,p))
        with patch.dict(os.environ,AETHER_AXIAL_PROBE='off'):
            self.assertIsNone(relax._axial_probe(x,g,q,p))
        # Even a downhill apparent stationary point cannot be accepted
        # after the signed transverse curvature test fails.
        bad=dict(q=.2,overlap=.999,converged=True,energy=-10.,gradient=0.,
                 axialRestoring=False,secants=[])
        q['energy']=-9.99
        ok,_=adaptive.evaluate(q,bad,dict(p,minOverlap=.9),None)
        self.assertFalse(ok)
        self.assertEqual(q['energy'],-9.99)
        self.assertEqual(q['rejected'],1)

    def test_checkpoint(self):
        with TemporaryDirectory() as tmp:
            dst=Path(tmp)/'state.json'
            for n in (0,1,255,256,257,511,512,513):
                rec=dict(format='aether.adaptive.v1',
                         events=[dict(key=i,q=i/3,msg='試験, "β"\\x') for i in range(n)],
                         points=[-0.,math.nextafter(1.,0.)])
                adaptive.atomic(dst,rec)
                body=dst.read_text(encoding='utf8')
                self.assertEqual(json.dumps(rec,allow_nan=False,ensure_ascii=False,separators=(',',':')),body)
                self.assertEqual(json.loads(body),rec)
            last=dst.read_bytes()
            rec['events'][-1]['q']=float('nan')
            with self.assertRaises(ValueError):
                adaptive.atomic(dst,rec)
            self.assertEqual(dst.read_bytes(),last)
            with patch('os.fsync',side_effect=OSError('full')):
                with self.assertRaises(OSError):
                    adaptive.atomic(dst,dict(events=[]))
            self.assertEqual(dst.read_bytes(),last)

if __name__=='__main__':unittest.main()
