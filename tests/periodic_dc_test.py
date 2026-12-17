"""Periodic density partitioning and translation checks. --large runs explicit 128-site models."""
import json
import math
import runpy
import sys
import unittest
from itertools import product
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
frag=runpy.run_path(str(root/'bridge/fragment_solver.py'))
run=neo['calculate']


def hydrogen(repeat,distorted=False):
    a=2.25
    atoms=[]
    for i,j,k in product(*(range(n) for n in repeat)):
        shift=8*i+j
        for z in (.75,1.5):
            atoms.append(dict(el='H', x=.8+i*a+(.015*math.sin(shift) if distorted else 0.),
                              y=1+j*a+(.01*math.cos(shift) if distorted else 0.),z=z+k*a))
    return dict(kind='periodicNEO',sites=list(range(1,len(atoms)+1)),cores=1,
                memoryMB=2048,toleranceHa=1e-8,maxSeconds=280,
                bands=dict(atoms=atoms,cell=(np.diag(repeat)*a).tolist(),mesh=[1,1,1],
                           basis='gth-szv',precision=1e-4))


def large():
    cube=hydrogen([4,4,4])
    layer=dict(hydrogen([8,8,1],True),aoMode='separable',experimentalFFT=True,fftMesh=[137,137,19])
    jobs={
        'explicit128':dict(cube,aoMode='separable',experimentalFFT=True,fftMesh=[69]*3),
        'folded2':dict(cube,translationRepeat=[4,4,4]),
        'dc128':dict(layer,electronicSolver='dc',fragmentSize=8,fragmentBuffer=2),
        'dense128':dict(layer,electronicSolver='full')}
    results={}
    for name,job in jobs.items():
        r=run(job)
        states=[r[k] for k in ('clamped','H','D')]
        assert all(len(q['sites'])==128 for q in states[1:])
        assert all(abs(q['electrons']-128)<.002 for q in states)
        assert all(q['nuclearResidualHa']<1e-8 for q in states[1:])
        results[name]=r
        print(json.dumps(dict(name=name,elapsed=r['elapsedSeconds'],overlap=r['gridOverlapError'],
               maxNuclearResidualHa=max(q['nuclearResidualHa'] for q in states),
               iterations=[len(q['trace']) for q in states],
               energiesHa=[q['energyHa'] for q in states],gapsEV=[q['gapEV'] for q in states],
               shiftMeV=r['deltaGapMeV'],acceleration=r['acceleration']),allow_nan=False),flush=True)
    stats=results['dc128']['acceleration']['solverStats']
    assert stats['accepted']>0 and stats['finalChecks']==3
    for key in ('clamped','H','D'):
        a,b=results['dc128'][key],results['dense128'][key]
        assert abs(a['energyHa']-b['energyHa'])<1e-8
        assert abs(a['gapEV']-b['gapEV'])<1e-7
    # Different grids. Report the discrepancy without asserting equivalence.
    print('Cube shift difference in meV:',results['explicit128']['deltaGapMeV']-results['folded2']['deltaGapMeV'])

class TestPeriodicDC(unittest.TestCase):
    def test_patch_density(self):
        # The insulating sectors are invariant but each core is rotated.
        # Check complex phases and couplings across the periodic boundary.
        u=np.array([[1.,1j],[1j,1.]])/np.sqrt(2)
        h=np.kron(np.eye(6),np.diag([-2.,2.]))
        h+=np.kron(np.roll(np.eye(6),1,axis=0)+np.roll(np.eye(6),-1,axis=0),np.diag([.2,.1]))
        q=np.kron(np.eye(6),u)
        h=q@h@q.conj().T
        w,c,s=frag['solve'](h,6,core_size=2,buffer=4,mode='dc')
        self.assertTrue(s['accepted'],s)
        self.assertEqual(s['guard'],'dc-inertia')
        ref,v=np.linalg.eigh(h)
        np.testing.assert_allclose(w,ref[:6],atol=1e-12)
        np.testing.assert_allclose(c@c.conj().T,v[:,:6]@v[:,:6].conj().T,atol=1e-12)

    def test_dc_recovery(self):
        # The isolated cores miss a low bonding state if the external
        # coupling is dropped. An exact projector must still pass inertia.
        h=np.diag([-2.,1.,-2.,1.,-2.,1.])
        h[1,3]=h[3,1]=4.
        w,c,s=frag['solve'](h,3,core_size=2,buffer=0,mode='dc')
        self.assertFalse(s['accepted'])
        self.assertEqual(s['reason'],'dc-occupancy')
        np.testing.assert_allclose(w,[-3.,-2.,-2.])
        rng=np.random.default_rng(873)
        a=rng.normal(size=(12,12))
        h=a+a.T
        w,c,s=frag['solve'](h,4,core_size=3,buffer=2,mode='dc')
        self.assertFalse(s['accepted'])
        np.testing.assert_allclose(w,np.linalg.eigvalsh(h)[:4])

    def test_asymmetric_inputs(self):
        for bad in ('shift','element','assignment'):
            j=dict(hydrogen([3,1,1]),translationRepeat=[3,1,1])
            if bad=='shift':j['bands']['atoms'][3]['x']+=1e-3
            if bad=='element':
                j['sites']=[1,3,5]
                j['bands']['atoms'][3]['el']='He'
            if bad=='assignment':j['sites']=[1,3,6]
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                neo['_translation_cell'](*neo['validate'](j))
        for kw in [dict(translationRepeat=[2,2,2]),dict(experimentalFFT=True),
                   dict(aoMode='separable',gradient=True),
                   dict(translationRepeat=[3,1,1],epc='epc17-2')]:
            with self.assertRaises(ValueError):
                neo['validate'](dict(hydrogen([3,1,1]),**kw))

    def test_commensurate_supercell(self):
        j=hydrogen([3,1,1])
        j['bands']['precision']=1e-8
        j['toleranceHa']=1e-10
        folded=run(dict(j,translationRepeat=[3,1,1]))
        self.assertEqual(folded['translationReduction']['independentNuclei'],2)
        self.assertEqual(len(folded['H']['sites']),6)
        self.assertEqual(len(folded['H']['points'][0]['energiesEV']),6)
        g=np.array(folded['fftMesh'])*[3,1,1]
        direct=run(dict(j,aoMode='separable',fftMesh=g.tolist(),electronicSolver='dc',
                        fragmentSize=2,fragmentBuffer=2))
        self.assertEqual(direct['acceleration']['solverStats']['finalChecks'],3)
        self.assertGreater(direct['acceleration']['solverStats']['accepted'],0)
        for key in ('clamped','H','D'):
            self.assertLess(abs(folded[key]['energyHa']-direct[key]['energyHa']),1e-6)
            self.assertLess(abs(folded[key]['gapEV']-direct[key]['gapEV']),1e-5)
        self.assertLess(abs(folded['deltaGapMeV']-direct['deltaGapMeV']),1e-4)

    def test_basis_evaluation(self):
        from pyscf.pbc import gto
        lattice=np.array([[2.,2.,0.],[-2.,2.,0.],[0.,0.,2.25]])
        cell=gto.Cell(atom=[('H',[.8,1.,z]) for z in (.75,1.5)],a=lattice,unit='Angstrom',
                      precision=1e-9,basis='gth-szv',pseudo='gth-pade',verbose=0)
        cell.build()
        grid=(15,17,19)
        direct=cell.pbc_eval_gto('GTOval',cell.get_uniform_grids(grid))
        target=neo['_separable_gamma'](cell,grid,lambda:None)
        np.testing.assert_allclose(target,direct,atol=2e-9,rtol=0.)


if __name__=='__main__':
    if '--large' in sys.argv:large()
    else:unittest.main()

