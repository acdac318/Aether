"""Run in a CPU PySCF environment. No external engine or network."""
from pathlib import Path
import os
for name in ['MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS']:
    os.environ[name]='1'
import numpy as np
from scipy.linalg import eigh
from pyscf import gto
import runpy
import unittest

base=Path(__file__).resolve().parents[1]/'bridge'
calc=runpy.run_path(str(base/'theory.py'))['calculate']
mc=runpy.run_path(str(base/'multicomponent.py'))
spec=dict(kind='NEO-FCI',name='H2',basis='6-31g',roots=6,nuclei=[dict(atom=2,isotope='H')],
          atoms=[dict(el='H',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=.74)])


class Multicomponent(unittest.TestCase):
    def test_bounded_projection(self):
        # Residuals differ by 10%. Naive Pulay extrapolation would use
        # weights (-9,10). It should still move beyond the latest field.
        s=np.eye(2)
        history=[]
        old=np.diag([1.,0.])
        def trial(x):
            f=np.array([[0.,x],[x,1.]])
            return mc['_accelerate_nuclei']([dict(s=s)],[old],[old+x*np.diag([-1.,1.])],[f],history)
        trial(.10)
        (d,),mode=trial(.09)
        self.assertEqual(mode,'projected-diis')
        self.assertAlmostEqual(np.trace(d),1.)
        np.testing.assert_allclose(d@d,d,atol=1.e-13)
        self.assertLess(abs(d[1,0]),.09/np.sqrt(1.+4*.09**2))
        self.assertEqual(trial(.5)[1],'damped')
        self.assertFalse(history)

    def test_independent_unrestricted_product(self):
        # Independent full AO product calculation: no MO rotation and no singlet projection.
        # Compare the lowest eigenvalue to the symmetric-sector assembly.
        result=calc(dict(spec,basis='sto-3g'),True)
        a=gto.M(atom='H 0 0 0; H 0 0 .74',basis='sto-3g',verbose=0)
        b=mc['nucleus'](a,1,'H',[0])['mol']
        sa=a.intor('int1e_ovlp')
        sb=b.intor('int1e_ovlp')
        with a.with_rinv_origin(a.atom_coord(0)):
            he=a.intor('int1e_kin')-a.intor('int1e_rinv')
        with b.with_rinv_origin(a.atom_coord(0)):
            hp=b.intor('int1e_kin')/mc['MASS']['H']+b.intor('int1e_rinv')
        full=(a+b).intor('int2e',aosym='s1')
        ee=full[:2,:2,:2,:2]
        ep=full[:2,:2,2:,2:]
        product=lambda x,y,z:np.einsum('ik,jl,ab->ijaklb',x,y,z)
        h=product(he,sa,sb)+product(sa,he,sb)+product(sa,sa,hp)
        h+=np.einsum('ikjl,ab->ijaklb',ee,sb)
        h-=np.einsum('ikab,jl->ijaklb',ep,sa)+np.einsum('jlab,ik->ijaklb',ep,sa)
        oracle=eigh(h.reshape(92,92),product(sa,sa,sb).reshape(92,92),eigvals_only=True,subset_by_index=[0,0])
        self.assertAlmostEqual(result['energyHa'],oracle[0],places=9)
        print('independent product vs singlet difference / Ha',abs(result['energyHa']-oracle[0]))

    def test_isotopes(self):
        h=calc(spec.copy(),True)
        d=calc(dict(spec,nuclei=[dict(atom=2,isotope='D')]),True)
        for r in [h,d]:
            self.assertLess(r['residualHa'],1e-9)
            self.assertLess(r['correlationHa'],0)
            self.assertAlmostEqual(r['nuclei'][0]['normalization'],1,places=9)
            self.assertEqual(len(r['nuclei'][0]['profile']['densityBohr3']),3)
            self.assertLess(r['reference']['trace'][-1]['nuclearResidual'],1e-7)
            self.assertAlmostEqual(sum(r['reference']['components'].values()),r['reference']['energyHa'],places=10)
            self.assertTrue(all(x['oscillatorStrength']>=0 for x in r['states']))
        self.assertLess(d['nuclei'][0]['rmsA'],h['nuclei'][0]['rmsA'])
        self.assertLess(d['energyHa'],h['energyHa'])
        shift=[dict(a,z=a['z']+1.4) for a in spec['atoms']]
        translated=calc(dict(spec,atoms=shift),True)
        self.assertAlmostEqual(h['energyHa'],translated['energyHa'],places=9)
        self.assertAlmostEqual(sum(x['oscillatorStrength'] for x in h['states']),
                               sum(x['oscillatorStrength'] for x in translated['states']),places=7)

    def test_multiple(self):
        m=dict(kind='NEO-HF',basis='sto-3g',nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='H')],
               atoms=[dict(el='O',x=0,y=0,z=0),dict(el='H',x=0,y=.757,z=.586),dict(el='H',x=0,y=-.757,z=.586)])
        r=calc(m,True)
        self.assertGreater(r['components']['quantumRepulsionHa'],0)
        self.assertAlmostEqual(r['nuclei'][0]['rmsA'],r['nuclei'][1]['rmsA'],places=8)
        damped=calc(dict(m,nuclearMixer='damped'),True)
        self.assertLess(abs(damped['energyHa']-r['energyHa']),1.e-10)
        for a,b in zip(damped['nuclei'],r['nuclei']):
            self.assertLess(abs(a['rmsA']-b['rmsA']),1.e-7)
        self.assertTrue(any(t.get('nuclearUpdate')=='projected-diis' for t in r['trace']))
        # The singlet solver supports two distinguishable sites.
        ci=calc(dict(m,kind='NEO-FCI'),True)
        self.assertEqual(len(ci['nuclei']),2)
        self.assertLess(ci['energyHa'],r['energyHa'])
        self.assertLess(ci['groundResidualHa'],1.e-8)
        for invalid in [dict(m,kind='NEO-FCI',nuclei=m['nuclei']+[dict(atom=4,isotope='H')],
                             atoms=m['atoms']+[dict(el='H',x=2,y=0,z=0)],charge=1),
                        dict(m,nuclearMixer='unsafe'),dict(m,nuclei=[dict(atom=1,isotope='H')]),
                        dict(m,nuclei=m['nuclei']*2),dict(m,method='pbe0'),dict(spec,virtual=1)]:
            with self.assertRaises(ValueError):calc(invalid,True)

    def test_direct_recovery(self):
        from pyscf import scf,tdscf
        from unittest.mock import patch
        m=gto.M(atom='H 0 0 0; H 0 0 .74',basis='6-31g',verbose=0)
        mf=scf.RHF(m).run()
        api=runpy.run_path(str(base/'excited_path.py'))
        normal=api['calculate'](m,mf,dict(roots=3))
        td=tdscf.TDA(mf)
        kernel=td.kernel
        def stalled():
            kernel()
            td.converged[:]=False
        td.kernel=stalled
        with patch.object(tdscf,'TDA',return_value=td):
            recovered=api['calculate'](m,mf,dict(roots=3))
        for a,b in zip(normal['states'],recovered['states']):
            self.assertEqual(b['solver'],'Direct Hermitian recovery')
            self.assertLess(b['residualHa'],1e-9)
            self.assertAlmostEqual(a['excitationEV'],b['excitationEV'],places=6)
            self.assertAlmostEqual(a['oscillatorStrength'],b['oscillatorStrength'],places=6)

    def test_tda(self):
        m=dict(kind='TDA',atoms=spec['atoms'],basis='6-31g',roots=3,root=1,steps=20,track=True)
        r=calc(m,True)
        self.assertTrue(r['converged'])
        self.assertAlmostEqual(r['verticalEmissionEV'],9.02667,places=3)
        self.assertLess(r['trajectory'][-1]['gradientMax'],3e-5)
        self.assertTrue(all(b['energyHa']<=a['energyHa'] for a,b in zip(r['trajectory'],r['trajectory'][1:])))
        truncated=calc(dict(m,steps=1),True)
        self.assertNotIn('verticalEmissionEV',truncated)
        self.assertFalse(truncated['converged'])
        with self.assertRaises(ValueError):calc(dict(m,root=4),True)


if __name__=='__main__':unittest.main()
