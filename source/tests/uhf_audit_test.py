"""Run locally with python -I -B audit_test.py."""
from pathlib import Path
import sys,unittest,copy
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bridge"))
from uhf_audit import audit_uhf,np,_input,_response,_evaluate,_rotate
from pyscf import gto,scf


def geometry(name,basis):
    if name=="nh2":
        atoms=[("N",(0.,0.,0.)),("H",(-.79,0.,.62)),("H",(.845,0.,.607))]
    else:
        atoms=[("N",(0.,0.,0.)),("O",(-1.10,0.,.47)),("O",(1.10,0.,.47))]
    return gto.M(atom=atoms,basis=basis,spin=1,verbose=0,max_memory=614)


def initial(m):
    mf=scf.UHF(m)
    mf.max_cycle=120
    mf.chkfile=None
    mf.conv_tol=1.e-10
    mf.kernel()
    return mf


class OrbitalChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref=initial(geometry("nh2","sto-3g"))

    def test_hessian_against_displaced_orbitals(self):
        m=self.ref.mol
        c,o,counts=_input(self.ref)
        h=self.ref.get_hcore()
        eri=m.intor('int2e',aosym='s1')
        rng=np.random.default_rng(982)
        e,g,f=_evaluate(self.ref,c,o,h)
        a=_response(eri,c,f,counts)
        for _ in range(3):
            z=rng.normal(size=g.size)
            z/=np.linalg.norm(z)
            eps=1e-5
            dg=(_evaluate(self.ref,_rotate(c,counts,eps*z),o,h)[1]
                -_evaluate(self.ref,_rotate(c,counts,-eps*z),o,h)[1])/(2*eps)
            np.testing.assert_allclose(a@z,dg,rtol=1.e-8,atol=2.e-9)

    def test_unsupported_input(self):
        mf=copy.copy(self.ref)
        mf.max_memory=0
        self.assertFalse(audit_uhf(mf)['numericalVerified'])
        self.assertFalse(audit_uhf(self.ref,method='skip')['numericalVerified'])
        self.assertFalse(audit_uhf(scf.RHF(self.ref.mol))['numericalVerified'])

    def test_rejections(self):
        for key,value in (('converged',False),('mo_occ',self.ref.mo_occ[:,::-1]),
                          ('mo_coeff',self.ref.mo_coeff.astype(complex)),
                          ('mo_coeff',self.ref.mo_coeff*.99),('e_tot',self.ref.e_tot+.01)):
            mf=copy.copy(self.ref)
            setattr(mf,key,value)
            row=audit_uhf(mf)
            self.assertFalse(row['numericalVerified'])
            self.assertFalse(row['automaticAcceptance'])
            self.assertNotIn('gradientHaBohr',row)
        no2=initial(geometry("no2","sto-3g"))
        _,_,stable,_=no2.stability(return_status=True,tol=1.e-8)
        if not stable:
            row=audit_uhf(no2)
            self.assertFalse(row['numericalVerified'])
            self.assertEqual(row['gradientCalls'],0)

    def test_start_and_end(self):
        c=self.ref.mo_coeff.copy()
        a,b=[audit_uhf(self.ref,method=mode) for mode in ('orbital','restart')]
        np.testing.assert_array_equal(c,self.ref.mo_coeff)
        for row in (a,b):
            self.assertTrue(row['numericalVerified'],row.get('reason'))
            self.assertFalse(row['automaticAcceptance'])
            self.assertLessEqual(row['residual'],1.e-10)
            self.assertGreaterEqual(row['overlap'],.999999)
            self.assertGreater(row['trace'][-1]['minimumCurvatureHa'],1.e-6)
        np.testing.assert_allclose(a['gradientHaBohr'],b['gradientHaBohr'],rtol=0,atol=1.e-7)
        self.assertLess(abs(a['energyHa']-b['energyHa']),1.e-10)


if __name__=='__main__':unittest.main(verbosity=2)
