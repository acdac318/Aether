"""Numerical controls and optional matched single-thread observation timings."""
import json
import math
import os
from pathlib import Path
import runpy
import statistics
import sys
import time
import unittest
from unittest.mock import patch

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_THREAD_LIMIT",
            "NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"

import numpy as np
from scipy.linalg import expm
from scipy.special import ndtr

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"bridge"))
import observation_wave as wave
import observation_open as bath
import observation_instrument as instrument


class ObservationControls(unittest.TestCase):
    def test_exact_complex_doublet(self):
        rng=np.random.default_rng(42)
        h=rng.standard_normal((130,2,2))+1j*rng.standard_normal((130,2,2))
        h=h+h.conj().transpose(0,2,1)
        h[0]=np.eye(2)
        h[1]*=1e-14
        scale=np.linspace(.097,1.12,len(h))
        expected=np.array([expm(-1j*s*m) for s,m in zip(scale,h)])
        np.testing.assert_allclose(bath._doublet_steps(h,scale),expected,rtol=0,atol=5e-15)
        np.testing.assert_allclose(wave._unitary(h,.02),
                                   [expm(-.02j*m) for m in h],rtol=0,atol=1e-15)

    def test_irregular_pulse_edges_conditioned_event_and_three_states(self):
        # Compare with a separately formed exponential at every event interval.
        pulse=dict(amplitude=.6,energy=.32,center=1.5,fwhm=2.41,shape="rectangular",
                   phase=.32,chirp=.11)
        dt=.01
        for n in (2,3):
            event=dict(time=2.565,observable="state",outcome="0")
            mu=np.eye(n,k=1)+np.eye(n,k=-1)
            h=np.diag(np.arange(n)*.25)
            m=dict(hamiltonian=h,initial=dict(state=0),duration=3.,dt=dt,stride=19,
                   dipoles={"x":mu},observables={"state":np.diag(np.arange(n))},
                   observations=[event])
            actual=bath.evolve(m,{"pulses":[pulse]})
            field,edges,_=bath._fields({"pulses":[pulse]})
            times=sorted({i*dt for i in range(301)}|set(edges)|{event["time"]})
            psi=np.eye(n,dtype=complex)[0]
            for a,b in zip(times,times[1:]):
                u=expm(-1j*(b-a)/bath.HBAR*(h-bath.DEBYE*field((a+b)/2)[0]*mu))
                psi=u@psi
                if b==event["time"]:
                    self.assertAlmostEqual(abs(psi[0])**2,actual["metadata"]["postselectionProbability"],places=12)
                    psi=np.eye(n,dtype=complex)[0]
            np.testing.assert_allclose(actual["populations"],abs(psi)**2,rtol=0,atol=1e-13)
            self.assertLess(actual["metadata"]["maxTraceError"],1e-12)
            self.assertGreaterEqual(actual["metadata"]["minEigenvalue"],-1e-12)

    def test_check_every_state_across_block_boundaries(self):
        original=np.linalg.eigvalsh
        model=dict(hamiltonian=np.eye(2),initial=dict(state=0),duration=6,dt=.01,stride=100)
        with patch.object(np.linalg,"eigvalsh",side_effect=original) as eig:
            bath.evolve(model)
        self.assertEqual([len(c.args[0]) for c in eig.call_args_list],[256,256,89])

    def test_constant_and_grid_dipole_agree(self):
        grid=dict(min=-3.,max=3.,mass=1.,points=32)
        mu=np.array([[.2,1.],[1.,.1]])
        m=dict(axes=[grid],states=2,potential=np.diag([0.,.2]),initial=dict(center=[0.],sigma=[.24]),
               dipole=mu,duration=3.,dt=.01,stride=16)
        light={"pulses":[dict(amplitude=.5,energy=1.,center=1.,fwhm=.75)]}
        a=wave.propagate(m,light)
        b=wave.propagate(dict(m,dipole=np.broadcast_to(mu,(32,2,2))),light)
        self.assertLess(max_error(a,b),5e-13)

    def test_response_blocks_against_scalar_integrals(self):
        x=np.r_[0.,np.cumsum(np.random.default_rng(12).uniform(.02,.075,1498))]
        y=np.exp(-.05*x)*np.sin(x)
        for boundary,width in (("hold",.19),("causal",.63),("hold",70.)):
            bounds=instrument._edges(x)
            sigma=width/math.sqrt(8*math.log(2))
            bounds[0]=0. if boundary=="causal" else -np.inf
            bounds[-1]=np.inf
            expected=[]
            for t in x:
                a=max(0,bounds.searchsorted(t-8*sigma)-1)
                b=min(len(x),bounds.searchsorted(t+8*sigma))
                expected.append(np.dot(np.diff(ndtr((bounds[a:b+1]-t)/sigma)),y[a:b]))
            actual=instrument._blur(x,y,width,boundary)
            np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-15)


def max_error(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        return max((max_error(a[key],b[key]) for key in a),default=0.)
    if isinstance(a,list):
        return max((max_error(i,j) for i,j in zip(a,b,strict=True)),default=0.)
    if isinstance(a,(int,float)):
        return abs(a-b)
    assert a==b
    return 0.


def benchmark(old):
    """Load an explicitly selected trusted baseline only when invoked manually."""
    earlier={name:runpy.run_path(str(old/("observation_"+name+".py")))
             for name in ("open","wave","instrument")}
    with patch.dict(sys.modules,{"aether_research.observation_wave":wave}):
        packet=runpy.run_path(str(ROOT/"examples/observation_packet.py"))["crossing"](1)
    models=runpy.run_path(str(ROOT/"tests/observation_wave_test.py"))
    sample={"masses":[1.007825,1.],"temperature":0}
    light={"pulses":[dict(amplitude=.73,energy=.25,center=6,fwhm=3.4)]}
    driven=dict(packet,dipole=[[.1,1.3],[1.3,.15]])
    om=dict(hamiltonian=[[0.,0.],[0.,.22]],dipoles=dict(x=[[.3,1.],[1.,-.2]]),
            initial=dict(state=1),duration=20.,dt=.01,stride=10,
            jumps=[dict(name="bath",operator=[[.1j,.7],[0.,-.2]],rate=.18)])
    x=np.linspace(0,2000,4096)
    spect=dict(kind="transientAbsorption",timesFs=x,offAbsorbance=.4,
               deltaAbsorbance=np.exp(-x/250)*np.cos(x/50)*.02,
               incidentPhotons=2e6,instrument={"fwhm":1.8})
    doublet=models["system"](2,duration=16.,dt=.025,stride=60,dipole=[[0.,1.3],[1.3,0.]])
    for name,old_key,new,args in (
            ("driven Lindblad","open",bath.evolve,(om,light)),
            ("dark Lindblad","open",bath.evolve,(om,)),
            ("1D crossing","wave",wave.propagate,(models["crossing"](),)),
            ("2D crossing","wave",wave.propagate,(packet,None,sample)),
            ("2D driven","wave",wave.propagate,(driven,light,sample)),
            ("transient","instrument",instrument.calculate,(spect,)),
            ("uniform doublet","wave",wave.propagate,(doublet,light))):
        funcs=[earlier[old_key][new.__name__],new]
        delta=max_error(*(f(*args) for f in funcs))
        assert delta<1e-12,(name,delta)
        ms=[[],[]]
        for j in range(7):
            for k in ((1,0) if j%2 else (0,1)):
                start=time.perf_counter()
                result=funcs[k](*args)
                spent=time.perf_counter()-start
                ms[k].append(round(1e3*spent,3))
                del result
        before,after=map(statistics.median,ms)
        print(json.dumps(dict(name=name,maxAbsDelta=delta,milliseconds=ms,
                              medians=[before,after],speedup=before/after)),flush=True)


if __name__=="__main__":
    if len(sys.argv)==3 and sys.argv[1]=="--benchmark":
        benchmark(Path(sys.argv[2]))
    else:
        unittest.main()
