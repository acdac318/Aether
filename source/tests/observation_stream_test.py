import io
import json
from pathlib import Path
import runpy
import unittest

root=Path(__file__).resolve().parents[1]
serve=runpy.run_path(str(root/'bridge/observation_stream.py'))['serve']


class Stream(unittest.TestCase):
    def test_prior_error_cannot_supply_or_suppress_another_result(self):
        q=dict(kind='quantumObservation',engine='open',model=dict(
            hamiltonian=[[0.,0.],[0.,.1]],initial=dict(state=0),duration=.1,dt=.01))
        other=dict(q,model=dict(q['model'],initial=dict(state=1)))
        encoded=[json.dumps(x).encode() for x in [q,dict(q,cores=2),dict(q,engine='pes'),other,q]]
        buf=io.BytesIO()
        serve(io.BytesIO(b'\n'.join([*encoded[:1],b'x'*510,b'{',*encoded[1:]])),buf,cap=500)
        results=[json.loads(x) for x in buf.getvalue().splitlines()]
        self.assertEqual([x['ok'] for x in results],[True,False,False,False,False,True,True])
        a,b,c=[x['result'] for x in results if x['ok']]
        for value in (a,b,c):
            value.pop('wallSeconds')
        self.assertEqual(a,c)
        self.assertNotEqual(a,b)
        self.assertEqual(results[-1]['index'],7)


if __name__=='__main__':
    unittest.main()
