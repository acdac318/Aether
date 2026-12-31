"""One local entry point for crystal research jobs. No user-provided executable or paths."""
import contextlib
import json
import os
from pathlib import Path
import runpy
import sys
from copy import deepcopy
from functools import lru_cache

ROUTES={'crystalSymmetry':'crystal_symmetry.py','materialResponse':'material_response.py','phaseDiagram':'phase_diagram.py','hubbardRing':'hubbard_ring.py','symmetricScan':'symmetric_scan.py','iceRules':'ice_rules.py','porous':'porous.py','gapResponse':'gap_response.py','atomPimd':'atom_pimd.py','dmrg':'dmrg.py','targetGrid':'target_grid.py','nuclearPath':'nuclear_path.py','wannierEph':'wannier_eph.py','mlpSearch':'mlp_search.py','observableStudy':'observable_study.py','abinitioSOC':'abinitio_soc.py','latticeResponse':'lattice_response.py','salmon':'salmon.py','localNEO':'local_neo.py','periodicNEO':'periodic_neo.py','vibronic':'vibronic.py',
        'opticalBulk':'optical_bulk.py','solidProperties':'solid_properties.py',
        'instantonSampling':'instanton_sampling.py','instanton':'instanton.py','isotopeSweep':'isotope_sweep.py','transferRoutes':'transfer_routes.py',
        'overlapCI':'overlap_ci.py','quantumConformers':'quantum_conformers.py',
        'gfn2Xtb':'gfn2_xtb.py',
        'methodComparison':'method_comparison.py',
        'comparisonBenchmark':'comparison_benchmark.py',
        'quantumObservation':'quantum_observation.py',
        'mp2Derivatives':'mp2_derivatives.py','tunnelDynamics':'tunnel_dynamics.py'}


@lru_cache(maxsize=1)
def _nuclear_driver(file,source_version):
    # Reuse the module's bounded eigensystem cache within one study process.
    # The source bytes are part of the key so an edited driver loads afresh.
    return runpy.run_path(str(file))['calculate']


def calculate(spec):
    job=deepcopy(spec)
    if not isinstance(job,dict) or job.get('kind') not in ROUTES:
        raise ValueError('Choose '+', '.join(ROUTES))
    file=Path(__file__).with_name(ROUTES[job['kind']])
    if job['kind']=='nuclearPath' and job.get('mode','pimd')=='pimd':
        return _nuclear_driver(file,file.read_bytes())(job)
    return runpy.run_path(str(file))['calculate'](job)


def desktop(spec):
    local=spec.get('runSalmon') is True
    if set(spec)!=({'kind','request','cores','memoryMB','maxSeconds'}|({'runSalmon'} if local else set())) or spec['kind']!='crystalStudy':
        raise ValueError('Invalid materials study')
    job=deepcopy(spec['request'])
    if job.get('kind')=='symmetricScan' and len(job.get('distancesA',[]))>2048:
        raise ValueError('Use the batch Python scan for more than 2048 points')
    limits={k:spec[k] for k in ('cores','memoryMB','maxSeconds')}
    scalable=job['kind'] in ('periodicNEO','localNEO','mlpSearch') or local
    for k,(lo,hi) in dict(cores=(1,64),memoryMB=(256,65536),maxSeconds=(1,2**53-1)).items():
        if type(limits[k])!=int or not lo<=limits[k]<=(sys.maxsize if scalable else hi):raise ValueError('Check '+k)
    def bound(d,keys):
        for k in keys:
            v=d.setdefault(k,limits[k])
            if type(v)!=int or not 1<=v<=limits[k]:
                raise ValueError('Request exceeds desktop budget for '+k)
    if job['kind']=='quantumObservation':
        bound(job,limits)
        if job.get('engine')=='pes':bound(job['request'],['memoryMB'])
    if job['kind']=='mp2Derivatives' and job.get('threads',1)>limits['cores']:
        raise ValueError('MP2 threads exceed desktop CPU budget')
    if job['kind'] in ('gfn2Xtb','methodComparison'):
        bound(job,limits)
    if job['kind'] in ('instanton','isotopeSweep','transferRoutes','instantonSampling','quantumConformers','overlapCI'):
        bound(job,limits)
    if local:
        return runpy.run_path(str(Path(__file__).with_name('salmon_local.py')))['execute'](job,limits)
    if scalable or job['kind'] in ('porous','gapResponse','periodicNEO','abinitioSOC','latticeResponse','nuclearPath','observableStudy','targetGrid','dmrg','atomPimd'):
        bound(job,limits)
    elif job['kind'] in ('vibronic','opticalBulk') and 'bands' in job:
        bound(job['bands'],limits)
        # A longer internal target cannot extend the separate Desktop watchdog.
        if job['kind']=='vibronic' and 'maxSeconds' not in job:job['maxSeconds']=limits['maxSeconds']
    for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
        os.environ[k]='1'
    native=Path(__file__).with_name('desktop_native.py')
    if job['kind']=='periodicNEO' and native.is_file():
        with runpy.run_path(str(native))['activate'](job):
            return calculate(job)
    return calculate(job)


if __name__=='__main__':
    try:
        raw=json.loads(sys.stdin.buffer.read(8388609).decode('utf-8-sig'))
        with contextlib.redirect_stdout(sys.stderr):
            result=desktop(raw) if raw.get('kind')=='crystalStudy' else calculate(raw)
        print(json.dumps(result,allow_nan=False,separators=(',',':')))
    except Exception as exc:
        print(str(exc) or type(exc).__name__,file=sys.stderr)
        sys.exit(1)
