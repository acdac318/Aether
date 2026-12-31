"""Read-only native and independent AO audit. No job launch, network or report files."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'bridge'))


def inspect_one(path, *, crosscheck=False):
    """Return compact diagnostics. Keep filenames, raw echoes and coordinates out."""
    node=shutil.which('node')
    if not node:
        raise RuntimeError('Node.js required')
    env={k:v for k,v in os.environ.items() if k.upper() in
         {'SYSTEMROOT','WINDIR','TEMP','TMP','PATH','LANG','LC_ALL'}}
    path=Path(path).absolute()
    def invoke(operation,p):
        r=subprocess.run([node,str(ROOT/'bridge/orca-native.cjs'),operation,str(p)],
                         shell=False,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE,env=env,cwd=ROOT,timeout=120)
        if r.returncode not in (0,2):
            raise ValueError('Cannot validate '+operation+' file. Check the corresponding local CLI.')
        record=json.loads(r.stdout)
        if not isinstance(record,dict):
            raise ValueError('Invalid audit response')
        return record
    a=invoke('inspect',path)
    report={k:a[k] for k in ('lossless','task','method','reference','solvation','atomCount',
                              'charge','electrons','multiplicity','basis','cores','memoryMB','guess')}
    report['attachments']=[dict(kind=item['kind'],present=item['present'],pinned=False) for item in a['files']]
    report.update(executed=False,productionApproved=False)
    count=None
    if path.with_suffix('.out').exists():
        review=invoke('review',path)
        if review['inputSHA256']!=a['sha256']:
            raise ValueError('Input changed during review')
        count=review['basisCount']
        report['existingOutput']={k:review[k] for k in (
            'version','inputMatched','verified','rejected','basisCount','basisCheck','terminated','scf',
            'stability','rootsChecked','geometrySteps','optLimit','optimized','finalFrequenciesVerified',
            'occupationSums','readSeed','s2','targetStateVerified','coordinateDeltaA','nextDeltaA',
            'energyDelta','gradientDelta','units','seconds')}
    if path.with_suffix('.hess').exists():
        h=invoke('modes',path.with_suffix('.hess'))
        report['savedHessian']=dict(atoms=h['atoms'],modeCount=len(h['frequencies']),
                                    negativeCount=len(h['negativeIndices']),stationarityVerified=None)
    if crosscheck:
        from orca_accelerated import audit
        from pyscf import lib
        with lib.with_omp_threads(1):
            audit_result=audit(path.read_bytes().decode('ascii'),expected_ao=count)
        if audit_result['inputSHA256']!=a['sha256']:
            raise ValueError('Input changed during AO audit')
        info=audit_result['basis'] or {}
        report['independentBasis']={k:info.get(k) for k in ('nao','countMatches','minOverlapEigenvalue')}
        report['xc']=audit_result['xc']
        report['independentRHFAllowed']=audit_result['allowed']
        report['blocked']=audit_result['blocked']
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs',nargs='+')
    p.add_argument('--pyscf',action='store_true',help='also check local basis files and overlap spectra')
    opt=p.parse_args()
    status=0
    for i,source in enumerate(opt.inputs,1):
        try:
            data=inspect_one(source,crosscheck=opt.pyscf)
            if not data.get('existingOutput',{}).get('verified'):
                status=max(status,2)
            if opt.pyscf and data['independentBasis']['countMatches'] is not True:
                status=max(status,2)
        except (ImportError,RuntimeError,ValueError,OSError,subprocess.SubprocessError):
            data=dict(error='check native syntax, local dependencies and adjacent outputs',productionApproved=False)
            status=3
        print(json.dumps(dict(index=i,**data),allow_nan=False,separators=(',',':')),flush=True)
    sys.exit(status)
