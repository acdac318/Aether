"""Assemble an offline CLI kit with only built-in tools and checked public files."""
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
import hashlib, json, shutil, subprocess, tempfile
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'dist/pages'
def sha(blob):
    return hashlib.sha256(blob).hexdigest()
def main():
    files={k:(ROOT/k).read_bytes() for k in ('LICENSE','NOTICE','CITATION.cff')}
    for k in ('aether-core.cjs','validation.html','VALIDATION.json','INSTALL.json','VERSION.json',
              'CAPABILITIES.json','METHODS.json','OUTPUT_SCHEMA.json','SMOKE_TESTS.json','REPRODUCTIONS.json','water-replay.json','no2-before.json','validation-free-frame.json','validation-protocol.md'):
        files[k]=(OUT/k).read_bytes()
    install=json.loads(files['INSTALL.json'])
    if sha(files['aether-core.cjs'])!=install['singleFile']['sha256']:
        raise ValueError('Check the standalone engine digest in INSTALL.json')
    if install['version']!=(ROOT/'bridge/VERSION').read_text(encoding='ascii').strip():
        raise ValueError('Installation version mismatch')
    files['input.json']=(json.dumps(install['smokeTest']['input'],indent=2)+'\n').encode()
    report=json.loads(files['VALIDATION.json'])
    case=next(x for x in report['rows'] if x['id']=='ONO' and x['input']['method']=='uhf' and x['input']['basisSet']=='sto-3g')
    files['no2.json']=(json.dumps(case['input'],indent=2)+'\n').encode()
    files['README.md']=(ROOT/'docs/standalone.md').read_bytes()
    for name in ('aether_core.py','check-kit.cjs','verify-studies.cjs','validation-pyscf.py'):
        files[name]=(ROOT/'tools'/name).read_bytes()
    files['cases.json']=(json.dumps([{'id':r['id'],'input':r['input']} for r in report['rows']],
                                   separators=(',',':'),allow_nan=False)+'\n').encode()
    files['SHA256SUMS']=''.join(f'{sha(data)}  {k}\n' for k,data in sorted(files.items())).encode()
    path=OUT/'Aether-AI.zip'
    with ZipFile(path,'w') as archive:
        for name,data in sorted(files.items()):
            info=ZipInfo(name,(2026,1,1,0,0,0))
            archive.writestr(info,data,compress_type=ZIP_DEFLATED,compresslevel=9)
    with ZipFile(path) as archive:
        if archive.testzip() or set(archive.namelist())!=set(files):
            raise ValueError('Corrupt offline kit')
        for k,b in files.items():
            if archive.read(k)!=b:raise ValueError('Stale '+k)
        with tempfile.TemporaryDirectory(prefix='Aether offline ') as directory:
            archive.extractall(directory)
            for args in ([],['--install','Aether 検証']):
                result=json.loads(subprocess.check_output(['node','check-kit.cjs',*args],cwd=directory,timeout=60))
                if not result['passed'] or result['filesVerified']!=len(files)-1 or result['self-test']!=4:
                    raise ValueError('Offline installation check failed')
            if (Path(directory)/'Aether 検証/aether-core.cjs').read_bytes()!=files['aether-core.cjs']:
                raise ValueError('Standalone install mismatch')
    for folder in (ROOT/'docs',ROOT/'dist/web'):
        for name in ('Aether-AI.zip','aether-core.cjs','validation.html','VALIDATION.json','REPRODUCTIONS.json','water-replay.json','no2-before.json','validation-free-frame.json','validation-protocol.md'):
            src,dest=OUT/name,folder/name
            if not dest.exists() or dest.read_bytes()!=src.read_bytes():
                shutil.copyfile(src,dest)
    print('Aether-AI.zip',path.stat().st_size,sha(path.read_bytes()))

if __name__=='__main__':main()
