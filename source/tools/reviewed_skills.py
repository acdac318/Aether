"""Stage an immutable reviewed bundle. The operator explicitly selects a bundle on process launch."""
from pathlib import Path
import argparse, hashlib, runpy, zipfile, os, tempfile, json, http.client
root=Path(__file__).resolve().parents[1]
if (root/'bridge/isolated_skills.py').is_file():
    policy=runpy.run_path(str(root/'bridge/isolated_skills.py'))
else:
    from aether_research import isolated_skills
    policy=vars(isolated_skills)
pin=policy['PIN']
repo='learningmatter-mit/AtomisticSkills'
url='https://github.com/'+repo
entries={'LICENSE':'5602d8bf7f2e0417b48ece1a982f2fc51923bc27c3254e946d66b1243fe1500a'}
entries.update({'skills/'+path:sha for path,sha in policy['REGISTRY'].values()})
def source(name):
    c=http.client.HTTPSConnection('raw.githubusercontent.com',timeout=20)
    try:
        c.request('GET','/'+repo+'/'+pin+'/'+name,headers={'User-Agent':'Aether-Skill-Review'})
        with c.getresponse() as r:
            if r.status!=200:raise ValueError(f'HTTP {r.status} reading pinned source')
            return r.read(131073)
    finally:c.close()
def canonical(name,b):
    if len(b)>131072:raise ValueError('Oversize file')
    b=b.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')
    if hashlib.sha256(b).hexdigest()!=entries[name]:raise ValueError('Digest mismatch for '+name)
    return b
def inspect(p):
    with zipfile.ZipFile(p) as z:
        if z.comment!=pin.encode():raise ValueError('Unexpected commit')
        names=z.namelist()
        if any(names.count(n)!=1 or z.getinfo(n).file_size>131072 for n in entries):raise ValueError('Missing, duplicate or large file')
        return {n:canonical(n,z.read(n)) for n in entries}
def stage(origin,folder):
    # Never extract paths, import a module, run build hooks or follow repository-supplied URLs.
    if origin.rstrip('/') in (url,url+'/tree/'+pin):
        data={n:canonical(n,source(n)) for n in entries}
    elif '://' not in origin:data=inspect(Path(origin))
    else:raise ValueError('No reviewed policy for this URL')
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/(pin+'.zip')
    if target.exists():
        if inspect(target)!=data:raise ValueError('Existing bundle changed')
        return target
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        p=Path(tmp)/'review.zip'
        with zipfile.ZipFile(p,'w') as z:
            z.comment=pin.encode()
            for name,value in data.items():z.writestr(zipfile.ZipInfo(name),value)
        if inspect(p)!=data:raise ValueError('Staging verification failed')
        if os.name=='nt':p.rename(target)
        else:os.link(p,target)
    return target
if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('origin',nargs='?',default=url)
    cli.add_argument('--stage',type=Path)
    args=cli.parse_args()
    info=dict(repo=url,commit=pin,files=entries,license='MIT',author='Bowen Deng',skills=list(policy['REGISTRY']),
        runtime='operator-installed Linux bubblewrap, libseccomp.so.2 and distro Python',permissions='No network, project tree or spawn in worker. JSON via stdin.')
    if args.stage:info['AETHER_SKILL_ARCHIVE']=str(stage(args.origin,args.stage.resolve()))
    print(json.dumps(info,indent=2))
