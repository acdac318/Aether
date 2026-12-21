"""Read-only discovery. Never imports external plugins or executes detected binaries."""
import hashlib
import http.client
from importlib.metadata import PackageNotFoundError,version
import json
import re
import shutil
from urllib.parse import quote
from datetime import datetime,timezone

PROGRAMS={'ORCA':'orca','Gaussian':'g16','Q-Chem':'qchem','CP2K':'cp2k.psmp cp2k.popt cp2k',
          'Quantum ESPRESSO':'pw.x','VASP':'vasp_std','ABINIT':'abinit','FHI-aims':'aims.x',
          'PHASE/0':'phase','SALMON':'salmon salmon.cpu','OpenMX':'openmx','NWChem':'nwchem',
          'xTB':'xtb','CREST':'crest','LAMMPS':'lmp','i-PI':'i-pi','Slurm':'sbatch','PBS':'qsub',
          'PJM':'pjsub','LSF':'bsub','SSH':'ssh','MPI':'mpiexec mpirun','Docker':'docker','Apptainer':'apptainer'}
PACKAGES='pyscf psi4 gpaw ase pymatgen phonopy atomate2 fireworks qiskit pennylane mace-torch matgl chgnet fairchem-core nequip deepmd-kit orb-models'.split()
ROUTES={'ORCA':'local executable • Study.run kind=orca','psi4':'local API • Study.run kind=psi4','Gaussian':'external • bridge/jobs.cjs','pyscf':'external • Study.run',
        'SALMON':'input/output • kind=salmon','xTB':'external • bridge/conformer_tools.py',
        'CREST':'external • bridge/conformer_tools.py','qiskit':'optional • study_quantum.py',
        'Slurm':'see docs/slurm-run.md','ase':'package adapter • docs/package-install.md'}
def discover():
    rows=[]
    for name,programs in PROGRAMS.items():
        path=next((cmd for cmd in programs.split() if shutil.which(cmd)),None)
        rows.append(dict(name=name,detected=bool(path),command=path,version=None))
    for name in PACKAGES:
        try:v=version(name)
        except PackageNotFoundError:v=None
        rows.append(dict(name=name,detected=bool(v),version=v))
    return [{**r,'route':ROUTES.get(r['name'],'detection only in this adapter'),'executionVerified':False} for r in rows]

def get(host,path,limit=8*1024*1024):
    c=http.client.HTTPSConnection(host,timeout=20)
    try:
        c.request('GET',path,headers={'User-Agent':'Aether-Research/1','Accept':'application/json'})
        with c.getresponse() as r:
            if r.status!=200:raise ValueError(f'{host} HTTP {r.status}. Review access and rate limits.')
            body=r.read(limit+1)
            if len(body)>limit:raise ValueError('Response too large for metadata import')
            return body
    finally:c.close()

def repo_url(url):
    m=re.fullmatch(r'https://github\.com/([a-zA-Z0-9_-]+)/([a-zA-Z0-9_.-]+)(?:/tree/([0-9a-f]{40}))?/?',url)
    if not m or not m[2].strip('.'):raise ValueError('Use a public GitHub repository URL, optionally /tree/<40-digit SHA>')
    return m[1]+'/'+m[2].removesuffix('.git'),m[3]

def classify(paths):
    patterns={'Aether':'(^|/)aether.json$','skills':'(^|/)SKILL.md$','workflows':r'(^|/)\.agents/workflows/.*\.md$',
        'MCP':'(^|/)(server.json|[^/]+_server.py|mcp.json)$','Python':'(^|/)(pyproject.toml|setup.py|requirements.txt)$',
        'Node':'(^|/)package.json$','Rust':'(^|/)Cargo.toml$','WebAssembly':r'\.wasm$','notebook':r'\.ipynb$',
        'native':r'\.(cpp|c|f90|f|cc)$','container':'(^|/)(Dockerfile|Apptainer.def|Singularity)$',
        'license':'(^|/)(LICENSE|COPYING)([.][^/]*)?$'}
    return {k:sorted(n for n in paths if re.search(pattern,n)) for k,pattern in patterns.items()}
def inspect_repository(url,fetch=get):
    repo,rev=repo_url(url)
    base='/repos/'+repo
    if not rev:rev=json.loads(fetch('api.github.com',base+'/commits/HEAD'))['sha']
    if not re.fullmatch('[0-9a-f]{40}',rev):raise ValueError('Missing immutable SHA')
    tree=json.loads(fetch('api.github.com',base+'/git/trees/'+rev+'?recursive=1'))
    if tree.get('truncated'):raise ValueError('Partial tree. Review a local checkout.')
    files={i['path']:i['sha'] for i in tree['tree'] if i.get('mode') in ('100644','100755') and i.get('type')=='blob'}
    classes=classify(files)
    result=dict(repository=repo,commit=rev,files=classes,mode='read-only metadata',trusted=False,permissions=[],
                next='Review dependencies and licenses. Existing Aether manifests use bridge/install_package.py. No automatic code activation.')
    result['pins']={k:files[k] for group in classes.values() for k in group}
    return result

def read_skill(path,raw):
    if len(raw)>512*1024:raise ValueError('Skill exceeds read-only import budget')
    text=raw.decode('utf-8-sig').replace('\r','')
    header=text.split('---',2)[1] if text.startswith('---\n') and text.count('---')>=2 else ''
    def field(k):
        m=re.search('(?m)^ *'+k+r': *([^\n]*)',header)
        return m[1][:640].strip() if m else ''
    return dict(path=path,sha256=hashlib.sha256(raw).hexdigest(),name=field('name') or (path.split('/')[-2] if '/' in path else 'repository'),
                description=field('description'),environment=field('venv'),trust='untrusted data only',execution=False)

def load_skill(url,path,fetch=get):
    repo,rev=repo_url(url)
    if not rev or not re.fullmatch(r'(?:[\w-]+/)+SKILL\.md',path):raise ValueError('Pin a revision and a SKILL.md path first')
    return read_skill(path,fetch('raw.githubusercontent.com','/'+repo+'/'+rev+'/'+quote(path)))

PROVIDERS={
 'crossref':('api.crossref.org','/works/{}',r'10\.\d{4,9}/[^\s?#]+'),
 'pubchem':('pubchem.ncbi.nlm.nih.gov','/rest/pug/compound/cid/{}/JSON?record_type=3d',r'\d+'),
 'chembl':('www.ebi.ac.uk','/chembl/api/data/molecule/{}.json',r'CHEMBL\d+'),
 'zenodo':('zenodo.org','/api/records/{}',r'\d+'),
 'pdb':('data.rcsb.org','/rest/v1/core/entry/{}',r'[a-zA-Z0-9]{4}'),
 'openalex':('api.openalex.org','/works/{}',r'W\d+'),
 'semantic-scholar':('api.semanticscholar.org','/graph/v1/paper/{}?fields=title,year,externalIds',r'[a-f0-9]{40}'),
 'nomad':('nomad-lab.eu','/prod/v1/api/v1/entries/{}',r'[\w-]+'),
 'bse':('www.basissetexchange.org','/api/basis/{}/format/json/',r'[\w+*(),-]+')}
def evidence(key,fetch=get):
    provider,_,identifier=key.partition(':')
    if provider not in PROVIDERS:raise ValueError('Supported providers: '+', '.join(PROVIDERS))
    host,path,pattern=PROVIDERS[provider]
    if len(identifier)>320 or not re.fullmatch(pattern,identifier):raise ValueError('Invalid public record identifier')
    path=path.format(quote(identifier,safe=''))
    raw=fetch(host,path)
    data=json.loads(raw)
    meta=data.get('message',data.get('metadata',data))
    when=datetime.now(timezone.utc).isoformat()
    item=dict(origin='external record, measurement status unverified',url='https://'+host+path,retrievedUTC=when,
              sha256=hashlib.sha256(raw).hexdigest(),doi=meta.get('DOI',meta.get('doi')),license=meta.get('license'),
              version=meta.get('version'),units=None,conditions=None,record=data)
    if provider=='pubchem':
        mol=data['PC_Compounds'][0]
        coord=mol['coords'][0]
        # PubChem coordinate type 2 = 3-D and 10 = angstrom. Preserve explicit hydrogen order.
        if not {2,10}<=set(coord['type']):raise ValueError('Require explicit 3D coordinates in angstrom')
        pts=coord['conformers'][0]
        numbers=dict(zip(mol['atoms']['aid'],mol['atoms']['element'],strict=True))
        if set(numbers)!=set(coord['aid']) or len(numbers)!=len(coord['aid']):raise ValueError('Incomplete atom mapping')
        els='X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split()
        if not all(0<z<len(els) for z in numbers.values()):raise ValueError('Unsupported element for web conversion')
        item.update(units='angstrom',charge=mol.get('charge'),atoms=[dict(el=els[numbers[i]],x=x,y=y,z=z)
          for i,x,y,z in zip(coord['aid'],pts['x'],pts['y'],pts['z'],strict=True)])
    return item
def external_index(url,fetch=get):
    """Read untrusted manifests at one immutable revision. No subprocesses or installation."""
    summary=inspect_repository(url,fetch)
    prefix='/'+summary['repository']+'/'+summary['commit']+'/'
    files=summary['files']
    paths=files['skills']+files['workflows']+files['license']+[p for p in files['Python'] if p.endswith('pyproject.toml')]
    if len(paths)>256:raise ValueError('Review a smaller snapshot')
    docs={}
    size=0
    for path in paths:
        if any(part in ('','.','..') for part in path.split('/')):raise ValueError('Invalid repository path')
        raw=fetch('raw.githubusercontent.com',prefix+quote(path))
        size+=len(raw)
        if size>16*1024*1024 or len(raw)>512*1024:raise ValueError('Review oversized metadata locally')
        docs[path]=raw
    return local_index(summary,docs)

def local_index(summary,docs):
    try:import tomllib
    except ImportError:
        try:import tomli as tomllib
        except ImportError:raise ValueError('Use Python 3.11+ or install tomli to inspect TOML metadata.')
    files=summary['files']
    skills=[read_skill(path,docs[path]) for path in files['skills']]
    names={s['name'] for s in skills}
    flows=[]
    for path in files['workflows']:
        text=docs[path].decode('utf8')
        ids=list(dict.fromkeys(k for k in re.findall(r'[\w.-]+',text) if k in names))
        flows.append(dict(path=path,mentions=ids,executable=False))
    environments={p:tomllib.loads(v.decode('utf8'))['project'].get('dependencies',[]) for p,v in docs.items() if p.endswith('pyproject.toml') and '[project]' in v.decode('utf8')}
    return dict(repository=summary['repository'],commit=summary['commit'],skills=skills,workflows=flows,
                environmentRequirements=environments,licenseFiles=files['license'],codeEnabled=False)

def inspect_source(action,value,network):
    if action=='engines':return discover()
    if not network:raise ValueError('External access disabled. Explicitly select --network for a public record.')
    if action=='repository':return inspect_repository(value)
    if action=='index':return external_index(value)
    return evidence(value)
