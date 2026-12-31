"""Offline, non-overwriting Aether publication exports. Standard library only."""
import csv
import hashlib
import html
import io
import json
import math
import platform
import re
import sys
import tempfile
import textwrap
from datetime import datetime, timezone
from pathlib import Path
import runpy

CITATION=runpy.run_path(str(Path(__file__).with_name('aether_citation.py')))['CITATION']


def _json(obj):
    return json.dumps(obj, ensure_ascii=False, allow_nan=False, sort_keys=True, indent=2)+'\n'


def _hash(file):
    digest=hashlib.sha256()
    with file.open('rb') as f:
        for chunk in iter(lambda:f.read(1024**2), b''):
            digest.update(chunk)
    return digest.hexdigest()


def _digest(obj):
    return hashlib.sha256(_json(obj).encode('utf-8')).hexdigest()


def _txt(value):
    return ' '.join(str(value).split())


def _escape(value):
    return html.escape(_txt(value),quote=True)


def _ascii(value):
    # Standard Type 1 fonts. Keep unrepresentable characters identifiable.
    mapping=str.maketrans('₀₁₂₃₄₅₆₇₈₉ΔΓ−×Å','0123456789DG-xA')
    return _txt(value).translate(mapping).encode('ascii','backslashreplace').decode('ascii')


def _tex(value):
    tokens={'\\':r'\textbackslash{}', '~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
    return ''.join(tokens.get(c, '\\'+c if c in '$#%&{}_' else c)
                   for c in _ascii(value))


def _num(v):
    return format(v,'.12g') if type(v) in (float,int) else ('unreported' if v is None else _txt(v))


def _finite(v):
    return type(v) in (int,float) and math.isfinite(v)


def _csv(rows):
    out=io.StringIO(newline='')
    writer=csv.writer(out)
    def safe(v):
        if isinstance(v,str) and v.lstrip().startswith(('=','+','-','@')):
            return "'"+v
        return v
    for row in rows:
        writer.writerow([safe(v) for v in row])
    return out.getvalue()


def _metric_name(name):
    for suffix,unit in [('MeV','meV'), ('EV','eV'), ('Ha','Ha'), ('Seconds','s')]:
        if name.endswith(suffix):
            return name[:-len(suffix)]+' ('+unit+')'
    return name


def _structure(job):
    """XYZ when cartesian coordinates are present. Preserve the full original separately."""
    if not isinstance(job,dict):return None
    for key in ('bands','molecule','geometry','request','structure'):
        if isinstance(job.get(key),dict):
            sub=_structure(job[key])
            if sub:return sub
    atoms=job.get('atoms')
    if not isinstance(atoms,list) or not atoms:return None
    unit=str(job.get('unit',job.get('units','angstrom'))).lower()
    if unit not in ('angstrom','angstroms','å','bohr','a.u.'):return None
    factor=.529177210903 if unit in ('bohr','a.u.') else 1.
    def xyz(seq):
        return isinstance(seq,(tuple,list)) and len(seq)==3 and all(_finite(c) for c in seq)
    def line(seq):
        return ' '.join(format(v*factor,'.16g') for v in seq)
    desc='Coordinates in angstrom'
    cell=job.get('cell')
    if isinstance(cell,list) and len(cell)==3 and all(map(xyz,cell)):
        desc='Lattice="'+' '.join(map(line,cell))+'" Properties=species:S:1:pos:R:3 pbc="T T T"'
    rows=[str(len(atoms)),desc]
    for a in atoms:
        if not isinstance(a,dict):return None
        name=a.get('el',a.get('symbol',a.get('element')))
        pos=a.get('xyz',a.get('position',[a.get(k) for k in 'xyz']))
        if not re.fullmatch('[A-Z][a-z]?',str(name)) or not xyz(pos):return None
        rows.append(name+' '+line(pos))
    return '\n'.join(rows)+'\n'


def _settings(job,result):
    settings=result.get('settings') or job
    if not isinstance(settings,dict):return ''
    data=[]
    for group in (settings,settings.get('bands',{})):
        if not isinstance(group,dict):continue
        for key in ('kind','method','basis','pseudo','xc','mesh','precision','epc','exponents',
                    'toleranceHa','electronicSolver','aoMode','maxCycles','charge','spin','sites'):
            if key not in group:continue
            val=group[key]
            if key=='sites' and isinstance(val,list):val=f'{len(val)} selected'
            if len(str(val))<=96:data.append(f'{key}={val}')
    return ', '.join(data)


def _check_shift(record):
    result=record.get('result')
    result=result if isinstance(result,dict) else {}
    metrics=record.get('metrics') or {}
    h,d=[(result.get(k) or {}).get('gapEV') if isinstance(result.get(k),dict) else None for k in ('H','D')]
    reported=metrics.get('deltaGapMeV',result.get('deltaGapMeV'))
    shift=1000*(d-h) if _finite(h) and _finite(d) else None
    checked=[source['deltaGapMeV'] for source in (metrics,result) if 'deltaGapMeV' in source]
    if shift is None:
        status='missing operands' if checked else 'not applicable'
    elif any(not _finite(v) or not math.isclose(shift,v,abs_tol=1e-8,rel_tol=1e-10) for v in checked):
        status='mismatch'
    else:
        status='consistent' if checked else 'derived'
    return dict(HgapEV=h,DgapEV=d,reportedMeV=reported,recomputedMeV=shift,check=status)


def _pdf(lines):
    """Paginated A4 supplement with built-in PDF fonts and deterministic xref."""
    pages=[]
    y=0
    def label(x,y,s,font='F1',size=10,color='0.1 0.15 0.2'):
        s=_ascii(s).replace('\\','\\\\').replace('(','\\(').replace(')','\\)')
        pages[-1].append(f'BT /{font} {size} Tf {color} rg {x} {y} Td ({s}) Tj ET')
    for kind,body in lines:
        size={'title':21,'head':13,'body':10,'code':9}[kind]
        width={'title':32,'head':58,'body':84,'code':88}[kind]
        rows=textwrap.wrap(_ascii(body),width) or ['']
        for i,row in enumerate(rows):
            if y<(103 if kind in ('head','title') else 68):
                pages.append([])
                label(46,799,'AETHER   /   SUPPORTING INFORMATION','F2',9,'0.04 0.34 0.37')
                label(472,799,f'SI   {len(pages):03d}','F2',9)
                pages[-1].append('0.76 0.81 0.84 RG 46 787 m 549 787 l S')
                label(46,32,'Computational study    /    Numerical evidence and reproducibility','F1',8)
                y=757
            if i==0 and kind=='head':y-=10
            label(46,y,row,{'title':'F2','head':'F2','body':'F1','code':'F3'}[kind],size)
            y-=size+5
        y-=4
    objects=['<< /Type /Catalog /Pages 2 0 R >>','']
    for font in ['Helvetica','Helvetica-Bold','Courier']:
        objects.append(f'<< /Type /Font /Subtype /Type1 /BaseFont /{font} >>')
    children=[]
    for lines in pages:
        stream='\n'.join(lines)+'\n'
        children.append(f'{len(objects)+1} 0 R')
        objects.append('<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595 842] '
                       '/Resources << /Font << /F1 3 0 R /F2 4 0 R /F3 5 0 R >> >> '
                       f'/Contents {len(objects)+2} 0 R >>')
        objects.append(f'<< /Length {len(stream)} >>\nstream\n{stream}endstream')
    objects[1]=f'<< /Type /Pages /Count {len(pages)} /Kids [{" ".join(children)}] >>'
    data=bytearray(b'%PDF-1.4\n%\xe2\xe3\xcf\xd3\n')
    offsets=[]
    for i,body in enumerate(objects,1):
        offsets.append(len(data))
        data.extend(f'{i} 0 obj\n{body}\nendobj\n'.encode('ascii'))
    start=len(data)
    data.extend(f'xref\n0 {len(objects)+1}\n0000000000 65535 f \n'.encode())
    for off in offsets:data.extend(f'{off:010d} 00000 n \n'.encode())
    data.extend(f'trailer\n<< /Size {len(objects)+1} /Root 1 0 R >>\nstartxref\n{start}\n%%EOF\n'.encode())
    return bytes(data)


def _chart(metric,samples):
    """Vector dot plot. Record order is categorical, never a continuous fit."""
    vals=[v for _,v in samples]
    lo,hi=min(vals),max(vals)
    pad=(hi-lo)*.08 if hi>lo else max(abs(lo)*.03,1e-8)
    lo-=pad
    hi+=pad
    head=_escape(_metric_name(metric))
    count=len(vals)
    out=[f'<svg xmlns="http://www.w3.org/2000/svg" width="800" height="340" viewBox="0 0 800 340" role="img"><title>{head}</title>',
         '<rect width="800" height="340" fill="white"/><g fill="#111" font-family="Arial,sans-serif" font-size="13">',
         f'<text x="112" y="24" font-size="16">{head}</text>',
         '<path d="M112 42H776V272H112Z" fill="none" stroke="#111"/>']
    for i in range(6):
        y=272-i*46
        v=lo+(hi-lo)*i/5
        out.append(f'<path d="M112 {y}h6 M776 {y}h-6" stroke="#111"/><text x="102" y="{y+4}" text-anchor="end">{v:.6g}</text>')
    for i,(tag,value) in enumerate(samples):
        x=112+664*(i+.5)/count
        y=272-230*(value-lo)/(hi-lo)
        out.append(f'<a href="../manuscript.html#{tag}"><circle cx="{x:.4f}" cy="{y:.4f}" r="3.6"><title>{tag} {_num(value)}</title></circle></a>')
        if i%max(1,math.ceil(count/9))==0:
            out.append(f'<text x="{x:.4f}" y="295" text-anchor="middle">{tag}</text>')
    out.append('<text x="444" y="325" text-anchor="middle">Calculation record</text></g></svg>')
    return '\n'.join(out)


def _tex_plot(samples,caption):
    """Keep vector plots in the article directly editable with plain LaTeX."""
    lo=min(v for _,v in samples)
    hi=max(v for _,v in samples)
    pad=.08*(hi-lo) if hi>lo else max(abs(lo)*.03,1e-8)
    lo-=pad
    hi+=pad
    rows=[r'\begin{figure}[htbp]\centering\setlength{\unitlength}{1pt}',
          r'\begin{picture}(388,156)\scriptsize',
          r'\put(66,22){\framebox(314,126){}}']
    for i in range(5):
        y=22+31.5*i
        rows.append(r'\put(62,'+str(y)+r'){\makebox(0,0)[r]{'+format(lo+(hi-lo)*i/4,'.6g')+'}}')
        rows.append(r'\put(66,'+str(y)+r'){\line(1,0){3}}')
    for i,(tag,value) in enumerate(samples):
        x=66+314*(i+.5)/len(samples)
        y=22+126*(value-lo)/(hi-lo)
        rows.append(r'\put('+f'{x:.3f},{y:.3f}'+r'){\circle*{3.5}}')
        if i%max(1,math.ceil(len(samples)/8))==0:
            rows.append(r'\put('+f'{x:.3f},10'+r'){\makebox(0,0){'+tag+'}}')
    rows.extend([r'\end{picture}',r'\caption{'+_tex(caption)+'}',r'\end{figure}'])
    return '\n'.join(rows)+'\n'


def _environment(rows):
    packages={}
    for row in rows:
        versions=row.get('versions')
        if not isinstance(versions,dict):continue
        for key,val in versions.items():
            name=key.lower()
            if val and name in ('python','numpy','scipy','pyscf','h5py','mpi4py','ase','qiskit','qiskit-aer','pandas','matplotlib'):
                packages.setdefault(name,set()).add(str(val))
    lines=['# Observed compatible version strings. Inspect provenance.json for conflicting versions.',
           'name: aether-study','channels:','  - conda-forge','dependencies:']
    packages.setdefault('python',{platform.python_version()})
    for name,versions in sorted(packages.items()):
        if len(versions)==1 and re.fullmatch(r'\d+(?:\.\d+){1,3}',next(iter(versions))):
            lines.append(f'  - {name}={next(iter(versions))}')
        else:
            lines.append(f'  - {name}  # inspect per-record versions before replay')
    return '\n'.join(lines)+'\n'


_STUDY_REPLAY = """# Rerun complete Study jobs locally. Use an isolated installation of Aether.
import hashlib
import json
import math
from pathlib import Path
from aether_research import Study

folder = Path(__file__).resolve().parent
raw = (folder / 'provenance.json').read_bytes()
if hashlib.sha256(raw).hexdigest() != (folder / 'provenance.sha256').read_text().split()[0]:
    raise SystemExit('Changed replay manifest')
manifest = json.loads(raw)
policy = manifest['studyReplay']
limits = policy['absoluteTolerances']
refs = [r for r in manifest['records'] if r['status'] == 'complete']
if not refs:
    raise SystemExit('No completed calculation to replay')
if not limits:
    print('No absolute replay tolerances registered. Numerical differences are descriptive only.')
study = Study(manifest['title']+' / replication', root=folder.parent/'replication',
              timeout=policy['timeoutSeconds'])
failed = False
for row in refs:
    path = (folder / row['input']).resolve()
    if folder not in path.parents:
        raise SystemExit('Invalid input path')
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != manifest['files'][row['input']]:
        raise SystemExit('Changed input ' + row['input'])
    ref = row['metadata']
    run = study.run(json.loads(data), force=True)
    expected, actual = ref['metrics'], run['metrics']
    diff = {k:actual[k]-v for k,v in expected.items() if k in actual}
    exceeded = {k:limits[k] for k,v in diff.items() if k in limits and abs(v)>limits[k]}
    changed = sorted(set(actual) ^ set(expected))
    invalid = any(not math.isfinite(v) for v in diff.values())
    print(row['id'],run['id'],run['status'],run['error'],'version match',run['versions']==ref['versions'],
          'deltas',diff,'changed metrics',changed,'exceeded absolute tolerances',exceeded)
    failed |= run['status']!='complete' or invalid or bool(changed or exceeded)
if failed:
    raise SystemExit('Replay failed. Inspect status, metrics and absolute tolerances.')
"""


_REPLAY = """# Standalone validation only. An engine-specific replay was not supplied.
import hashlib
import json
from pathlib import Path
root = Path(__file__).resolve().parent
manifest = json.loads((root / 'provenance.json').read_text(encoding='utf-8'))
for name, digest in manifest['files'].items():
    path = (root/name).resolve()
    if root not in path.parents or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit('Missing or changed file ' + name)
for row in manifest['records']:
    result = json.loads((root/row['output']).read_text(encoding='utf-8'))
    if row['shift']['recomputedMeV'] is not None:
        shift = 1000*(result['D']['gapEV']-result['H']['gapEV'])
        print(row['tag'], shift, 'meV', row['shift']['check'])
print('File integrity and derived metrics only. No electronic structure engine was run.')
"""


def _bundle_number(entry):
    match=re.fullmatch(r'publication(?:-(\d{3,}))?',entry.name)
    if not match or entry.is_symlink() or not entry.is_dir():return 0
    return int(match.group(1) or '1')


def _latest(parent):
    candidates=[(_bundle_number(p),p) for p in parent.iterdir()]
    return max(candidates,default=(0,None),key=lambda pair:pair[0])


def audit(directory, *, records=None, convergence=None):
    """Compare local output files with the latest manifest, optionally with live source data."""
    root=Path(directory).resolve()
    if not (root/'provenance.json').is_file() and not _bundle_number(root):
        n,path=_latest(root)
        if n:root=path
    result=dict(directory=str(root),verified=[],changed=[],missing=[],unexpected=[],ok=False)
    try:
        index=root/'provenance.json'
        if index.is_symlink() or not index.is_file():
            result['missing'].append(index.name)
            return result
        proof=root/'provenance.sha256'
        if not proof.is_file() or proof.is_symlink():
            result['missing'].append(proof.name)
        elif proof.read_text(encoding='utf-8')!=_hash(index)+'  provenance.json\n':
            result['changed'].append(index.name)
        else:
            result['verified'].append(index.name)
        data=json.loads(index.read_text(encoding='utf-8'))
        files=data['files']
        if data['format']!='aether.publication.v1' or not isinstance(files,dict) or not files:
            raise ValueError('Malformed provenance')
        actual={p.relative_to(root).as_posix():p for p in root.rglob('*') if p.is_file() or p.is_symlink()}
        for name,digest in sorted(files.items()):
            path=actual.get(name)
            if path is None:
                result['missing'].append(name)
            elif path.is_symlink() or root not in path.resolve().parents or _hash(path)!=digest:
                result['changed'].append(name)
            else:
                result['verified'].append(name)
        result['unexpected']=sorted(set(actual)-set(files)-{'provenance.json','provenance.sha256'})
        for value,key in ((records,'records'),(convergence,'convergence')):
            if value is not None and _digest(list(value))!=data['sources'][key]:
                result['changed'].append('study/'+key)
        result['ok']=not any(result[k] for k in ('missing','changed','unexpected'))
    except (OSError,ValueError,TypeError,KeyError) as exc:
        result['error']=str(exc)
    return result


_STYLE="""*{box-sizing:border-box}body{margin:0 auto;padding:42px 6% 80px;max-width:1180px;color:#172125;
font:16px/1.6 system-ui,sans-serif}h1,h2,h3{line-height:1.15}h1,h2{font-family:Georgia,serif;font-weight:400}
h1{font-size:clamp(36px,6vw,66px);margin:18px 0 28px}h2{font-size:31px;border-top:1px solid #b2c5c7;
margin-top:42px;padding-top:22px}p{max-width:84ch}a{color:#005c62;text-underline-offset:3px}
nav,.kicker{color:#1f5b5e;font-weight:600;letter-spacing:.04em}nav{display:flex;flex-wrap:wrap;gap:8px 20px}nav a{white-space:nowrap} .lead{font-size:17px}.lead b{font-size:26px;font-variant-numeric:tabular-nums} :target{scroll-margin:20px;background:#fff9de}
table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:14px}
th,td{text-align:left;padding:10px 12px;border-bottom:1px solid #e0e6e5;vertical-align:top}
th,aside{background:#edf4f3}aside{padding:18px 24px}figure{margin:24px 0;break-inside:avoid}
img{max-width:100%;height:auto}details{padding:14px 0;border-bottom:1px solid #ced8d7}
summary{cursor:pointer;font-weight:600}pre{white-space:pre-wrap}main{overflow-wrap:anywhere}
.scroll{overflow:auto}figcaption,small{font-size:14px;color:#4a5e60}@media print{body{padding:0}nav{display:none}}"""


def _link(path,label):
    return f'<a href="{html.escape(path,quote=True)}">{_escape(label)}</a>'


def _table(columns,values):
    return ('<div class="scroll"><table><thead><tr>'+''.join(f'<th>{_escape(k)}</th>' for k in columns)+
            '</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{x}</td>' for x in row)+'</tr>' for row in values)+
            '</tbody></table></div>')


def _write_bundle(root,title,records,convergence,replay,policy=None):
    for folder in ('inputs','outputs','figures','structures','tables','convergence','failed_calculations'):
        (root/folder).mkdir()
    def write(name,content):
        data=content if isinstance(content,bytes) else content.encode('utf-8')
        (root/name).write_bytes(data)
    now=datetime.now(timezone.utc).isoformat()
    manifest=dict(format='aether.publication.v1',title=title,created=now,records=[],
                  sources=dict(records=_digest(records),convergence=_digest(convergence)),
                  exporter=dict(python=sys.version.split()[0],platform=platform.system(),machine=platform.machine()),
                  replay='provided' if replay else 'verification-only')
    if policy is not None:
        manifest['studyReplay']=policy
    ids={}
    failures=[]
    evidence=[]
    traces=[]
    figures={}
    metric_sources={}
    for r in records:
        for k in (r.get('metrics') or {}):metric_sources.setdefault(k,set()).add(str(r.get('method') or 'Unknown'))
    observations=[['record','id','metric','value','status','output']]
    methods=[]
    si=[]
    tex_reports=[]
    labels=['record','id','status','method','HgapEV','DgapEV','reportedMeV','recomputedMeV','check']
    rows=[labels]
    has_neo=False
    formula='D minus H gap shift in meV = 1000 × (D gap in eV − H gap in eV).'
    for i,row in enumerate(records,1):
        tag=f'R{i:04d}'
        ident=row['id']
        status=row['status']
        if not isinstance(ident,(int,str)) or str(ident) in ids:
            raise ValueError('Expected unique record IDs')
        if status not in ('complete','failed','excluded','pending','running'):
            raise ValueError(f'Unexpected record status for {tag}')
        ids[str(ident)]=tag
        method=str(row.get('method') or 'Unspecified method')
        job=row.get('input')
        result=row.get('result')
        res=result if isinstance(result,dict) else {}
        metrics=row.get('metrics') or {}
        if not isinstance(metrics,dict):raise ValueError(f'Expected metrics for {tag}')
        source=f'inputs/{tag}.json'
        output=f'outputs/{tag}.json'
        write(source,_json(job))
        write(output,_json(result))
        write(f'structures/{tag}.json',_json(job))
        structure=_structure(job)
        if structure:write(f'structures/{tag}.xyz',structure)
        links=[_link(source,'Input'),_link(output,'Output'),_link(f'structures/{tag}.'+('xyz' if structure else 'json'),'Structure source')]
        parts={}
        for isotope in ('clamped','H','D'):
            if isinstance(res.get(isotope),dict):
                file=f'outputs/{tag}-{isotope}.json'
                write(file,_json(res[isotope]))
                parts[isotope]=file
                links.append(_link(file,isotope))
        shift=_check_shift(row)
        has_neo=has_neo or res.get('kind')=='periodicNEO' or 'periodicneo' in method.lower()
        info=dict(tag=tag,id=ident,input=source,output=output,parts=parts,shift=shift,
                  method=method,status=status,metadata={k:v for k,v in row.items() if k not in ('input','result')})
        manifest['records'].append(info)
        keys=('HgapEV','DgapEV','reportedMeV','recomputedMeV','check')
        rows.append([tag,ident,status,method]+[shift[k] for k in keys])
        cells=[_escape(_num(shift[k])) for k in keys]
        for col,isotope in enumerate(('H','D')):
            if isotope in parts:
                cells[col]=_link(parts[isotope],_num(shift[keys[col]]))
        if shift['recomputedMeV'] is not None:
            if _finite(shift.get('reportedMeV')):cells[2]=_link(output,_num(shift['reportedMeV']))
            cells[3]=_link('#formula-'+tag,_num(shift['recomputedMeV']))
        evidence.append([f'<a href="#{tag}">{tag}</a>',_escape(method),_escape(status)]+cells)
        reported=dict(metrics)
        if shift['recomputedMeV'] is not None:
            reported.setdefault('deltaGapMeV',shift['recomputedMeV'])
        included=status=='complete' and res.get('converged') is not False
        for metric,value in reported.items():
            observations.append([tag,ident,metric,value,status,output])
            if included and _finite(value) and not (metric=='deltaGapMeV' and shift['check'] in ('mismatch','missing operands')):
                name=(method+' / '+metric) if len(metric_sources.get(metric,()))>1 else metric
                figures.setdefault(name,[]).append((tag,value))
        if not included:
            name=f'failed_calculations/{tag}.json'
            write(name,_json(row))
            error=row.get('error') or ('Calculation in progress' if status in ('pending','running') else 'No reason recorded')
            failures.append([tag,ident,status,error,name])
            links.append(_link(name,'Archive'))
        details=_settings(job,res)
        methods.append((tag,method,details))
        description=', '.join(f'{_metric_name(k)} = {_num(v)}' for k,v in reported.items())
        warnings=res.get('warnings') or []
        if isinstance(warnings,str):warnings=[warnings]
        notices=[str(w) for w in warnings]
        if res.get('physicalConvergence'):
            notices.insert(0,'Physical convergence is '+str(res['physicalConvergence'])+'.')
        if not included:notices.insert(0,'Omitted from figures. '+str(error))
        if shift['check'] in ('mismatch','missing operands'):
            notices.insert(0,'Gap shift withheld from figures. Check both source gaps and the sign convention.')
        equation=''
        if shift['recomputedMeV'] is not None:
            equation=(f'<p id="formula-{tag}">1000 × ('+_link(parts['D'],str(shift['DgapEV']))+
                      ' − '+_link(parts['H'],str(shift['HgapEV']))+') = '+
                      _escape(_num(shift['recomputedMeV']))+' meV</p>')
        traces.append(f'<section id="{tag}"><h3>{tag} · {_escape(ident)}</h3><p>{" &nbsp; ".join(links)}</p>'
                      f'<p>{_escape(method)} · {_escape(status)}</p><p>{_escape(details)}</p>'
                      f'<p>{_escape(description)}</p>' + equation+''.join(f'<p>{_escape(w)}</p>' for w in notices)+
                      f'<details><summary>Record information</summary><pre>{html.escape(_json(info["metadata"]))}</pre></details></section>')
        si.extend([('head',tag+'  /  '+method),('body','Record '+str(ident)+'  |  '+status),
                   ('body',details),('body',description),('code',source+'    '+output)])
        if parts:si.append(('code','  '.join(parts.values())))
        if shift['check']!='not applicable':
            si.append(('body','H gap (eV) '+_num(shift['HgapEV'])+', D gap (eV) '+_num(shift['DgapEV'])+
                        ', shift (meV) '+_num(shift['recomputedMeV'])+', check '+shift['check']))
        si.extend(('body',w) for w in notices)
        si.extend([('code','Input SHA-256 '+_hash(root/source)),('code','Output SHA-256 '+_hash(root/output))])
        tex_reports.append(r'\paragraph{'+tag+'} '+_tex(method)+' ('+_tex(status)+'). '+
                           _tex(description)+' '+_tex(' '.join(notices))+r' \url{'+output+'}')
    write('tables/records.csv',_csv(rows))
    write('tables/metrics.csv',_csv(observations))
    write('failed_calculations/index.csv',_csv([['record','id','status','error','archive']]+failures))
    write('convergence/assessments.json',_json(convergence))
    write('environment.yml',_environment(records))
    write('reproduce.py',replay or _REPLAY)
    checks=[]
    check_rows=[['axis','metric','span','tolerance','status','record_ids','review']]
    check_notes=[]
    for i,c in enumerate(convergence,1):
        keys=('axis','metric','span','tolerance','status')
        values=[_num(c.get(k)) for k in keys]
        linked=[]
        issues=[]
        record_ids=c.get('ids') or []
        if not record_ids:issues.append('no source records')
        for ident in record_ids:
            tag=ids.get(str(ident))
            if tag:
                linked.append(_link('#'+tag,tag))
                item=manifest['records'][int(tag[1:])-1]
                if item['status']!='complete':issues.append(tag+' '+item['status'])
                if c.get('metric')=='deltaGapMeV' and item['shift']['check'] in ('mismatch','missing operands'):
                    issues.append(tag+' shift unverified')
            else:
                issues.append('unknown record '+str(ident))
                linked.append(_escape(ident))
        if _finite(c.get('span')) and _finite(c.get('tolerance')) and c['span']>c['tolerance']:
            issues.append('span exceeds tolerance')
        review=', '.join(issues)
        check_rows.append([c.get(k) for k in keys]+[json.dumps(record_ids,ensure_ascii=False),review])
        checks.append([_escape(v) for v in values]+[' '.join(linked),_escape(review)])
        check_notes.append(f'{values[0]} / {values[1]}. Span {values[2]}, tolerance {values[3]}, status {values[4]}. '+
                           'Records '+', '.join(ids.get(str(v),str(v)) for v in record_ids)+'. '+review)
    write('convergence/assessments.csv',_csv(check_rows))
    manifest['convergence']=convergence
    total=len(records)
    details=f'This study contains {total} calculation records. The archive retains {len(failures)} failed, excluded or unfinished runs.'
    if convergence:
        details+=f' Numerical controls assessed · {len(convergence)}.'
    else:
        details+=' Numerical convergence has not been assessed.'
    unresolved=sum(1 for row in records if isinstance(row.get('result'),dict) and
                   row['result'].get('physicalConvergence')=='unresolved')
    if unresolved:
        details+=f' Physical convergence remains unresolved in {unresolved} records.'
    caution=('The reported spans describe the sampled settings only. Investigate unresolved checks, '+
             'model assumptions and experimental comparability before drawing physical conclusions.')
    shift_title='Isotope gap shift'
    show_shift=any(r['shift']['check']!='not applicable' for r in manifest['records'])
    html_figs=[]
    tex_figs=[]
    manifest['figures']=[]
    for i,(name,samples) in enumerate(sorted(figures.items()),1):
        slug=f'metric-{i:03d}'
        svg=f'figures/{slug}.svg'
        table=f'tables/{slug}.csv'
        write(svg,_chart(name,samples))
        write(table,_csv([['record',name,'output']]+[[tag,v,f'outputs/{tag}.json'] for tag,v in samples]))
        refs=[tag for tag,_ in samples]
        label=_metric_name(name)
        values=[v for _,v in samples]
        message=f'{label} ranges from {_num(min(values))} to {_num(max(values))} across {len(samples)} records.' if len(samples)>1 else f'{label} is {_num(values[0])} for {refs[0]}.'
        vector=f'figures/{slug}.tex'
        write(vector,_tex_plot(samples,message))
        tex_figs.append(r'\input{'+vector+'}')
        html_figs.append(f'<figure id="{slug}"><img src="{svg}" alt="{_escape(message)}"><figcaption>Figure {i}. {_escape(message)} '+
                         _link(svg,'Vector figure')+' · '+_link(table,'Source data')+'</figcaption><details><summary>Source calculations</summary>'+
                         ' '.join(_link('#'+key,key) for key in refs)+'</details></figure>')
        manifest['figures'].append(dict(path=svg,tex=vector,data=table,metric=name,records=refs))
    assessed=[c for c in convergence if c.get('status') in ('refine','incomplete')]
    if assessed:
        results=('This control requires further calculations.' if len(convergence)==1 else
                 'Further calculations are required for '+str(len(assessed))+' of '+str(len(convergence))+' controls.')
    elif convergence and all(c.get('status')=='within-sampled-tolerance' for c in convergence):
        results='All sampled spreads meet the stated tolerances. The tests cover only the settings examined.'
    elif figures:
        results='The recorded values are descriptive. No overall tolerance has been established.'
    else:
        results='No eligible numerical observations are available for figures.'
    lead=''
    if convergence:
        first=(assessed or convergence)[0]
        if _finite(first.get('span')):
            metric=str(first.get('metric') or 'Observable')
            axis=str(first.get('axis') or 'control')
            if metric=='deltaGapMeV':
                title_metric='D − H gap shift'
                axis='k-point sampling' if axis=='bands.mesh' else axis
                span=format(first['span'],'.6g')+' meV'
                tol=_num(first['tolerance'])+' meV' if _finite(first.get('tolerance')) else None
            else:
                title_metric=_metric_name(metric)
                span=_num(first['span'])
                tol=_num(first.get('tolerance')) if _finite(first.get('tolerance')) else None
            lead='<p class="lead">'+_escape(title_metric)+' · '+_escape(axis)+'<br><b>'+_link('#controls',span)+'</b> sampled range'
            lead+=(' &nbsp; / &nbsp; '+_escape(tol)+' tolerance' if tol else '')+'</p>'
            results+=' '+title_metric+' varied by '+span+' across settings of '+axis+'.'
            if metric=='deltaGapMeV':
                values=[r['metrics'][metric] for r in records if r['id'] in first.get('ids',[]) and
                        r.get('status')=='complete' and _finite((r.get('metrics') or {}).get(metric))]
                if values and min(values)<0<max(values):
                    results+=' The isotope shift changes sign. These data do not establish which isotope has the larger gap.'
    if show_shift:
        mismatches=sum(r['shift']['check'] in ('mismatch','missing operands') for r in manifest['records'])
        if mismatches:results+=' Review the source arithmetic for '+str(mismatches)+' reported shifts.'
    overview=[]
    for i,(name,samples) in enumerate(sorted(figures.items()),1):
        col=[]
        for tag,v in samples:
            href=('#formula-'+tag) if name=='deltaGapMeV' and manifest['records'][int(tag[1:])-1]['shift']['recomputedMeV'] is not None else '#'+tag
            col.append(_link(href,tag+' · '+_num(v)))
        overview.append([_link(f'#metric-{i:03d}',_metric_name(name)),' &nbsp; '.join(col),
                         _link(f'tables/metric-{i:03d}.csv','CSV')])
    si_head=[('title',title),('head','Study design'),('body',details),('body',caution)]
    if show_shift:si_head.append(('body',formula))
    si_head.extend([('head','Results'),('body',results),('head','Numerical convergence')])
    si_head.extend(('body',note) for note in check_notes or ['No assessments supplied.'])
    si_head.extend([('head','Reproducibility'),('body','Review environment.yml and the exact per-record software versions in provenance.json. '
                     'All paths are relative to the bundle. Script mode is '+manifest['replay']+'.'),
                    ('code','Source SHA-256 '+manifest['sources']['records'])])
    si_head.extend([('head','Software citation'),('body',CITATION['text'])])
    write('supporting_information.pdf',_pdf(si_head+si))
    write('computational_details.tex','\n'.join(
        r'\paragraph{'+tag+'} '+_tex(method)+'. '+_tex(settings)+r' \url{inputs/'+tag+'.json}'
        for tag,method,settings in methods)+'\n')
    refs=['@misc{AetherStudy,\n  key = {Aether},\n  title = {{Aether} computational study archive},\n  note = {See provenance.json for data and software versions}\n}']
    if has_neo:
        refs.append('@misc{PeriodicNEO,\n  key = {Xu},\n  title = {Periodic nuclear-electronic orbital method},\n  doi = {10.1063/5.0088427},\n  howpublished = {https://doi.org/10.1063/5.0088427},\n  note = {Background reference. Review bibliographic metadata before submission}\n}')
    if any((row.get('versions') or {}).get('pyscf') for row in records if isinstance(row.get('versions'),dict)):
        refs.append('@misc{PySCF,\n  key = {PySCF},\n  title = {{PySCF}},\n  howpublished = {https://pyscf.org/},\n  note = {Software. See per-record versions in provenance.json}\n}')
    refs.insert(0,CITATION['bib'].strip())
    write('CITATION.cff',CITATION['cff'])
    write('Aether.ris',CITATION['ris'])
    write('references.bib','\n\n'.join(refs)+'\n')
    manuscript=[r'\documentclass[11pt]{article}',r'\usepackage[T1]{fontenc}',r'\usepackage[margin=1in]{geometry}',
                r'\usepackage[hidelinks]{hyperref}',r'\setlength\emergencystretch{3em}',
                r'\title{'+_tex(title)+'}',r'\author{Computational study draft}',r'\date{}',r'\begin{document}',
                r'\maketitle',r'\begin{abstract}',_tex(details),r'\end{abstract}',
                r'\section{Observables}']
    if show_shift:
        manuscript.append(r'\[\Delta E_g\,(\mathrm{meV})=1000\left[E_g(\mathrm{D})-E_g(\mathrm{H})\right]\quad (E_g\ \mathrm{in\ eV}).\]')
    manuscript.extend([_tex(results),*tex_figs,r'\section{Computational details}',
                       r'Calculations used Aether~\cite{'+','.join(CITATION['keys'])+'}.',r'\input{computational_details.tex}',
                       r'\section{Convergence and limitations}',_tex(caution)])
    manuscript.extend(_tex(note)+r'\par' for note in check_notes)
    manuscript.extend([r'\section{Record-level evidence}',*tex_reports,
                       r'\section{Data availability}',r'The accompanying archive contains exact inputs, numerical outputs, figures and the failure register. See \url{provenance.json}.',
                       r'\nocite{*}\bibliographystyle{plain}\bibliography{references}',r'\end{document}'])
    write('manuscript.tex','\n'.join(manuscript)+'\n')
    text=(root/'manuscript.tex').read_text(encoding='utf8')
    bibliography=(root/'references.bib').read_text(encoding='utf8')
    if not CITATION['keys'] or r'\cite{'+','.join(CITATION['keys'])+'}' not in text or any(
            len(re.findall(r'(?m)^@\w+\{'+re.escape(key)+',',bibliography))!=1 for key in CITATION['keys']):
        raise ValueError('Missing or ambiguous Aether manuscript citation')
    header=['Record','Method','Status','H (eV)','D (eV)','Reported (meV)','From gaps (meV)','Check']
    if show_shift:
        evidence=[v for v in evidence if v[-1]!='not applicable']
    else:
        header=header[:3]
        evidence=[v[:3] for v in evidence]
    links=[('supporting_information.pdf','Supporting information'),('manuscript.tex','LaTeX source'),
           ('references.bib','References'),('tables/records.csv','Records'),('tables/metrics.csv','Metrics'),
           ('convergence/assessments.csv','Convergence'),('failed_calculations/index.csv','Failures'),
           ('environment.yml','Environment'),('reproduce.py','Replay script'),('provenance.json','Provenance')]
    article=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
             '<title>'+_escape(title)+'</title><style>'+_STYLE+'</style><body><main>',
             '<div class="kicker">AETHER &nbsp; / &nbsp; COMPUTATIONAL STUDY &nbsp; / &nbsp; DRAFT</div>',
             '<h1>'+_escape(title)+'</h1>','<p>'+_escape(details)+'</p>',
             '<nav>'+' '.join(_link(f,l) for f,l in links)+'</nav>',
             '<h2>Results</h2>',lead,'<p>'+_escape(results)+'</p>',
             '<aside><strong>'+shift_title+'</strong><br>'+formula+'</aside>' if show_shift else '',
             _table(header,evidence),'<h2 id="controls">Convergence and limitations</h2>',
             '<p>'+caution+'</p>',_table(['Axis','Metric','Span','Tolerance','Status','Sources','Review'],checks) if checks else '<p>Not assessed.</p>',
             '<h2>Reported values</h2><p>Select a value to see its calculation or a quantity to see its figure.</p>',
             _table(['Quantity','Source record and value','Data'],overview),*html_figs,
             '<h2>Computational details</h2><p>Each record links to its original files. The script mode is '+manifest['replay']+'.</p>',*traces,
             '<h2>References</h2><p>'+html.escape(CITATION['text']).replace('\n\n','</p><p>')+'</p><p>'+
             ' · '.join([_link('references.bib','Bibliographic records'),_link('Aether.ris','RIS'),_link('CITATION.cff','CFF')])+'</p>']
    if has_neo:
        article.append('<p>'+_link('https://doi.org/10.1063/5.0088427','Background on periodic NEO')+'</p>')
    write('manuscript.html','\n'.join(article+['</main></body></html>']))
    manifest['files']={p.relative_to(root).as_posix():_hash(p) for p in sorted(root.rglob('*')) if p.is_file()}
    write('provenance.json',_json(manifest))
    write('provenance.sha256',_hash(root/'provenance.json')+'  provenance.json\n')
    return manifest


def export(directory, title, records, convergence, *, replay=None, study_timeout=None, replay_tolerances=None):
    """Create an immutable-by-convention revision. Never execute supplied replay text."""
    root=Path(directory).resolve()
    root.mkdir(parents=True,exist_ok=True)
    records,convergence=list(records),list(convergence)
    if replay is not None and not isinstance(replay,str):raise TypeError('Expected script text')
    policy=None
    if study_timeout is not None:
        if replay is not None or type(study_timeout)!=int or study_timeout<=0:
            raise ValueError('Use either a custom script or a positive Study replay timeout')
        if replay_tolerances is not None:
            available={k for row in records if row['status']=='complete' for k in row['metrics']}
            if not isinstance(replay_tolerances,dict) or not replay_tolerances or any(
                    not isinstance(k,str) or k not in available or not _finite(v) or v<0
                    for k,v in replay_tolerances.items()):
                raise ValueError('Use finite nonnegative absolute replay tolerances for completed metrics')
        policy=dict(timeoutSeconds=study_timeout,absoluteTolerances=dict(replay_tolerances or {}))
        replay=_STUDY_REPLAY
    elif replay_tolerances is not None:
        raise ValueError('Absolute tolerances require a Study replay')
    with tempfile.TemporaryDirectory(prefix='.publication-',dir=root) as folder:
        stage=Path(folder)/'archive'
        stage.mkdir()
        data=_write_bundle(stage,str(title),records,convergence,replay,policy)
        check=audit(stage)
        if not check['ok']:raise ValueError('Publication staging failed its integrity check')
        while True:
            n=_latest(root)[0]+1
            target=root/('publication' if n==1 else f'publication-{n:03d}')
            if target.exists() or target.is_symlink():raise FileExistsError(target)
            try:
                stage.rename(target)
                break
            except FileExistsError:
                if not target.is_dir():raise
    return dict(directory=str(target),files=len(data['files'])+2,
                manifest=str(target/'provenance.json'),manuscript=str(target/'manuscript.html'),
                records=len(records),figures=len(data['figures']),replay=data['replay'])

