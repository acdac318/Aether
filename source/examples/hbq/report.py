"""Self-contained plots and CSV exports from the measured trajectories."""
import csv,json,math
from pathlib import Path
w=Path(__file__).resolve().parent
def read(rel):
    return json.loads((w/rel).read_bytes())

results={}
lines=[]
for k in ('hybrid','pbe'):
    trajectories=read(k+'-traces.json')
    results[k]=dict(summary=read(k+'-result.json'),controls=read(k+'-controls.json'))
    for label,a in trajectories.items():
        lines.extend([[k,label,*r] for r in a['trace']])
        results[k][label]=[[round(x,10) for x in r] for r in a['trace']]
with (w/'hbq.csv').open('w',newline='') as out:
    writer=csv.writer(out)
    writer.writerow(['method','isotope',*trajectories['H']['columns']])
    writer.writerows(lines)
boot=read('hybrid-bootstrap.json')
timing=read('timing-hybrid.json')
model=read('hybrid-electronic.json')
atom=model['species']
points=[(round(145+31*x,2),round(136-31*y,2)) for x,y,z in model['xyzA']]
molecule=[]
for i,(x,y) in enumerate(points):
    for j,(u,v) in enumerate(points[:i]):
        if (i,j)!=(23,6) and math.hypot(x-u,y-v)<51:
            molecule.append(f'<path d="M{x} {y} L{u} {v}" stroke="currentColor" stroke-width="2"/>')
x,y=points[6]
u,v=points[-1]
molecule.append(f'<path d="M{x} {y} L{u} {v}" stroke="currentColor" stroke-dasharray="3 3"/>')
for i,(x,y) in enumerate(points):
    r=10 if i in (6,14,23) else 3 if atom[i]=='H' else 5
    fill={6:'#3263ca',14:'#d54743',23:'#904fc6'}.get(i,'currentColor')
    molecule.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}"/>')
    if i in (6,14,23):
        molecule.append(f'<text x="{x}" y="{y+4}" fill="white" font-size="12" text-anchor="middle">{atom[i]}</text>')
template=(w/'report-template.html').read_text(encoding='utf8')
content=template.replace('@@MOLECULE@@',''.join(molecule)).replace('@@DATA@@',json.dumps(results,separators=(',',':'),allow_nan=False))
for key in ['esipt','vibrationalPulse']:
    r=timing[key]
    content=content.replace('@@'+key+'@@',f'{r["reference"]:.3f} → {r["fast"]:.3f} 秒　{r["speedup"]:.2f} 倍')
(w/'hbq.html').write_text(content,encoding='utf8')
