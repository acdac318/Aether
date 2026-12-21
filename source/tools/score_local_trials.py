"""Score all matched trials after the preregistered offline run. No partial leaderboard."""
from pathlib import Path
import json,re,math,hashlib,statistics,runpy,sys
def sha(x):return hashlib.sha256(x).hexdigest()
def parse(text):
    # llama-completion prints an end-of-generation marker outside the generated tokens.
    s=text.strip().removesuffix('[end of text]').strip()
    m=re.fullmatch(r'\x60{3}(?:json)?\s*(.*?)\s*\x60{3}',s,re.S)
    if m:s=m[1]
    def unique(pairs):
        if len(dict(pairs))!=len(pairs):raise ValueError('duplicate key')
        return dict(pairs)
    try:
        a=json.loads(s,object_pairs_hook=unique)
        return a if isinstance(a,dict) else {}
    except ValueError:return {}
def score(w):
    def load(p):return json.loads((w/p).read_bytes())
    plan=load('protocol.json')
    cases=load('cases.json')
    refs=load('verifier.json')
    for name in ('cases','verifier'):
        if sha((w/(name+'.json')).read_bytes())!=plan[name]:raise ValueError('Trial definition changed')
    if len(set(plan['seeds']))<2 or len(set(plan['seeds']))!=len(plan['seeds']):raise ValueError('Need independent paired seeds')
    expected={f'{s}-{k}-{arm}.json' for s in plan['seeds'] for k in cases for arm in plan['arms']}
    if expected!={p.name for p in (w/'trials').glob('*.json')}:raise ValueError('Missing or unexpected trial files')
    rows=[]
    binaries=set()
    for seed in plan['seeds']:
        for task,c in cases.items():
            selector,truth,tol,scope=refs[task]
            for arm in plan['arms']:
                path=f'trials/{seed}-{task}-{arm}.json'
                run=load(path)
                if run['protocol']!=sha((w/'protocol.json').read_bytes()) or (run['seed'],run['task'],run['arm'])!=(seed,task,arm):
                    raise ValueError('Mismatched trial identity')
                turns=run['turns']
                if len(turns)!=2 or run['failure']:raise ValueError('Incomplete recording. Preserve failures, do not infer token counts.')
                choice=turns[0]['reply'].strip().removesuffix('[end of text]').strip().lower()
                if plan.get('mode')=='live-orca':
                    info=run.get('evidence',{})
                    if info:
                        binaries.add(info['engine']['binarySHA256'])
                        if ('+skills' in arm)!=bool(info.get('scriptSHA256')):raise ValueError('Unexpected analysis route')
                        if not info.get('deck') or not info.get('outputSHA256'):raise ValueError('Missing solver evidence')
                    if plan.get('structured') and (not info or choice!=info['action']):raise ValueError('Missing action receipt')
                answer=parse(turns[1]['reply'])
                x=answer.get('value')
                v=x if type(x) in (float,int) and math.isfinite(x) and answer.get('unit')==c['unit'] else None
                numerical=v is not None and abs(v-truth)<=tol
                interpretation=answer.get('yes') is scope
                ok=choice==selector and numerical and interpretation
                ctrl={k:plan[k] for k in ('model','version','hardware','budget','network','timeout','verifier')}
                raw={k:c[k] for k in ('question','unit','raw')}
                rows.append(dict(**ctrl,arm=arm,seed=seed,task=task,inputSHA256=sha(json.dumps(raw,sort_keys=True).encode()),
                    reference=truth,unit=c['unit'],value=v,tolerance=tol,tokens=sum(t['evaluatedTokens'] for t in turns),
                    wallSeconds=run['wallSeconds'],cpuSeconds=run['cpuSeconds'],humanInterventions=0,
                    taskSuccess=int(ok),toolSelection=int(choice==selector),scientificAccuracy=int(interpretation),
                    numericPass=int(numerical),recovery=None,citationAccuracy=None,evidence=path,evidenceSHA256=sha((w/path).read_bytes()),reviewer='local deterministic rubric v1'))
    if len(binaries)>1:raise ValueError('Mixed ORCA builds')
    for r in rows:
        group=[p for p in rows if p['task']==r['task'] and p['arm']==r['arm']]
        r['reproducibility']=int(len(group)>1 and all(x['taskSuccess'] for x in group))
    per=runpy.run_path(str(Path(__file__).with_name('research_benchmark.py')))['compare'](rows)
    summary=[]
    for arm in plan['arms']:
        group=[r for r in rows if r['arm']==arm]
        summary.append(dict(arm=arm,n=len(group),**{k:sum(r[k] for r in group) for k in ('taskSuccess','toolSelection','numericPass','scientificAccuracy')},
            bothSeedsPassed=sum(r['reproducibility'] for r in group)//len(plan['seeds']),
            medianWall=statistics.median(r['wallSeconds'] for r in group),meanTokens=statistics.mean(r['tokens'] for r in group),
            cpuSeconds=sum(r['cpuSeconds'] for r in group)))
    (w/'scored.jsonl').write_text(''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows),encoding='utf8')
    (w/'scores.json').write_text(json.dumps(dict(summary=summary,perTask=per),allow_nan=False,indent=2),encoding='utf8')
    return summary
if __name__=='__main__':print(json.dumps(score(Path(sys.argv[1])),indent=2))
