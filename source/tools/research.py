"""JSON interface to the installed Aether Study API. No network by default."""
import argparse,json,sys,runpy
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def runtime(sdk):
    if not sdk and (root/'bridge/study_api.py').is_file():
        return runpy.run_path(str(root/'bridge/study_api.py'))
    if sdk and (root/'python/src/aether_research/study_api.py').is_file():
        return runpy.run_path(str(root/'python/src/aether_research/study_api.py'))
    from aether_research import study_api
    return vars(study_api)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['search','skill','local','solve','observable','reparse','crosscheck','reference','workflow','resume','audit','export','monitor','engines','repository','index','evidence','timing','budget','preflight','recover-scf','estimate','compare-isotopes'])
    p.add_argument('--profile',action='store_true')
    p.add_argument('--sdk',action='store_true',help='Use the Python SDK source and cache identity in this checkout')
    p.add_argument('--forecast',action='store_true')
    p.add_argument('--reuse-worker',action='store_true',help='Reuse one private CPU worker within this workflow')
    p.add_argument('--trace',action='store_true')
    p.add_argument('--replay-tolerances',type=json.loads,help='Absolute replay limits by metric, JSON object')
    p.add_argument('value',nargs='?',default='')
    p.add_argument('--title',default='Local research')
    p.add_argument('--root',type=Path,default=Path('.aether-studies'))
    p.add_argument('--max-new',type=int,default=0)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--timeout',type=int,default=1800)
    p.add_argument('--max-cores',type=int)
    p.add_argument('--max-memory-mb',type=int)
    p.add_argument('--network',action='store_true')
    a=p.parse_args()
    api=runtime(a.sdk)
    Study=api['Study']
    if a.action=='search':return Study.skills(a.value)
    if a.action=='skill':return Study.skills(key=a.value)
    if a.action in ('engines','repository','index','evidence'):
        return api['module']('research_sources')['inspect_source'](a.action,a.value,a.network)
    s=Study(a.title,a.root,timeout=a.timeout,profile=a.profile)
    if a.action=='recover-scf':return s.recover_scf(a.value,max_new=a.max_new)
    if a.action=='timing':return s.timing(trace=a.trace)
    if a.action=='budget' and not a.value:return s.budget()
    if a.action=='export':return str(s.export(**({'replay_tolerances':a.replay_tolerances} if a.replay_tolerances is not None else {})))
    if a.action=='reparse':return s.reparse(a.value,max_new=a.max_new)
    if a.action=='audit':return s.audit()
    if a.action=='monitor':return dict(jobs=list(s.monitor()),events=s.events())
    spec={'resume':a.value} if a.action=='resume' else json.loads(Path(a.value).read_bytes() if a.value and a.value!='-' else sys.stdin.buffer.read())
    if a.action=='budget':return s.budget(spec)
    if a.action=='compare-isotopes':
        return api['module']('study_isotopes')['compare'](s,**spec,max_new=a.max_new)
    if a.action=='estimate':return s.estimate(spec if isinstance(spec,list) else [spec],forecast=a.forecast)
    if a.action=='preflight':return s.preflight(spec if isinstance(spec,list) else [spec])
    if a.action=='solve':return s.solve(spec,max_new=a.max_new,workers=a.workers,max_cores=a.max_cores,max_memory_mb=a.max_memory_mb)
    if a.action=='observable':return s.observable(spec['id'],spec['spec'])
    if a.action=='local':
        if spec.get('kind') not in ('orca','psi4','isolatedSkill'):raise ValueError('Use orca, psi4 or isolatedSkill')
        if a.max_new not in (0,1):raise ValueError('For one local job choose --max-new 0 or 1')
        s._workflow_limits([dict(id='local',input=spec)],a.workers,a.max_cores,a.max_memory_mb)
        plan=s.plan([spec])
        if not a.max_new:return dict(state='planned',ids=plan.ids)
        s.resume(plan.ids,max_new=1,workers=a.workers,max_cores=a.max_cores,max_memory_mb=a.max_memory_mb)
        return plan.records[0]
    if a.action=='crosscheck':return s.crosscheck(spec,max_new=a.max_new,workers=a.workers,max_cores=a.max_cores,max_memory_mb=a.max_memory_mb)
    if a.action=='reference':return s.reference(spec)
    return s.workflow(spec,max_new=a.max_new,workers=a.workers,max_cores=a.max_cores,max_memory_mb=a.max_memory_mb,reuse_worker=a.reuse_worker)
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    sys.stderr.reconfigure(encoding='utf-8')
    def encode(x):return json.dumps(x,sort_keys=True,allow_nan=False,ensure_ascii=False,separators=(',',':'))
    try:print(encode(main()))
    except Exception as e:
        print(encode(dict(code='research-error',detail=str(e),recovery='Review the skill input and resource limits. Resume using the saved workflow ID.')),file=sys.stderr)
        raise SystemExit(2)
