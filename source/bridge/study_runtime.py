"""Durable local Study reservations and trace reduction. No computation or network."""
from datetime import datetime
import math
import json
import time

def read(c):
    row=c.execute("SELECT body FROM study_budget WHERE id=1").fetchone()
    return json.loads(row[0]) if row else None

def store(c,b):
    c.execute("INSERT OR REPLACE INTO study_budget(id,body) VALUES(1,?)",
              (json.dumps(b,allow_nan=False,separators=(',',':')),))

def configure(c,limits,cap):
    b=read(c)
    if limits is not None:
        if type(limits)!=dict or not limits:
            raise ValueError('Supply nonempty local budget limits')
        bounds={'wallSeconds','maxNew','maxRetries','maxCores','maxWorkers','memoryMB','cpuCoreSeconds',
                'reserveSeconds','allowPaid','allowRemote'}
        for k,v in limits.items():
            if k not in bounds:
                raise ValueError('Unsupported local limit: '+k)
            if k in ('allowPaid','allowRemote'):
                if v is not False:raise ValueError('Only offline, free local jobs are supported')
            elif type(v)!=int or v<(0 if k in ('maxRetries','maxNew','reserveSeconds') else 1) or v>2**53:
                raise ValueError('Invalid budget: '+k)
            elif k in ('maxWorkers','maxCores','memoryMB') and v>cap['maxMemoryMB' if k=='memoryMB' else k]:
                raise ValueError('Budget exceeds host or operator limit: '+k)
        if limits.get('reserveSeconds',0)>=limits.get('wallSeconds',math.inf):
            raise ValueError('Leave wall time for computation')
        if limits.get('reserveSeconds') and 'wallSeconds' not in limits:
            raise ValueError('A time reserve requires wallSeconds')
        if b and b['limits']!=limits:
            raise ValueError('Budget already fixed for this study. Use a new study for different limits.')
        if not b:
            if c.execute("SELECT 1 FROM jobs WHERE status='running' LIMIT 1").fetchone():
                raise ValueError('Wait for active jobs before setting a budget')
            b=dict(limits=limits,started=time.time(),starts=0,retries=0,coreSeconds=0.,leases={})
            store(c,b)
    if not b:return {'configured':False}
    return dict(configured=True,**b,remainingSeconds=max(0,b['started']+b['limits']['wallSeconds']-time.time())
                if 'wallSeconds' in b['limits'] else None)

def reserve(c,b,d,cores,ram,timeout):
    """Always called under the same immediate transaction as the job claim."""
    lim=b['limits']
    key=d['id']
    # A verified dead owner is settled by Study._claim before this point.
    if key in b['leases']:return False
    leases=b['leases'].values()
    retry=bool(d.get('retryOf') or d.get('interruptions'))
    if (b['starts']>=lim.get('maxNew',math.inf) or
        (retry and b['retries']>=lim.get('maxRetries',math.inf)) or
        len(leases)>=lim.get('maxWorkers',math.inf) or
        cores+sum(v['cores'] for v in leases)>lim.get('maxCores',math.inf) or
        ram+sum(v['memoryMB'] for v in leases)>lim.get('memoryMB',math.inf)):
        return False
    remaining=b['started']+lim.get('wallSeconds',math.inf)-time.time()-lim.get('reserveSeconds',0)
    available=lim.get('cpuCoreSeconds',math.inf)-b['coreSeconds']-sum(v['cost'] for v in b['leases'].values())
    job_seconds=d['input'].get('maxSeconds',timeout)
    if type(job_seconds)!=int or not 0<job_seconds<=timeout:job_seconds=timeout
    duration=min(remaining,available/cores,float(job_seconds))
    if duration<=0:return False
    b['leases'][key]=dict(cost=duration*cores,cores=cores,memoryMB=ram)
    b['starts']+=1
    b['retries']+=int(retry)
    store(c,b)
    d['budgetDeadline']=time.time()+duration
    return True

def settle(c,d):
    if 'budgetDeadline' not in d:return
    b=read(c)
    lease=b['leases'].pop(d['id'])
    b['coreSeconds']+=lease['cores']*d['wallSeconds']
    store(c,b)

def _union(intervals):
    total=end=0.
    for a,b in sorted(intervals):
        total+=max(0.,b-max(end,a))
        end=max(b,end)
    return total

def hotspots(profile):
    """Selected inclusive Python calls, possibly nested. No source paths or locals."""
    names={'intor','intor_symmetric','get_jk','get_fock','get_veff','make_rdm1','eval_xc_eff',
           'eval_rho','eval_ao','nr_rks','nr_uks','fft','ifft','fftn','ifftn','eig','eigh',
           'nuc_grad_method','nuclear_update','_checked_gradient','minimize','exec_module'}
    rows={}
    for entry in profile.getstats():
        name=getattr(entry.code,'co_name',None)
        if name in names:
            item=rows.setdefault(name,dict(calls=0,inclusiveSeconds=0.,selfSeconds=0.))
            item['calls']+=entry.callcount
            item['inclusiveSeconds']+=entry.totaltime
            item['selfSeconds']+=entry.inlinetime
    return rows

def report(study,trace=False):
    """Explicit profiling request only. Read and verify the evidence in one snapshot."""
    if type(trace)!=bool:raise ValueError('Use a boolean trace flag')
    rows=[]
    paired_jobs=outer=references=0
    with study.db() as c:
        c.execute('BEGIN')
        # Consume traces during the existing verified pass. Keep only the
        # timeline metadata in memory, even for large density records.
        for row in study._rows(c,True):
            if row['status']=='complete' and row['method']=='neoPair':
                paired_jobs+=1
                outer+=sum(len(row['result'][tag]['trace']) for tag in ('H','D'))
                references+=1 if row['result']['sharedClampedReference'] else 2
            for key in ('input','result','versions'):row.pop(key)
            rows.append(row)
        phases=c.execute('SELECT label,start,duration,cpu,outcome FROM study_phases ORDER BY start').fetchall()
        created=c.execute('SELECT created FROM events ORDER BY seq LIMIT 1').fetchone()[0]
        budget=read(c)
    start=datetime.fromisoformat(created).timestamp()
    spans=[];failed=[];excluded=[];timeline=[];path={};missing=set()
    cpu=[];peaks=[];scfs=cycles=0;first=None
    electronic_samples=0
    def emit(name,a,d,tid,args):
        if trace:timeline.append(dict(name=name,cat='study',ph='X',ts=round((a-start)*1e6),
                                      dur=round(d*1e6),pid=1,tid=tid,args=args))
    for label,a,d,p,outcome in phases:
        start=min(a,start)
    pending=sum(r['status']=='pending' for r in rows)
    running=sum(r['status']=='running' for r in rows)
    end=time.time() if running or pending else start
    for label,a,d,p,outcome in phases:
        emit(label,a,d,0,dict(status=outcome,threadCpuSeconds=p))
        end=max(end,a+d)
    for tid,row in enumerate(sorted((r for r in rows if r.get('finished') and r.get('started')),
                                    key=lambda r:r['finished']),1):
        claim=datetime.fromisoformat(row['started']).timestamp()
        finish=datetime.fromisoformat(row['finished']).timestamp()
        d=row['wallSeconds']
        a=finish-d
        interval=(a,a+d)
        end=max(end,a+d)
        spans.append(interval)
        if row['status']=='failed':failed.append(interval)
        if row['status']=='excluded':excluded.append(interval)
        if row['status']=='complete':first=min(first or a+d,a+d)
        parent=row.get('dependencies',[])
        missing.update(k for k in parent if k not in path)
        path[row['id']]=d+max((path.get(k,0) for k in parent),default=0)
        t=row.get('timing',{})
        if 'scfCalls' in t:electronic_samples+=1
        if t.get('workerCpuSeconds') is not None:cpu.append(t['workerCpuSeconds'])
        if t.get('peakMiB') is not None:peaks.append(t['peakMiB'])
        scfs+=t.get('scfCalls',0)
        cycles+=t.get('cycles',0)
        emit(row['method'],a,d,tid,dict(id=row['id'],status=row['status'],dependencies=parent,
            claimDelaySeconds=max(0.,a-claim),**t))
    return dict(format='aether.timing.v1',totalJobs=len(rows),finished=len(spans),failed=len(failed),
                excluded=len(excluded),running=running,pending=pending,wallSeconds=end-start,
                firstAcceptedSeconds=None if first is None else first-start,
                jobActiveSeconds=_union(spans),jobSumSeconds=sum(b-a for a,b in spans),
                failedActiveSeconds=_union(failed),excludedActiveSeconds=_union(excluded),
                criticalJobPathSeconds=max(path.values(),default=0.) if not missing else None,
                missingDependencies=sorted(missing),workerCpuSeconds=sum(cpu) if cpu else None,
                workerCpuSamples=len(cpu),workerPeakMiB=max(peaks,default=None),
                scfCalls=scfs,recordedCycles=cycles,scfSamples=electronic_samples,
                completedNeoPairs=paired_jobs,clampedReferences=references,neoOuterSteps=outer,
                studyDatabaseBytes=study.file.stat().st_size,
                phases=[dict(name=n,start=a,seconds=d,threadCpuSeconds=p,status=s) for n,a,d,p,s in phases],
                budget=budget,**(dict(traceEvents=timeline,displayTimeUnit='ms') if trace else {}))
