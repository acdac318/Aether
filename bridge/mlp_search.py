"""Short-range pair feature regression with held-out checks and local relaxation."""
import os
if __name__=='__main__':
    for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
        os.environ[key]='1'

import sys
import json
import re
import time
import itertools
import math
from pathlib import Path
import runpy
import numpy as np
from scipy.spatial import cKDTree

sp=runpy.run_path(str(Path(__file__).with_name('solid_properties.py')))
check,num,integer,schema=[sp[n] for n in ('check','num','integer','schema')]


def array(v,shape,limit=1e5):
    x=np.asarray(v)
    check(x.shape==shape and x.dtype.kind in 'fiu' and np.all(abs(x.astype(float))<limit),'Invalid numeric array')
    return x.astype(float)


def geometry(g,cut,labels=False,memory=1024<<20):
    schema(g,'atoms boxA '+('energyEV forcesEVPerA' if labels else 'repeat'))
    atoms=g['atoms']
    check(type(atoms)==list and 0<len(atoms) and len(atoms)*640<memory,'Check atom count or increase memoryMB')
    elements=[];xyz=[]
    for a in atoms:
        schema(a,'el x y z')
        check(isinstance(a['el'],str) and re.fullmatch('[A-Z][a-z]?',a['el']),'Invalid element')
        elements.append(a['el'])
        xyz.append([num(a[k],k,-10000,10000) for k in 'xyz'])
    xyz=np.array(xyz)
    box=None
    if 'boxA' in g:
        box=array(g['boxA'],(3,))
        check(np.all(box>.1),'Specify positive orthorhombic lengths')
    if 'repeat' in g:
        rep=array(g['repeat'],(3,),sys.maxsize)
        check(box is not None and np.all((rep>=1)&(rep%1==0)) and math.prod(map(int,rep))*len(xyz)*640<memory,
              'Periodic repeat exceeds memoryMB')
        offsets=np.indices(rep.astype(int)).reshape(3,-1).T
        xyz=(xyz[None,:,:]+offsets[:,None,:]*box).reshape(-1,3)
        elements*=len(offsets)
        box*=rep
    if box is not None:
        check(min(box)>2*cut,'Every final periodic length must exceed twice the cutoff')
        xyz%=box
    return elements,xyz,box


class PairModel:
    def __init__(self,j):
        self.cut=num(j['cutoffA'],'cutoffA',.5,20)
        self.count=integer(j.get('features',16),'features',4,48)
        self.centers=np.linspace(0,self.cut,self.count)
        self.width=num(j.get('widthA',1.25*self.cut/(self.count-1)),'widthA',.01,8)
        self.gap=num(j.get('maxGapA',.15),'maxGapA',.001,2)
        self.data={}
        self.starts={}
        self.calls=0
        self.maxPairs=0
        self.memory=_memory(j)
        self.deadline=time.perf_counter()+integer(j.get('maxSeconds',120),'maxSeconds',1,sys.maxsize)
        self.neighbors=None
        self.builds=self.reused=0
        self.skin=num(j.get('skinA',.25),'skinA',0,10)
        sets=(j['training'],j['validation'])
        check(all(type(a)==list and 1<=len(a) for a in sets),'Supply training and validation configurations')
        self.species=sorted({a['el'] for g in sets[0] for a in g['atoms']})
        check(1<=len(self.species)<=8,'Training must cover 1–8 species')
        self.groups=list(itertools.combinations_with_replacement(range(len(self.species)),2))
        self.size=self.count*len(self.groups)
        self.reserve=(64<<20)+self.count*8192*8*10
        check(self.reserve<self.memory,'Increase memoryMB for this feature count')
        check(self.size<=384,'Reduce species count or radial features')
        for n,key in enumerate(self.groups):self.starts[key]=n*self.count
        self.scale=num(j.get('forceWeightA',.2),'forceWeightA',.001,100)
        self.ridge=num(j.get('ridge',1.e-9),'ridge',1e-14,10.)
        self.maxE=num(j['energyToleranceEVPerAtom'],'energyToleranceEVPerAtom',1e-10,100)
        self.maxF=num(j['forceToleranceEVPerA'],'forceToleranceEVPerA',1.e-10,100)
        seen=set()
        samples=0
        for split,records in enumerate(sets):
            design=[];target=[]
            for g in records:
                el,x,box=geometry(g,self.cut,True,self.memory)
                sig=(tuple(el),x.tobytes(),None if box is None else box.tobytes())
                if split:check(sig not in seen,'Duplicate training and validation geometry')
                else:seen.add(sig)
                samples+=1+3*len(x)
                check(samples*self.size*48+self.reserve<self.memory,'Training matrix exceeds memoryMB')
                basis=self.evaluate(el,x,box,fit=not split,features=True)
                check(basis is not None,'Validation pair distances outside the training domain')
                design.append(basis)
                target.extend([num(g['energyEV'],'energyEV')/len(x),*(self.scale*array(g['forcesEVPerA'],x.shape)).ravel()])
            a=np.vstack(design);y=np.array(target)
            if not split:
                self.coef=np.linalg.lstsq(np.vstack((a,np.sqrt(self.ridge)*np.eye(self.size))),
                                         np.r_[y,np.zeros(self.size)],rcond=None)[0]
                self.data={k:np.unique(v) for k,v in self.data.items()}
                check(self.data,'Training has no active pairs')
            err=a@self.coef-y
            mask=np.zeros(len(err),bool)
            mask[np.cumsum([0]+[len(q) for q in design[:-1]])]=True
            stats=dict(energyRMSEEVPerAtom=float(np.sqrt(np.mean(err[mask]**2))),
                       forceRMSEEVPerA=float(np.sqrt(np.mean(err[~mask]**2)))/self.scale)
            if split:self.validation=stats
            else:self.training=stats
        check(self.validation['energyRMSEEVPerAtom']<=self.maxE and self.validation['forceRMSEEVPerA']<=self.maxF,
              'Held-out error exceeds tolerance. Search withheld. '+str(self.validation))

    def evaluate(self,el,x,box,fit=False,features=False):
        self.calls+=1
        check(time.perf_counter()<self.deadline,'Search exceeded maxSeconds')
        check(set(el)<=set(self.species),'Untrained species')
        codes=np.array([self.species.index(k) for k in el])
        cache=self.neighbors
        if not features and cache is not None and np.array_equal(box,cache[1]) and x.shape==cache[0].shape and (
                np.max(np.sum((x-cache[0])**2,axis=1)) <= (.49999*self.skin)**2):
            i,k=cache[2]
            self.reused+=1
        else:
            self.neighbors=None
            r=self.cut+(self.skin if not features else 0)
            tree=cKDTree(x if box is None else (x%box)%box,boxsize=box)
            # Beware nearly coincident inputs. Bound the exact number of candidate
            # edges before query_pairs allocates its contiguous output.
            edges=(tree.count_neighbors(tree,r)-len(x))//2
            check(128*edges+640*len(x)+self.reserve<=self.memory,'Neighbor graph exceeds memoryMB. Reduce the cutoff or skin, or increase the budget.')
            i,k=tree.query_pairs(r,output_type='ndarray').T
            if not features:
                self.builds+=1
                if self.skin:self.neighbors=(x.copy(),None if box is None else box.copy(),(i,k))
        delta=x[k]-x[i]
        if box is not None:delta-=np.rint(delta/box)*box
        radius=np.linalg.norm(delta,axis=1)
        self.maxPairs=max(self.maxPairs,int((radius<self.cut).sum()))
        if np.any(radius<1e-5):
            check(not fit,'Training contains coincident atoms')
            return None
        a=np.minimum(codes[i],codes[k]);b=np.maximum(codes[i],codes[k])
        if features:out=np.zeros((1+3*len(x),self.size))
        else:energy=0.;forces=np.zeros_like(x)
        for key,col in self.starts.items():
            ids=np.flatnonzero((a==key[0])&(b==key[1])&(radius<self.cut))
            if not len(ids):continue
            rr=radius[ids]
            if fit:self.data.setdefault(key,[]).extend(rr.tolist())
            else:
                ref=self.data.get(key)
                if ref is None:return None
                pos=np.searchsorted(ref,rr).clip(0,len(ref)-1)
                nearest=np.minimum(abs(rr-ref[pos]),abs(rr-ref[(pos-1).clip(0)]))
                if nearest.max()>self.gap or rr.min()<ref[0]-1.e-8 or rr.max()>ref[-1]+1.e-8:return None
            cols=slice(col,col+self.count)
            for start in range(0,len(ids),8192):
                use=ids[start:start+8192]
                r=radius[use,None]
                y=(r-self.centers)/self.width
                basis=np.exp(-.5*y*y)
                phase=np.pi*r/self.cut
                phi=basis*(.5+.5*np.cos(phase))
                dphi=-phi*y/self.width-basis*(.5*np.pi/self.cut)*np.sin(phase)
                unit=delta[use]/r
                if features:
                    out[0,cols]+=phi.sum(axis=0)/len(x)
                    f=(unit[:,:,None]*dphi[:,None,:])*self.scale
                    for atom,sign in ((i,1),(k,-1)):
                        np.add.at(out[:,cols],1+3*atom[use,None]+np.arange(3),sign*f)
                else:
                    energy+=float(phi.sum(axis=0)@self.coef[cols])
                    f=unit*(dphi@self.coef[cols])[:,None]
                    np.add.at(forces,i[use],f);np.add.at(forces,k[use],-f)
        if features:return out
        return energy,forces


def _memory(j):
    mb=integer(j.get('memoryMB',1024),'memoryMB',128,sys.maxsize//(1<<20))
    return mb*(1<<20)


def _compressed(j, rep, extent, unit, n, k):
    """Solve along a translation-symmetric branch and tile atom outputs only on request."""
    # The shortest repeat whose half-box is strictly beyond the interaction
    # cutoff has the same neighbor vectors as the requested periodic array.
    reduced={**j,'structure':{**j['structure'],'repeat':k},'foldRepeats':False,'compact':False}
    r=calculate(reduced)
    n0=len(unit)
    origin=np.asarray(unit,dtype=float)
    sub=np.array(k)*extent
    disp=np.asarray(r['positionsA'][:n0])-origin
    disp-=sub*np.rint(disp/sub)
    q=origin+disp
    expected=(q+np.indices(k).reshape(3,-1).T[:,None,:]*extent).reshape(-1,3)
    residual=np.asarray(r['positionsA'])-expected
    residual-=sub*np.rint(residual/sub)
    check(abs(residual).max()<1.e-7,'Repeat symmetry broke. Set foldRepeats=false.')
    copies=math.prod(rep)/math.prod(k)
    for row in r['table']['rows']:
        if row[3] is not None:row[3]*=copies
    for run in r['runs']:run['energiesEV']=[v*copies for v in run['energiesEV']]
    r['chart']['series'][0]['values']=[v*copies for v in r['chart']['series'][0]['values']]
    r['energyEV']*=copies
    r['maxPairs']=round(r['maxPairs']*copies)
    r['acceleration'].update(evaluatedAtoms=r['atomCount'],foldRepeats=True,computedRepeat=k,
                             symmetryResidualA=float(abs(residual).max()))
    r['atomCount']=n
    r['summary']=f"Pair ML · {n:,} atoms · {r['energyEV']:.6g} eV · "+('converged' if r['converged'] else 'incomplete')
    r['boxA']=(np.array(rep)*extent).tolist()
    elements=r['elements'][:n0]
    r['unit']={'positionsA':q.tolist(),'elements':elements,'repeat':rep,'boxA':extent.tolist()}
    if j.get('compact',False):
        del r['positionsA'],r['elements']
    else:
        pos=(q+np.indices(rep).reshape(3,-1).T[:,None,:]*extent).reshape(-1,3)
        r['positionsA']=(pos%np.array(r['boxA'])).tolist()
        r['elements']=elements*math.prod(rep)
    r['warnings'].append('Translation-preserving solution. Test symmetry-breaking distortions with foldRepeats=false and perturbed starts.')
    return r


def _repeat(j,budget):
    g=j['structure']
    compact=j.get('compact',False)
    check(type(compact)==bool and type(j.get('foldRepeats',False))==bool,'Use Boolean compact and foldRepeats')
    if 'repeat' not in g:
        check(not compact,'Compact output requires a foldable periodic repeat')
        return
    rep=array(g['repeat'],(3,),sys.maxsize)
    check(np.all((rep>=1)&(rep%1==0)) and 'boxA' in g,'Expected positive integer repeats and a periodic box')
    rep=list(map(int,rep))
    extent=array(g['boxA'],(3,))
    cut=num(j['cutoffA'],'cutoffA',.5,20)
    check(np.all(extent>.1) and np.all(extent*rep>2*cut),'Every final periodic length must exceed twice the cutoff')
    n=len(g['atoms'])*math.prod(rep)
    check(0<n<=2**53-1,'Atom count must be an exact JSON integer')
    check(compact or n*512<budget,'Full output exceeds memoryMB. For identical repeats try compact and foldRepeats.')
    potential=j.get('foldRepeats',False)
    if not potential:
        check(not compact,'Compact output requires foldRepeats=true')
        return
    check(j.get('starts',3)==1 and not j.get('fixedAtoms') and not j.get('fixedAxes'),
          'Folding requires one start without fixed atoms or axes. Disable foldRepeats for defects or perturbed starts.')
    k=[math.floor(2*cut/a)+1 for a in extent]
    check(math.prod(k)*len(g['atoms'])*512<budget,'The minimum cell exceeds memoryMB')
    unit=[[a[c] for c in 'xyz'] for a in g['atoms']]
    return _compressed(j,rep,extent,unit,n,k)


def calculate(j):
    start=time.perf_counter()
    schema(j,'kind training validation structure cutoffA widthA features forceWeightA ridge maxGapA '
             'energyToleranceEVPerAtom forceToleranceEVPerA starts seed jitterA maxSteps stopForceEVPerA fixedAtoms fixedAxes memoryMB maxSeconds cores skinA foldRepeats compact')
    check(j.get('kind')=='mlpSearch','Expected mlpSearch')
    folded=_repeat(j,_memory(j))
    if folded is not None:
        folded['elapsedSeconds']=time.perf_counter()-start
        return folded
    model=PairModel(j)
    el,base,box=geometry(j['structure'],model.cut,memory=model.memory)
    n=len(el)
    fixed=np.zeros_like(base,dtype=bool)
    for i in j.get('fixedAtoms',[]):fixed[integer(i,'atom',1,n)-1]=True
    for i,axis in j.get('fixedAxes',[]):
        check(axis in ('x','y','z'),'Choose x, y or z')
        fixed[integer(i,'atom',1,n)-1,'xyz'.index(axis)]=True
    check(not fixed.all(),'Release at least one degree of freedom')
    count=integer(j.get('starts',3),'starts',1,20)
    steps=integer(j.get('maxSteps',100),'maxSteps',1,1000)
    rng=np.random.default_rng(integer(j.get('seed',0),'seed',0,2**32-1))
    jitter=num(j.get('jitterA',.05),'jitterA',0,2.)
    stop=num(j.get('stopForceEVPerA',.01),'stopForceEVPerA',1.e-7,1.)
    check(count*steps*128<model.memory,'History exceeds memoryMB')
    rows=[];runs=[];best=None;rejected=0
    for idx in range(count):
        x=base.copy()
        if idx:x+=rng.uniform(-jitter,jitter,x.shape)*(~fixed)
        state=model.evaluate(el,x,box)
        history=[]
        if state is None:
            check(idx>0,'Input structure outside pair-distance coverage')
            rejected+=1;rows.append([idx+1,'outside domain',0,None,None]);continue
        rate=.1
        for step in range(steps+1):
            e,f=state
            history.append(e)
            f[fixed]=0.
            norm=float(np.max(np.linalg.norm(f,axis=1)))
            if norm<=stop:status='converged';break
            if step==steps:status='step limit';break
            rate=min(rate*1.35,.15/norm,1.)
            for _ in range(18):
                trial=x+rate*f
                current=model.evaluate(el,trial,box)
                if current is None:rejected+=1
                elif current[0]<=e-1.e-4*rate*np.sum(f*f):
                    x=trial;state=current;break
                rate*=.5
            else:status='line search stopped';break
        rows.append([idx+1,status,step,e,norm])
        runs.append(dict(start=idx+1,status=status,energiesEV=history))
        ranking=(status!='converged',e)
        if best is None or ranking<best[0]:best=(ranking,x,idx+1,history,norm)
    key,x,index,hist,norm=best
    warnings=['Short-range pair regression only. Check coordination, chemistry, label quality and periodic images independently.',
              'Held-out errors refer to supplied configurations. Confirm all minima with the underlying electronic structure method.']
    if key[0]:warnings.append('No start met the requested projected force threshold.')
    if rejected:warnings.append('At least one trial fell outside the training distance domain.')
    return dict(kind='mlpSearch',format='aether.mlp-search.v1',
        summary=f'Pair ML · {n:,} atoms · {key[1]:.6g} eV · '+('incomplete' if key[0] else 'converged'),
        table=dict(columns=['Start','Status','Steps','E (eV)','Max free force (eV/Å)'],rows=rows),
        chart=dict(xLabel='Step',yLabel='Energy (eV)',x=list(range(len(hist))),
                   series=[dict(label='Best start',values=hist)]),warnings=warnings,runs=runs,
        training=model.training,validation=model.validation,converged=not key[0],bestStart=index,atomCount=n,
        acceleration=dict(foldRepeats=False,evaluatedAtoms=n,neighborBuilds=model.builds,neighborReuses=model.reused,skinA=model.skin),
        maxPairs=model.maxPairs,evaluations=model.calls,rejectedTrials=rejected,maxFreeForceEVPerA=norm,
        energyEV=key[1],positionsA=x.tolist(),elements=el,boxA=None if box is None else box.tolist(),
        model=dict(species=model.species,centersA=model.centers.tolist(),widthA=model.width,cutoffA=model.cut,
                   coefficientsEV=model.coef.reshape(-1,model.count).tolist(),pairIndices=model.groups),
        elapsedSeconds=time.perf_counter()-start)


if __name__=='__main__':
    try:
        raw=sys.stdin.buffer.read(8388609)
        check(len(raw)<=8388608,'Request exceeds 8 MiB')
        print(json.dumps(calculate(json.loads(raw.decode('utf-8-sig'))),allow_nan=False))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
