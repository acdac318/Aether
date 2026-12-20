"""Topology-only ice builders. No electronic structure or force field runs."""
from functools import lru_cache
import itertools as it
import json
import math
import sys
import time

import numpy as np


def require(ok, message):
    if not ok: raise ValueError(message)


def vertices():
    f=np.array([(0,0,0),(0,2,2),(2,0,2),(2,2,0)],int)
    return np.vstack((f,f+1))


def _donor_bdd():
    """Common bases of row/column partition matroids, each with capacity two.

    Bits are edges of K4,4 in row-major order. A set edge points from A to B.
    The memo key is a frontier, independent of how we reached that frontier.
    Zero is rejection and one is acceptance. Intern equal suffixes.
    """
    nodes=[None,None]
    unique={}
    @lru_cache(None)
    def visit(i,left,columns):
        if i==16:return int(not any(columns))
        r,c=divmod(i,4)
        def child(take):
            need=left-take
            col=columns[c]-take
            if not (0<=need<=3-c and 0<=col<=3-r):return 0
            return visit(i+1,need if c!=3 else 2,columns[:c]+(col,)+columns[c+1:])
        low,high=child(0),child(1)
        if low==high:return low
        key=(i,low,high)
        if key not in unique:
            unique[key]=len(nodes)
            nodes.append(key)
        return unique[key]
    root=visit(0,2,(2,)*4)
    visit.cache_clear()
    return root,nodes


def _donors():
    root,nodes=_donor_bdd()
    stack=[(root,0)]
    while stack:
        node,mask=stack.pop()
        if node==1:
            yield mask
        elif node:
            i,low,high=nodes[node]
            if high:stack.append((high,mask | (1<<i)))
            if low:stack.append((low,mask))


def _donor_pairs():
    """Join row pairs on residual column demands with carry-free 3-bit lanes."""
    rows=[(1<<i|1<<j,1<<(3*i)|1<<(3*j))
          for i,j in it.combinations(range(4),2)]
    buckets={}
    for a,x in rows:
        for b,y in rows:
            buckets.setdefault(x+y,[]).append(a|b<<4)
    demand=2*(1+8+64+512)
    for used,pair in buckets.items():
        for c in buckets[demand-used]:
            for a in pair:yield a | (c<<8)


def _bond_images():
    """Single-bit images of all 16 directed A-to-B bonds under Ic symmetry."""
    # Tetrahedron labels are the even-parity binary triples in vertices().
    # Their translations act by XOR. Each coordinate permutation plus a
    # translation gives one of 3! * 4 distinct permutations of A. The even
    # axis sign choices on B add one of four independent XOR offsets.
    # Inversion about the bond midpoint exchanges A and B.
    perm=np.array(list(it.permutations(range(4))),int)
    a=perm[:,None,:,None]
    b=perm[:,None,None,:]^np.arange(4)[None,:,None,None]
    direct=(1<<(4*a+b)).reshape(-1,16)
    flipped=(1<<(4*b+a)).reshape(-1,16)
    return direct,flipped


@lru_cache(maxsize=1)
def ic_orbits():
    """K4,4 donor assignments modulo the finite conventional-cell space group."""
    p=vertices()
    direct,flipped=_bond_images()
    # In the sorted edge tuple, all eight A->B edges precede all reverse
    # edges. The largest bit-reversed mask gives the original minimum tuple.
    # Reversing every edge index corresponds to reversing row and column
    # order together. This relabelling preserves the family and its group.
    choices=set(_donor_pairs())
    count=len(choices)
    classes=[]
    displacements=(p[None,:,:]-p[:,None,:]+2)%4-2
    while choices:
        rev=max(choices)
        m=int(f'{rev:016b}'[::-1],2)
        bits=(rev>>np.arange(16))&1
        orbit=set((direct@bits).tolist())
        orbit.update(((flipped@bits)^65535).tolist())
        require(orbit<=choices,'Broken symmetry mapping')
        choices-=orbit
        rep=tuple(sorted((i,j+4) if m>>(i*4+j)&1 else (j+4,i)
                         for i in range(4) for j in range(4)))
        net=displacements[tuple(zip(*rep))].sum(axis=0)
        classes.append((int(net@net),len(orbit),rep))
    return count,len(direct)+len(flipped),tuple(sorted(classes))


def tetrahedral_stack(phase,a,seed,stack):
    # Every vertical dimer is joined to three neighbours in the next layer.
    # An image belongs to an edge. Endpoints alone lose parallel bonds.
    d=a*math.sqrt(3)/4
    b=d*math.sqrt(8/3)
    c=4*d/3
    xi=phase=='XI'
    if xi:
        lattice=np.diag([b,math.sqrt(3)*b,2*c])
        layers=np.array([[0,0,0],[.5,.5,0],[0,1/3,.5],[.5,5/6,.5]])@lattice
    else:
        lattice=np.array([[b,0,0],[.5*b,math.sqrt(.75)*b,0],[0,0,len(stack)*c]])
        layers=np.array([['ABC'.index(s)/3]*2+[i/len(stack)] for i,s in enumerate(stack)])@lattice
    p=np.asarray([u+[0,0,k*d] for u in layers for k in range(2)])
    images=np.array(list(it.product(range(-1,2),repeat=3)))@lattice
    edges=[]
    for i,j in it.combinations(range(len(p)),2):
        vec=p[j]-p[i]+images
        for u in vec[abs(np.linalg.norm(vec,axis=1)-d)<1e-8]:
            edges.append((i,j,u))
    if xi:
        # Polar Cmc2₁ ideal lattice. Vertical arrows point up. Of the three
        # inclined links, the link in the mirror plane points down.
        for k,(i,j,v) in enumerate(edges):
            if (v[2]>0)!=(abs(v[2])>.9*d or abs(v[0])>1e-8):
                edges[k]=(j,i,-v)
        return lattice,p,edges
    # Random cycle decomposition gives exactly two outgoing and two incoming
    # links at each oxygen, without assuming independent bond orientations.
    rng=np.random.default_rng(seed)
    links=[[] for _ in p]
    for k,(i,j,v) in enumerate(edges):
        links[i].append(k)
        links[j].append(k)
    for row in links:rng.shuffle(row)
    for start in range(len(p)):
        i=start
        while links[i]:
            k=links[i].pop()
            u,j,v=edges[k]
            if u!=i:j,v=u,-v
            edges[k]=(i,j,v)
            links[j].remove(k)
            i=j
        require(i==start,'Broken hydrogen-bond cycle')
    return lattice,p,edges


def read_gro(text):
    """Import O/H atomistic GRO output from GenIce2. Lengths in nm."""
    require(isinstance(text,str) and len(text)<=500000,'Expected GRO text')
    lines=text.splitlines()
    require(len(lines)>3,'Missing GRO data')
    count=int(lines[1])
    require(0<count<=3000 and len(lines)>=count+3,'Invalid GRO atom count')
    box=list(map(float,lines[2+count].split()))
    require(len(box) in (3,9),'Missing GRO cell')
    a=np.diag(box[:3])
    if len(box)==9:a[[0,0,1,1,2,2],[1,2,0,2,0,1]]=box[3:]
    a*=10
    require(np.isfinite(a).all() and np.linalg.det(a)>1.,'Invalid cell')
    mol=[]
    for line in lines[2:2+count]:
        name=line[10:15].strip().upper()
        if name.startswith(('M','LP','VS')):continue
        require(name.startswith(('O','H','D')),'Require water O and H or D atoms')
        c=np.array([float(line[k:k+8]) for k in (20,28,36)])*10
        require(np.isfinite(c).all(),'Invalid atom')
        if name.startswith('O'):mol.append([c])
        else:
            require(mol and len(mol[-1])<3,'Expected O H H ordering')
            mol[-1].append(c)
    require(mol and all(len(m)==3 for m in mol),'Incomplete water geometry')
    m=np.asarray(mol)
    u=(m[:,1:]-m[:,:1])@np.linalg.inv(a)
    delta=(u-np.rint(u))@a
    require(np.all((np.linalg.norm(delta,axis=2)>.6)&(np.linalg.norm(delta,axis=2)<1.25)),'Bad O–H bond')
    return a,m[:,0],delta


def cubic_ice(a=6.35,oh=.98,seed=0,index=0):
    return calculate(dict(kind='iceRules',phase='Ic',a=a,oh=oh,seed=seed,index=index))


def calculate(q):
    t0=time.perf_counter()
    require(type(q) is dict and q.get('kind')=='iceRules','Expected iceRules')
    require(not set(q)-{'kind','phase','a','oh','seed','index','stack','gro'},'Unknown ice generator setting')
    warnings=['Geometry only. No energies, rankings or relaxation.']
    details={}
    if 'gro' in q:
        require(set(q)=={'kind','gro'},'GRO import takes only kind and gro')
        lattice,p,delta=read_gro(q['gro'])
        phase='GRO'
        warnings.append('O–H distances checked. Donor topology and phase not independently verified. All D atoms use H labels. Virtual sites omitted.')
    else:
        phase=q.get('phase','Ic')
        a=q.get('a',6.35)
        oh=q.get('oh',.98)
        index=q.get('index',0)
        seed=q.get('seed',0)
        require(phase in ('Ic','Ih','XI','Isd'),'Choose Ic, Ih, XI or Isd')
        require(type(a) in (float,int) and 5.9<=a<=7.5,'Expected cubic-equivalent lattice parameter 5.9–7.5 Å')
        require(type(oh) in (float,int) and .8<=oh<=1.1,'Expected O–H length 0.8–1.1 Å')
        require(type(index) is int and 0<=index<=3 and (phase=='Ic' or index==0),'Only Ic accepts class indices 0–3')
        require(type(seed) is int and 0<=seed<=2**32-1,'Expected a non-negative 32-bit seed')
        require('stack' not in q or phase=='Isd','Only Isd accepts a stack')
        if phase=='Ic':
            n,g,classes=ic_orbits()
            details=dict(orientations=n,symmetryOrder=g,index=index,
                         classes=[dict(index=i,multiplicity=m,donors=[[x+1,y+1] for x,y in links])
                                  for i,(_,m,links) in enumerate(classes)])
            lattice=np.eye(3)*a
            p=vertices()*a/4
            edges=[(i,j,(p[j]-p[i]+a/2)%a-a/2) for i,j in classes[index][2]]
        else:
            stack=q.get('stack','ABCB') if phase=='Isd' else 'AB'
            require(type(stack) is str and 2<=len(stack)<=128 and not set(stack)-set('ABC')
                    and all(x!=stack[i-1] for i,x in enumerate(stack)),'Specify periodic A/B/C stacking without adjacent repeats')
            seq=''.join('h' if stack[i-1]==stack[(i+1)%len(stack)] else 'c' for i in range(len(stack)))
            require(phase!='Isd' or set(seq)=={'h','c'},'Isd requires both cubic and hexagonal stacking')
            details=dict(stack=stack,sequence=seq)
            lattice,p,edges=tetrahedral_stack(phase,a,seed,stack)
            if phase!='XI':warnings.append('One periodic ordering. The seeded cycle construction does not sample a uniform ensemble.')
        require(all(sum(u==i for u,_,_ in edges)==sum(v==i for _,v,_ in edges)==2
                    for i in range(len(p))),'Two donors and acceptors required')
        delta=np.array([[v for u,_,v in edges if u==i] for i in range(len(p))])
        delta*=oh/np.linalg.norm(delta,axis=2)[:,:,None]
        details['links']=[dict(donor=u+1,acceptor=v+1,displacementA=w.tolist()) for u,v,w in edges]
        warnings.append('Ideal tetrahedra. The lattice parameter is the cubic equivalent. No finite-temperature or pressure calibration.')
    n=len(p)
    if n>8:warnings.append('Check memory for the chosen quantum sites and integration mesh before running periodic NEO.')
    def atom(e,r):return dict(el=e,x=float(r[0]),y=float(r[1]),z=float(r[2]))
    atoms=[atom('O',r) for r in p]+[atom('H',r) for r in (p[:,None,:]+delta).reshape(-1,3)]
    rows=[[i+1,*v.tolist()] for i,v in enumerate(delta.sum(axis=1))]
    return dict(kind='iceRules',format='aether.ice-rules.v1',phase=phase,cell=lattice.tolist(),
                atoms=atoms,sites=list(range(n+1,3*n+1)),engine='Aether · water geometry',
                summary=f'{phase} · {n} H₂O · geometry only',warnings=warnings,
                chart=dict(xLabel='Oxygen site',yLabel='Sum of O–H vectors (Å)',x=list(range(1,n+1)),
                           series=[dict(label=k,values=[r[j+1] for r in rows]) for j,k in enumerate('xyz')]),
                table=dict(columns=['O','Σx (Å)','Σy (Å)','Σz (Å)'],rows=rows),
                elapsedSeconds=time.perf_counter()-t0,**details)


if __name__=='__main__':
    try:print(json.dumps(calculate(json.loads(sys.stdin.buffer.read(550000).decode('utf-8-sig'))),allow_nan=False))
    except (ValueError,TypeError) as e:
        print(str(e),file=sys.stderr)
        sys.exit(1)
