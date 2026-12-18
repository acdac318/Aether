"""Small thermal encodings of real finite-grid Hamiltonians in eV."""
import math
import numpy as np
from scipy.constants import physical_constants

KB=physical_constants['Boltzmann constant in eV/K'][0]


def check(ok,msg):
    if not ok: raise ValueError(msg)


def walsh(a):
    v=np.array(a,dtype=float,copy=True)
    s=1
    while s<v.size:
        p=v.reshape(-1,2,s)
        a,b=p[:,0].copy(),p[:,1].copy()
        p[:,0],p[:,1]=a+b,a-b
        s*=2
    return v


def pauli(a,q):
    # Trace(P A)/d from the Walsh transform on each XOR diagonal.
    d=1<<q
    ids=np.arange(d)
    terms={}
    for x in range(d):
        vals=a[ids,ids^x]
        if not np.any(vals):continue
        row=walsh(vals)/d
        for z in np.flatnonzero(row):
            z=int(z)
            ny=(x&z).bit_count()
            if ny%2:continue
            label=''.join('IXZY'[((x>>j)&1)+2*((z>>j)&1)] for j in reversed(range(q)))
            terms[label or 'I']=float(row[z]*(-1 if ny%4 else 1))
    return terms


def preparation(p,q,angle):
    """Prepare a purification using uniformly controlled rotations on high bits."""
    gates=[]
    def cx(c,t): gates.append(f'cx q[{c}],q[{t}];')
    def ry(x,t):
        if x:gates.append(f'ry({float(x):.17e}) q[{t}];')
    for j in reversed(range(q)):
        # Prefix j+1..q-1 controls a rotation of bit j.
        w=p.reshape(-1,2,1<<j).sum(axis=2)
        theta=2*np.arctan2(np.sqrt(w[:,1]),np.sqrt(w[:,0]))
        n=len(theta)
        angles=walsh(theta)/n
        gray=lambda k:k^(k>>1)
        for k in range(n):
            ry(angles[gray(k)],j)
            if n>1:cx(j+(gray(k)^gray((k+1)%n)).bit_length(),j)
    for j in range(q):cx(j,j+q)
    if angle:
        # Rotate |00>,|11> while leaving the odd-parity subspace fixed.
        cx(0,1); gates.append('x q[1];')
        ry(angle,0); cx(1,0); ry(-angle,0); cx(1,0)
        gates.append('x q[1];');cx(0,1)
    return gates


def trial(angle,h,p,prob,q,kt,o,cal,details=False):
    d=len(h)
    u=np.eye(d)
    if angle:
        a=np.arange(0,d,4)
        u[a,a]=u[a+3,a+3]=math.cos(angle)
        u[a+3,a]=math.sin(angle)
        u[a,a+3]=-math.sin(angle)
    x=(u*h)@u.T
    obs=u@p@u.T
    ht,pt=pauli(x,q),pauli(obs,q)
    ident='I'*max(q,1)
    # Orthogonal projection in Pauli coefficient space. For the real
    # encoding local Y terms vanish. Pair labels count from the right.
    native=np.zeros_like(x)
    ix=np.arange(d)
    local={}
    pairs=[]
    def key(bits):
        return ''.join(bits.get(j,'I') for j in reversed(range(q)))
    for i in range(q):
        for c in 'XZ':
            k=key({i:c});v=ht.get(k,0.)
            if v: local[k]=v
            if c=='Z':native[ix,ix]+=v*(1-2*((ix>>i)&1))
            else:native[ix,ix^(1<<i)]+=v
        for j in range(i+1,q):
            coef=lambda c:ht.get(key({i:c,j:c}),0.)
            alpha,beta=(coef('X')-coef('Y'))*.5,coef('Z')
            parity=((ix>>i)^(ix>>j))&1
            native[ix,ix]+=beta*(1-2*parity)
            native[ix,ix^(1<<i)^(1<<j)]+=2*alpha*(1-parity)
            pairs.append(dict(qubits=[i,j],alphaEV=alpha,betaEV=beta))
    offset=ht.get(ident,0.)
    native[ix,ix]+=offset
    residual=x-native
    norm=float(np.max(abs(np.linalg.eigvalsh(residual))))
    gates=preparation(prob,q,angle)
    two=sum(g.startswith('cx') for g in gates)
    one=len(gates)-two
    l1=sum(abs(v) for k,v in pt.items() if k!=ident)
    log=math.log(2/(1-o['confidence']))
    shots=math.ceil(2*l1**2*log/o['shotError']**2)
    # Any tested calibration values are worst-case input assumptions.
    perturb=sum(2*cal['xxMinusYyEV']*(v['alphaEV']!=0)+cal['zzEV']*(v['betaEV']!=0)
                for v in pairs)+len(local)*cal['localEV']
    bias=min(1.,(one+2*q)*cal['oneQubitError']+two*cal['twoQubitError']+q*cal['readoutError'])
    # Sum of distinct screening penalties for analog and digital routes.
    # This score is a heuristic for ranking, never a confidence interval.
    analog=min(1.,2*(norm+perturb)/kt)
    digital=2*l1*bias
    score=analog+digital+o['shotError']*l1+1e-7*(one+10*two)
    result=dict(angleRad=angle,score=score,operatorResidualEV=norm,
                analogBiasBound=analog,calibrationPerturbationEV=perturb,
                digitalBiasBound=digital,oneQubitGates=one,cxGates=two,
                observableL1=l1,pauliShots=shots,alphaEV=pairs[0]['alphaEV'] if pairs else 0.)
    if details:
        result.update(hamiltonianEV=ht,observable=pt,native=dict(offsetEV=offset,localEV=local,pairs=pairs),
                      residualEV=pauli(residual,q),
                      measurementBasis={'X':['h'],'Y':['sdg','h'],'Z':[]},
                      populationBoundAtShotTarget=min(1.,o['shotError']+digital))
    return result


def encode(h,position,temperature,tolerance,options=None):
    """Select the smallest low-energy prefix with a Gibbs tail below tolerance."""
    opts=dict(maxQubits=6,qasm=True,shotError=.01,confidence=.95,calibration=None)
    if options is None:options={}
    check(type(options) is dict and options.keys()<=opts.keys(),'Unknown nuclear encoding option')
    opts.update(options)
    cap=opts['maxQubits']
    check(type(cap) is int and 0<=cap<=7 and type(opts['qasm']) is bool,'Choose 0–7 qubits and boolean qasm')
    number=lambda x:type(x) in (float,int) and math.isfinite(x)
    check(number(temperature) and 1e-6<=temperature<=1e8,'Temperature must be positive in Kelvin')
    check(number(tolerance) and 0<tolerance<1,'Use an absolute population tolerance in (0,1)')
    check(number(opts['shotError']) and 1e-10<=opts['shotError']<1 and
          number(opts['confidence']) and 0<opts['confidence']<1,'Invalid shot target or confidence')
    cal=dict.fromkeys(('xxMinusYyEV','zzEV','localEV','oneQubitError','twoQubitError','readoutError'),0.)
    raw=opts['calibration']
    if raw is not None:
        check(type(raw) is dict and raw.keys()<=cal.keys() and
              all(number(v) and 0<=v<=1 for v in raw.values()),'Invalid calibration bounds')
        cal.update(raw)
    check(np.isrealobj(h) and np.isrealobj(position),'Expected real matrices')
    h=np.asarray(h,float);z=np.asarray(position,float)
    check(h.ndim==2 and 1<=h.shape[0]<=961 and h.shape[0]==h.shape[1] and np.isfinite(h).all()
          and np.max(abs(h-h.T))<=1e-12,'Expected symmetric finite Hamiltonian with dimension 1–961')
    check(z.shape==(len(h),) and ((z>=0)&(z<=1)).all(),'Position must be an indicator vector in [0,1]')
    e,v=np.linalg.eigh(.5*h+.5*h.T)
    check(np.isfinite(e).all() and np.max(np.abs(e))<=1e12,'Hamiltonian energy scale out of range')
    kt=KB*temperature
    w=np.exp(-(e-e[0]).astype(np.longdouble)/kt)
    w/=w.sum()
    # Reverse summation avoids catastrophic cancellation in the small tail.
    tails=np.r_[np.cumsum(w[::-1])[::-1],np.longdouble(0)]
    needed=int(np.flatnonzero(tails[1:]<=tolerance)[0])+1
    rank=min(1<<cap,needed)
    q=(rank-1).bit_length()
    d=1<<q
    tail=float(tails[rank])
    probs=np.zeros(d)
    probs[:rank]=w[:rank]/w[:rank].sum()
    pop=(v*v).T@z
    reference=float(w@pop)
    estimate=float(probs[:rank]@pop[:rank])
    obs=np.zeros((d,d))
    obs[:rank,:rank]=v[:,:rank].T@(z[:,None]*v[:,:rank])
    # Unused states are unoccupied in the circuit. Penalize them for the
    # separate analog thermal route and report its extra leakage.
    padding=max(float(e[rank-1]),float(e[0])+kt*(math.log(d*1000)-math.log(tolerance)))
    levels=np.full(d,padding)
    levels[:rank]=e[:rank]
    leakage=(d-rank)*math.exp(-(padding-float(e[0]))/kt)
    warnings=['The bound concerns finite-spectrum thermal truncation only. Check the grid and model independently.',
              'Uses classical diagonalization. No hardware run or quantum advantage is implied.']
    if raw is None or raw.keys()!=cal.keys():
        warnings.append('Missing calibration bounds are set to zero for ideal screening. Device accuracy is unknown.')
    if rank<needed:warnings.append('The qubit cap prevents the requested truncation tolerance.')
    if rank<len(h) and e[rank]-e[rank-1]<1e-10:warnings.append('The cutoff splits a near-degenerate manifold.')
    angles=[0.]+([j*math.pi/32 for j in range(-8,9) if j] if q>=2 else [])
    args=(levels,obs,probs,q,kt,opts,cal)
    candidates=[trial(a,*args) for a in angles]
    best=min(candidates,key=lambda x:x['score'])
    selected=trial(best['angleRad'],*args,details=True)
    # Keep an explicit XX-YY realization available even when a diagonal
    # Hamiltonian wins the ranking for this observable and calibration.
    alternative=None
    if q==2 and best['angleRad']==0:
        rotated=min(candidates[1:],key=lambda x:x['score'])
        alternative=trial(rotated['angleRad'],*args,details=True)
    selected['populationBoundAtShotTarget']=min(1.,selected['populationBoundAtShotTarget']+tail)
    if alternative:
        alternative['populationBoundAtShotTarget']=min(1.,alternative['populationBoundAtShotTarget']+tail)
    gates=preparation(probs,q,best['angleRad'])
    qasm=None
    if opts['qasm'] and q:
        qasm='\n'.join(['OPENQASM 2.0;','include "qelib1.inc";',f'qreg q[{2*q}];',*gates])+'\n'
    baseShots=math.ceil(math.log(2/(1-opts['confidence']))/(2*opts['shotError']**2)) if q else 0
    return dict(status='bounded' if rank==needed else 'unresolved',warnings=warnings,qubits=q,
                requiredQubits=(needed-1).bit_length(),rank=rank,requiredRank=needed,
                temperatureK=float(temperature),tolerance=tolerance,population=estimate,
                referencePopulation=reference,thermalBound=tail,absoluteError=abs(estimate-reference),
                paddingLeakageBound=leakage,analogTotalBound=min(1.,tail+leakage+selected['analogBiasBound']),
                energyLevelsEV=levels.tolist(),probabilities=probs.tolist(),
                diagonalEstimator=np.diag(obs).tolist(),diagonalShots=baseShots,
                selected=selected,rotatedAlternative=alternative,candidates=candidates,qasm=qasm,preparationQubits=2*q,
                options=opts,pauliOrder='rightmost letter acts on qubit 0',
                rotation='real rotation of |00>, |11> on qubits 1,0 after preparing the energy basis')
