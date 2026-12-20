"""Integer orbital-selection controls. No physical CI amplitudes are inferred."""
from pathlib import Path
import sys,itertools
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from trials101 import compare,save

rng=np.random.default_rng(10123)
bits=np.array(list(itertools.product([0,1],repeat=4)),dtype=np.int64)
signs=2*bits-1
parity=signs.prod(axis=1)
ij=np.array(list(itertools.combinations(range(4),2))).T
star=np.array([1,-1,1,1,-1,1])

def wedge(x,y):
    return x[...,ij[0]]*y[...,ij[1]]-x[...,ij[1]]*y[...,ij[0]]

def det4(x):
    # Laplace expansion in complementary 2 x 2 minors.
    return (wedge(x[...,0,:],x[...,1,:])*star*
            wedge(x[...,2,:],x[...,3,:])[...,::-1]).sum(axis=-1)

def grams(a):
    return a.transpose(0,2,1)@a

def measure(n,kind):
    a=rng.integers(-2,3,(4,n,4),dtype=np.int64)
    if kind=='dependent':
        a[:,:,3]=a[:,:,2]
    if kind=='twins':
        a[:,1::2]=a[:,::2]
    # n<=10, |a|<=2. Entry magnitudes <=160 in signed Gram sums,
    # 24*160**4*16 < 2**63, including intermediate operations.
    choices=np.array(list(itertools.product(range(n),repeat=4)))
    def enumerate_bases():
        d=det4(a[np.arange(4),choices])
        return d@d
    def half(i):
        u=a[i]; v=a[i+1]
        return wedge(u[:,None],v[None]).reshape(-1,6)
    def exterior():
        d=(half(0)*star)@half(2)[:,::-1].T
        return (d*d).sum()
    def exterior_trace():
        u,v=half(0)*star,half(2)[:,::-1]
        return ((u.T@u)*(v.T@v)).sum()
    def evaluate(codes):
        # Cauchy-Binet gives each candidate the squared determinant of
        # its four orbital rows. Repeated tags have zero target coefficient.
        return det4((codes@grams(a).reshape(4,16)).reshape(-1,4,4))
    def sieve():
        return parity@evaluate(bits)
    def xor():
        # Real group algebra of (Z/2)^4 in the character basis.
        # At degree 4, all four parities odd implies each tag occurs once.
        return (parity@evaluate(signs))//16
    def half_xor():
        # Homogeneity in even degree pairs opposite characters exactly.
        return (parity[:8]@evaluate(signs[:8]))//8
    title=f'4 tags × {n} trial orbitals / {kind}'
    compare(title,'sum of independent orbital weights',enumerate_bases,[
        ('determinantal color sieve','3.23 T16 3.24 T21',sieve),
        ('two exterior products','T17 2.6',exterior),
        ('exterior products and trace','T17 2.6',exterior_trace),
        ('XOR group algebra','T18 3.24 T21',xor),
        ('paired characters','T18 3.24 T21',half_xor)])
    compare(title,'existence of a multilinear basis',lambda:enumerate_bases()>0,[
        ('determinantal sieve','3.23 T16 3.24 T21',lambda:sieve()>0),
        ('exterior trace','T17 2.6',lambda:exterior_trace()>0),
        ('paired characters','T18 3.24 T21',lambda:half_xor()>0)])
    if kind!='full':
        return
    # Compare two multi-affine basis polynomials whose variables label
    # individual orbitals. A randomized point can only certify inequality.
    # Any colliding fingerprint must pass a full exact coefficient check.
    sample=rng.integers(1,4,(4,n),dtype=np.int64)
    def exact(m):
        d=det4(m[np.arange(4),choices])
        return d*d
    def fingerprint(m,weights):
        # A single point evaluation via weighted mixed discriminant.
        g=(m.transpose(0,2,1)*weights[:,None])@m
        return parity[:8]@det4((signs[:8]@g.reshape(4,16)).reshape(8,4,4))
    # Weighted entries <=480. 24*480**4*8 is still within int64.
    for altered in (False,True):
        b=a[:,:,[2,1,0,3]].copy()
        if altered:
            b[0,0]=0
        def equality():
            return np.array_equal(exact(a),exact(b))
        def test(weights):
            return fingerprint(a,weights)==fingerprint(b,weights) and equality()
        compare(title,('different' if altered else 'equivalent')+' basis polynomial',
                equality,[('random point + exact confirmation','T19 T20 T16',lambda:test(sample)),
                          ('all-ones fingerprint + exact confirmation','T19 T16',
                           lambda:test(np.ones_like(sample)))])

for size in (2,4,6,10):
    for kind in ('full','dependent','twins'):
        measure(size,kind)
save('algebra101',scope='Synthetic bounded int64 orbital selection. Each of four groups contributes exactly one orbital. All timings include Gram formation. Prepared combination indices and random points are fixed. No HF, CI or physical orbital selection speedup follows from these controls.')
