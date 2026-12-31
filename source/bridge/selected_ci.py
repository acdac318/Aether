"""Aether selected determinant CI with real spatial-orbital integrals in chemist order.

CIPSI: EN energy-importance selection. SHCI: heat-bath selection with a
deterministic large-term control variate and independent sampled replicas.
No dense full-space Hamiltonian or full-space vector is needed for selection.
"""
import contextlib
import functools
import heapq
import itertools
import json
import math
import operator
import os
import re
import sys
import time
from array import array

if __name__ == '__main__':
    for _key in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ[_key] = '1'

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


def check(condition, message):
    if not condition:
        raise ValueError(message)


def unsigned(x, name):
    check(type(x) in (float, int) and math.isfinite(x) and x >= 0, 'Invalid '+name)
    return float(x)


def integer(x, name, minimum=1):
    check(type(x) is int and minimum <= x < 2**31, 'Invalid '+name)
    return x


def occupied(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def phase(mask, between):
    return -1 if (mask & between).bit_count() & 1 else 1


def _en_terms(v, delta):
    """Keep the usual rounding except when squaring first loses precision."""
    out = v*v/delta
    tiny = (np.abs(v) < 2.**-511) & (v != 0.)
    if np.any(tiny):
        out[tiny] = (v[tiny]/delta[tiny])*v[tiny]
    return out


def spin_squared(basis, coeff, n, ms):
    """<S²> = Ms(Ms+1) + ||S+|psi>||², including states outside the selected space."""
    raised = {}
    for det, c in zip(basis, coeff):
        for i in occupied((det >> n) & ~det):
            target = det ^ (1 << i) ^ (1 << (i+n))
            sign = phase(det, (1 << (i+n)) - (1 << i))
            raised[target] = raised.get(target, 0.) + float(c)*sign
    return ms*(ms+1) + math.fsum(v*v for v in raised.values())


class Budget:
    def __init__(self, mb, seconds):
        self.start = time.monotonic()
        self.end = self.start + seconds
        self.bytes = mb*1024**2

    def check(self, estimate=0):
        check(time.monotonic() <= self.end, 'Selected CI time limit reached. Reduce the active space or raise maxSeconds.')
        check(estimate <= self.bytes, 'Increase memoryMB or reduce the active space, determinant count or replicas.')


class ConnectedSpace:
    """Cache only edges reached from selected determinants. Each target has
    a stable ID allocated in first-visit order. Edges remain in source order
    so accumulating a new coefficient vector preserves scalar rounding.
    """
    def __init__(self, model, edges):
        self.address = {}
        self.targets = []
        self.dst = np.empty(edges, dtype=np.int32)
        self.val = np.empty(edges)
        self.ends = [0]
        self.diag = np.empty(0)
        # A double excitation can be tested using two integer comparisons.
        # Its two fermionic signs combine by XOR on the remaining occupations.
        self.double_masks = None
        if model.n <= 32 and hasattr(np, 'bitwise_count'):
            remove, add, parity, values = [], [], [], []
            for (i,j),terms in model.doubles.items():
                for pair,between,v in terms:
                    remove.append((1<<i)|(1<<j))
                    add.append(pair)
                    parity.append(((1<<j)-(1<<i)) ^ between)
                    values.append(v)
            self.double_masks = tuple(np.asarray(x,dtype=np.uint64) for x in (remove,add,parity))
            self.double_values = np.asarray(values)

    def add(self, model, mask):
        ids = self.address
        start = self.ends[-1]
        values, dets = [], []
        if self.double_masks is None:
            singles = model.links(mask)
        else:
            singles = model.single_links(mask, list(occupied(mask)), 0.)
        for det,v in singles:
            dets.append(det)
            values.append(v)
        if self.double_masks is not None:
            remove, add, parity = self.double_masks
            occ = np.uint64(mask)
            ix = np.flatnonzero(((occ & remove)==remove) & ((occ & add)==0))
            left = occ ^ remove[ix]
            signs = np.bitwise_count(left & parity[ix]) & 1
            dets.extend((left | add[ix]).tolist())
            values.extend(np.where(signs,-self.double_values[ix],self.double_values[ix]).tolist())
        # A column has distinct targets. Keep discovery order while assigning
        # contiguous IDs and gathering the full column with native lookups.
        fresh = [det for det in dets if det not in ids]
        if fresh:
            ids.update(zip(fresh, range(len(ids), len(ids) + len(fresh))))
            self.targets.extend(fresh)
        end = start + len(dets)
        if dets:
            self.dst[start:end] = operator.itemgetter(*dets)(ids)
        self.val[start:end] = values
        self.ends.append(end)
        selected = model.index
        return ((det,v) for det,v in zip(dets,values) if det in selected)

    def column(self, i):
        a,b = self.ends[i:i+2]
        return self.dst[a:b], self.val[a:b]

    def external_mask(self, model):
        keep = np.ones(len(self.targets), dtype=bool)
        keep[[self.address[d] for d in model.basis if d in self.address]] = False
        return keep

    def diagonals(self, model):
        """Evaluate previously unseen EN denominators in blocks. Keep the
        scalar one-body and pair summation order, including exchange."""
        n, g = model.n, model.eri
        i0 = len(self.diag)
        if i0 == len(self.targets):
            return self.diag
        self.diag = np.concatenate((self.diag, np.empty(len(self.targets)-i0)))
        spin = np.arange(2*n)
        a,b = np.ix_(spin % n,spin % n)
        coulomb = g[a,a,b,b]
        exchange = np.where((spin[:,None]//n)==(spin[None,:]//n),g[a,b,b,a],0.)
        for first in range(i0,len(self.targets),4096):
            model.check()
            dets = self.targets[first:first+4096]
            if n <= 32:
                # Little-endian bytes and bits put alpha then beta occupations
                # in the very same order as the scalar low-bit iterator.
                words = np.asarray(dets, dtype='<u8').view(np.uint8).reshape(-1, 8)
                bits = np.unpackbits(words, axis=1, bitorder='little', count=2*n)
                occ = np.nonzero(bits)[1].reshape(len(dets), -1).T
            else:
                occ = np.asarray([list(occupied(d)) for d in dets]).T
            v = np.zeros(len(dets))
            for i in occ:
                v += model.h[i%n,i%n]
            for i,j in itertools.combinations(occ,2):
                v += coulomb[i,j]
                v -= exchange[i,j]
            self.diag[first:first+len(dets)] = v
        return self.diag

    def products(self, c):
        end = self.ends[-1]
        terms = np.repeat(c, np.diff(self.ends))
        terms *= self.val[:end]
        return self.dst[:end], terms

    def select(self, model, energy, c, threshold, variant, count):
        size = len(self.targets)
        dst, terms = self.products(c)
        if variant == 'shci':
            scores = np.zeros(size)
            np.maximum.at(scores, dst, np.abs(terms))
        else:
            sums = np.bincount(dst, weights=terms, minlength=size)
            delta = np.abs(energy - self.diagonals(model))
            scores = np.full(size, np.inf)
            np.divide(sums*sums, delta, out=scores, where=delta>=1e-12)
            tiny = (np.abs(sums) < 2.**-511) & (sums != 0.) & (delta >= 1e-12)
            scores[tiny] = (sums[tiny]/delta[tiny])*sums[tiny]
            scores[sums==0] = 0.
        eligible = np.flatnonzero(self.external_mask(model) & (scores>0) & (scores>=threshold))
        model.check(min(count,len(eligible))*384)
        # Partition only when needed. Include all boundary ties in determinant order.
        if count <= 0 or not len(eligible):
            return [], len(eligible)
        take = eligible
        if count < len(eligible):
            boundary = np.partition(scores[eligible], -count)[-count]
            take = eligible[scores[eligible]>=boundary]
        chosen = heapq.nsmallest(count, take, key=lambda i:(-scores[i],self.targets[i]))
        return [self.targets[i] for i in chosen], len(eligible)

    def deterministic(self, model, c, cutoff):
        """Order targets by first accepted edge, even for cancelling terms."""
        dst, terms = self.products(c)
        keep = self.external_mask(model)
        if not cutoff and np.all(c):
            return np.bincount(dst, weights=terms, minlength=len(keep)), np.flatnonzero(keep)
        # Use bounded columns. In particular, no edge-sized sort is needed.
        seen = ~keep
        order = np.empty(len(keep), dtype=np.int32)
        used = 0
        sums = np.zeros(len(keep))
        for i, amplitude in enumerate(c):
            if not amplitude:
                continue
            if i % 128 == 0:
                model.check()
            start, end = self.ends[i:i+2]
            ids, t = dst[start:end], terms[start:end]
            take = keep[ids] & (np.abs(t) >= cutoff)
            addr = ids[take]
            # Each target occurs at most once per source column.
            sums[addr] += t[take]
            fresh = addr[~seen[addr]]
            order[used:used+len(fresh)] = fresh
            used += len(fresh)
            seen[addr] = True
        return sums, order[:used]

    def exact_pt2(self, model, energy, c, seed):
        sums, order = self.deterministic(model, c, 0.)
        nonzero = order[sums[order]!=0.]
        delta = energy - self.diagonals(model)[nonzero]
        nearest = float(np.min(np.abs(delta))) if len(delta) else None
        if nearest is not None and nearest < 1e-12:
            return None, None, dict(reason='Degenerate EN denominator. Expand the variational space.')
        v = sums[nonzero]
        total = float(np.cumsum(_en_terms(v,delta))[-1]) if len(v) else 0.
        return total, 0., dict(deterministicPartHa=total, deterministicTargets=len(order),
            sampledTargets=0, positiveDenominators=int((delta>0).sum()), nearestDenominatorHa=nearest,
            cutoffHa=0., independentPairs=0, samplesPerReplica=0, seed=seed)

    def replica_pt2(self, model, energy, c, cutoff, counts, draws, p, seed):
        """Project sampled columns and reduce replica pairs in discovery order."""
        sums, large = self.deterministic(model, c, cutoff)
        pairs = len(counts)//2
        external = self.external_mask(model)
        seen = np.zeros(len(external),dtype=bool)
        tail = np.zeros((len(external),len(counts)))
        order = np.empty(len(external), dtype=np.int32)
        used = 0
        for i, hist in enumerate(counts.T):
            model.check()
            if not np.any(hist):
                continue
            dst, v = self.column(i)
            take = external[dst] & (np.abs(v*c[i]) < cutoff)
            addr = dst[take]
            scale = hist * (float(c[i])/(draws*p[i]))
            tail[addr] += v[take,None] * scale
            fresh = addr[~seen[addr]]
            order[used:used+len(fresh)] = fresh
            used += len(fresh)
            seen[addr] = True
        small = order[:used]
        # Only targets with no deterministic key follow the large terms.
        external[large] = False
        use = large[(sums[large] != 0.) | seen[large]]
        keys = np.concatenate((use, small[external[small]]))
        delta = energy - self.diagonals(model)[keys]
        nearest = float(np.min(np.abs(delta))) if len(delta) else None
        if nearest is not None and nearest < 1e-12:
            return None, None, dict(reason='Degenerate EN denominator. Expand the variational space.')
        # Start from +0.0 like the scalar estimator, including all-tail runs.
        total = 0. + float(np.cumsum(_en_terms(sums[keys],delta))[-1]) if len(keys) else 0.
        correction = np.zeros(pairs)
        sampled = keys[seen[keys]]
        # Keep the temporary replica slabs within the reserved workspace.
        block = max(1, min(2048, len(external)//pairs, 65536//pairs))
        for first in range(0, len(sampled), block):
            model.check()
            ids = sampled[first:first+block]
            pair_values = tail[ids]
            x, y = pair_values[:, ::2], pair_values[:, 1::2]
            terms = (sums[ids,None]*(x+y) + x*y)/(energy-self.diag[ids,None])
            terms[0] += correction
            # A reduction by np.sum can change the last bit of the error bar.
            np.cumsum(terms, axis=0, out=terms)
            correction = terms[-1].copy()
        se = float(np.std(correction,ddof=1)/math.sqrt(pairs))
        return total + float(np.mean(correction)), se, dict(
            deterministicPartHa=total, deterministicTargets=len(large), sampledTargets=len(small),
            positiveDenominators=int((delta>0).sum()), nearestDenominatorHa=nearest, cutoffHa=cutoff,
            independentPairs=pairs, samplesPerReplica=draws, seed=seed)


class Determinants:
    """Sparse Slater–Condon columns, alpha spin orbitals followed by beta."""
    def __init__(self, h, eri, electrons, budget):
        n = len(h)
        self.n = n
        self.na, self.nb = electrons
        self.dimension = math.comb(n,self.na)*math.comb(n,self.nb)
        self.budget = budget
        self.h, self.eri = h, eri
        self.diagonal = functools.lru_cache(maxsize=max(128, budget.bytes//4096))(self._diag)
        self.singles = {}
        self.doubles = {}
        self.per_external = 240 + n//4
        self.base = 32*n**4 + (2*math.comb(n,2)**2+n**4)*224 + 64*n**3
        budget.check(self.base)
        # Single excitations share their Coulomb and same-spin exchange contractions.
        for i in range(2*n):
            spin, p = divmod(i,n)
            self.singles[i] = []
            for a in range(spin*n,(spin+1)*n):
                if a == i:
                    continue
                q = a % n
                interactions = tuple(float(eri[q,p,k%n,k%n] - (eri[q,k%n,k%n,p] if k//n == spin else 0))
                                     for k in range(2*n))
                self.singles[i].append((1 << a, (1 << a) ^ (1 << i),
                                        ((1 << a)-1) ^ ((1 << i)-1), float(h[q,p]), interactions))
        # Double amplitudes are independent of spectator occupations. Sort by
        # magnitude once so each subsequent heat-bath scan can stop early.
        for i,j in itertools.combinations(range(2*n), 2):
            budget.check()
            terms = []
            for a in range(i//n*n, (i//n+1)*n):
                for b in range(max(a+1,j//n*n), (j//n+1)*n):
                    if i in (a,b) or j in (a,b):
                        continue
                    v = float(eri[a%n,i%n,b%n,j%n])
                    if i//n == j//n:
                        v -= float(eri[a%n,j%n,b%n,i%n])
                    if v:
                        terms.append(((1<<a)|(1<<b), (1<<b)-(1<<a), v))
            self.doubles[i,j] = sorted(terms, key=lambda x:-abs(x[2]))
        self.index = {}
        self.basis = []
        self.cache = None
        self.cache_cost = 0
        self.rows, self.cols, self.values = array('q'), array('q'), array('d')

    def enable_cache(self, maximum):
        # Upper bound on spin-conserving single and double connections.
        if self.h.dtype != np.float64 or self.eri.dtype != np.float64:
            return
        a,b = self.na,self.nb
        x,y = self.n-a,self.n-b
        degree = a*x + b*y + a*b*x*y + math.comb(a,2)*math.comb(x,2) + math.comb(b,2)*math.comb(y,2)
        edges = degree * min(self.dimension,maximum)
        # Include temporary products, target dictionary, masks and diagonal blocks.
        cost = (48*edges + self.per_external*min(self.dimension,edges) + 128*degree
                + 4096*128*self.n + 192*sum(map(len,self.doubles.values())))
        # A cache must never displace the sparse variational matrix.
        rows = min(self.dimension,maximum)
        matrix_cost = 128*min(edges,rows*(rows-1)//2) + 2432*rows
        spare = self.budget.bytes - self.base
        if 0 < edges < 2**31 and cost <= spare//3 and cost+matrix_cost <= spare:
            self.cache = ConnectedSpace(self,edges)
            self.cache_cost = cost

    def drop_cache(self):
        self.cache = None
        self.cache_cost = 0

    def memory_estimate(self):
        return self.base + 128*len(self.values) + 2048*len(self.basis) + self.cache_cost

    def check(self, extra=0):
        self.budget.check(self.memory_estimate() + extra)

    def _diag(self, mask):
        n, g = self.n, self.eri
        occ = list(occupied(mask))
        value = sum(self.h[i%n,i%n] for i in occ)
        for i,j in itertools.combinations(occ,2):
            value += g[i%n,i%n,j%n,j%n]
            if i//n == j//n:
                value -= g[i%n,j%n,j%n,i%n]
        return float(value)

    def single_links(self, mask, occ, cutoff):
        spectators = operator.itemgetter(*occ) if len(occ) > 1 else None
        for i in occ:
            left = mask ^ (1 << i)
            for bit, flip, parity, h, interaction in self.singles[i]:
                if mask & bit:
                    continue
                v = h + (sum(spectators(interaction)) if spectators else interaction[i])
                if v and abs(v) >= cutoff:
                    yield mask ^ flip, v * phase(left, parity)

    def links(self, mask, cutoff=0):
        occ = list(occupied(mask))
        yield from self.single_links(mask,occ,cutoff)
        for i,j in itertools.combinations(occ,2):
            left = mask ^ (1<<i) ^ (1<<j)
            sign = phase(left, (1<<j)-(1<<i))
            for pair, parity, v in self.doubles[i,j]:
                if abs(v) < cutoff:
                    break
                if not (pair & left):
                    yield left | pair, v * sign * phase(left, parity)

    def grow(self, additions):
        for mask in additions:
            self.check()
            row = len(self.basis)
            links = self.cache.add(self,mask) if self.cache is not None else self.links(mask)
            for target, v in links:
                col = self.index.get(target)
                if col is not None:
                    self.rows.append(row)
                    self.cols.append(col)
                    self.values.append(v)
            self.index[mask] = row
            self.basis.append(mask)

    def ground(self, previous=None):
        self.check()
        size = len(self.basis)
        lower = sparse.csr_matrix((np.asarray(self.values), (self.rows, self.cols)), shape=(size,size))
        matrix = lower + lower.T + sparse.diags([self.diagonal(d) for d in self.basis])
        if size <= 48:
            eig, vec = np.linalg.eigh(matrix.toarray())
        else:
            start = np.random.default_rng(42).standard_normal(size)
            if previous is not None:
                start *= 1e-5
                start[:len(previous)] += previous
            eig, vec = eigsh(matrix, k=1, which='SA', v0=start, tol=1e-12)
        e, c = float(eig[0]), vec[:,0]
        residual = float(np.linalg.norm(matrix @ c - e*c))
        check(math.isfinite(e) and residual <= 1e-8, 'Selected-space diagonalization failed the residual check')
        return e, c, residual, int(matrix.nnz)

    def external(self, coefficients, cutoff, mode):
        scores = {}
        for det, c in zip(self.basis, coefficients):
            self.check(len(scores)*self.per_external)
            c = float(c)
            if c == 0:
                continue
            # Test the rounded product exactly below. Pad the early stop by
            # one ulp so a term on the deterministic boundary cannot be lost.
            stop = math.nextafter(cutoff/abs(c), 0.) if cutoff else 0.
            for other, v in self.links(det, stop):
                if other in self.index:
                    continue
                term = c*v
                if abs(term) < cutoff:
                    continue
                if mode == 'max':
                    scores[other] = max(scores.get(other, 0.), abs(term))
                else:
                    scores[other] = scores.get(other, 0.) + term
        self.check(len(scores)*self.per_external)
        return scores

    def select(self, e, c, threshold, variant, count):
        if self.cache is not None:
            return self.cache.select(self,e,c,threshold,variant,count)
        if variant == 'shci':
            scores = self.external(c, threshold, 'max')
        else:
            scores = self.external(c, 0., 'sum')
            for i,(det,v) in enumerate(scores.items()):
                if i % 1024 == 0:
                    self.check()
                delta = abs(e-self.diagonal(det))
                if not v:
                    scores[det] = 0.
                elif delta < 1e-12:
                    scores[det] = math.inf
                else:
                    scores[det] = v*v/delta if abs(v) >= 2.**-511 else (v/delta)*v
        eligible = sum(1 for v in scores.values() if v and v >= threshold)
        self.check(min(count,eligible)*384 + len(scores)*self.per_external)
        chosen = heapq.nsmallest(count, (d for d in scores if scores[d] and scores[d] >= threshold),
                                 key=lambda d: (-scores[d],d))
        return chosen, eligible

    def pt2(self, energy, c, cutoff, draws, replicas, seed):
        """EN-PT2 on all external singles/doubles. No selection cutoff in the denominator sum."""
        if self.cache is not None and not cutoff:
            return self.cache.exact_pt2(self,energy,c,seed)
        if self.cache is not None:
            # Only cache sampled tails when the worst-case storage fits.
            # Otherwise keep the original streaming estimator available.
            ext = len(self.cache.targets)
            degree = max(np.diff(self.cache.ends),default=0)
            extra = (2*self.per_external+128+16*replicas)*ext + (128+32*len(c)+48*int(degree))*replicas
            if self.memory_estimate()+extra > self.budget.bytes:
                self.drop_cache()
        large = self.external(c, cutoff, 'sum') if self.cache is None else {}
        inexact = cutoff > 0
        pairs = replicas if inexact else 1
        self.check(len(large)*self.per_external + pairs*(128 + 32*len(c)))
        correction = np.zeros(pairs)
        intruders = 0
        nearest = None
        small = {}
        fixed_memory = len(large)*self.per_external + 128*pairs
        if inexact:
            # For each source generate 2 independent count vectors per pair.
            # E[X_a] equals the omitted amplitude. E[X_a Y_a] equals its square.
            p = abs(c)/np.sum(abs(c))
            # The last multinomial category absorbs probability roundoff.
            # Move tiny final weights aside so a nominal zero stays zero.
            anchor = int(np.argmax(p)) if p[-1] < 1e-12 else len(p)-1
            p[anchor], p[-1] = p[-1], p[anchor]
            counts = np.random.default_rng(seed).multinomial(draws, p, size=2*pairs)
            counts[:,[anchor,-1]] = counts[:,[-1,anchor]]
            p[anchor], p[-1] = p[-1], p[anchor]
            fixed_memory += counts.nbytes
            if self.cache is not None:
                return self.cache.replica_pt2(self,energy,c,cutoff,counts,draws,p,seed)
            small = self.sampled_tail(c,cutoff,counts,draws,p,fixed_memory,pairs)
        deterministic = 0.
        keys = itertools.chain(large, (k for k in small if k not in large))
        for i,target in enumerate(keys):
            if i % 1024 == 0:
                self.check()
            d = large.get(target, 0.)
            tail = small.get(target)
            if d == 0 and tail is None:
                continue
            diag = self.diagonal(target)
            delta = energy - diag
            nearest = abs(delta) if nearest is None else min(nearest,abs(delta))
            if abs(delta) < 1e-12:
                return None, None, dict(reason='Degenerate EN denominator. Expand the variational space.')
            intruders += int(delta > 0)
            deterministic += d*d/delta if abs(d) >= 2.**-511 else (d/delta)*d
            if tail is not None:
                x,y = tail[::2],tail[1::2]
                correction += (d*(x+y) + x*y)/delta
        se = float(np.std(correction,ddof=1)/math.sqrt(pairs)) if inexact else 0.
        return deterministic + float(np.mean(correction)), se, dict(
            deterministicPartHa=deterministic, deterministicTargets=len(large), sampledTargets=len(small),
            positiveDenominators=intruders, nearestDenominatorHa=nearest, cutoffHa=cutoff,
            independentPairs=replicas if inexact else 0, samplesPerReplica=draws if inexact else 0, seed=seed)

    def sampled_tail(self,c,cutoff,counts,draws,p,fixed_memory,pairs):
        small = {}
        for i,det in enumerate(self.basis):
            hist = counts[:,i]
            if not np.any(hist):
                continue
            scale = hist * (float(c[i])/(draws*p[i]))
            for target, v in self.links(det):
                if target in self.index or abs(v*float(c[i])) >= cutoff:
                    continue
                if target in small:
                    small[target] += v*scale
                else:
                    small[target] = v*scale
            self.check(fixed_memory + len(small)*(self.per_external + 128 + 16*pairs))
        return small


def prepare_molecule(spec, budget):
    from pyscf import gto, scf, mcscf, ao2mo
    atoms = spec.get('atoms')
    check(isinstance(atoms,list) and atoms, 'Enter a molecular geometry')
    geometry = []
    for atom in atoms:
        check(isinstance(atom, dict) and set(atom)=={'el','x','y','z'}
              and isinstance(atom['el'],str) and re.fullmatch('[A-Z][a-z]?',atom['el'])
              and all(type(atom[k]) in (float,int) and math.isfinite(atom[k]) and abs(atom[k]) < 1e6 for k in 'xyz'),
              'Provide element symbols and Cartesian coordinates in Å')
        geometry.append((atom['el'],[atom[k] for k in 'xyz']))
    basis = spec.get('basis','sto-3g')
    check(isinstance(basis,str) and re.fullmatch(r'[A-Za-z0-9+*(),_.-]{1,100}',basis)
          and basis.lower().replace('-','').replace('_','') in gto.basis.ALIAS, 'Choose a PySCF molecular basis alias')
    charge = integer(spec.get('charge',0),'charge',-1000)
    spin = integer(spec.get('multiplicity',1),'multiplicity') - 1
    n = integer(spec.get('activeOrbitals'),'activeOrbitals')
    ne = integer(spec.get('activeElectrons'),'activeElectrons')
    mol = gto.M(atom=geometry,basis=basis,unit='Angstrom',charge=charge,spin=spin,
                max_memory=spec['memoryMB'],verbose=0)
    core = (mol.nelectron-ne)//2
    na,nb = (ne+spin)//2,(ne-spin)//2
    check((ne-spin)%2==0 and core>=0 and 0 <= nb <= na <= n and core+n <= mol.nao,
          'Check occupancy, molecular charge, active space and multiplicity')
    budget.check(32*mol.nao**2 + 24*n**4 + 16*(n*mol.nao)**2)
    mf = scf.ROHF(mol) if spin else scf.RHF(mol)
    mf.chkfile = None  # The active-space transform consumes the in-memory orbitals.
    mf.conv_tol = 1e-11
    mf.max_cycle = 100
    mf.callback = lambda _: budget.check()
    mf.kernel()
    budget.check()
    check(mf.converged and np.isfinite(mf.e_tot), 'Reference SCF did not converge')
    cas = mcscf.CASCI(mf,n,(na,nb))
    indices = spec.get('activeMOIndices', list(range(core+1,core+n+1)))
    check(isinstance(indices,list) and len(indices)==n and
          all(type(i) is int and 1 <= i <= mol.nao for i in indices) and len(set(indices)) == n,
          'Use distinct 1-based spatial MO indices')
    outside = [i for i in range(mol.nao) if i+1 not in indices]
    occ = mf.mo_occ
    check(all(occ[i]==2 for i in outside[:core]) and all(occ[i]==0 for i in outside[core:]),
          'The inactive orbitals must be doubly occupied or empty')
    cas.mo_coeff = mf.mo_coeff[:,outside[:core]+[i-1 for i in indices]+outside[core:]]
    reference = sum((1 << p if occ[i-1] else 0) + (1 << (p+n) if occ[i-1]==2 else 0)
                    for p,i in enumerate(indices))
    h,offset = cas.get_h1eff()
    eri = ao2mo.restore(1,cas.get_h2eff(),n)
    budget.check()
    return h, eri, float(offset), (na,nb), reference, dict(
        reference='ROHF' if spin else 'RHF', referenceEnergyHa=float(mf.e_tot), activeMOIndices=indices,
        frozenOrbitals=core, basis=basis, alphaElectrons=na, betaElectrons=nb)


DEFAULTS = dict(variant='cipsi', charge=0, multiplicity=1, basis='sto-3g',
                selectionThresholdHa=1e-4, maxIterations=12, maxDeterminants=5000, batchSize=256,
                pt2ThresholdHa=0.001, samples=2000, replicas=12, seed=42, compareCASCI=False,
                cores=1, memoryMB=1024, maxSeconds=120)


def calculate(spec):
    from pyscf import lib, fci, __version__
    check(isinstance(spec,dict) and spec.get('kind') == 'selectedCI','Expected kind=selectedCI')
    unknown = set(spec) - set(DEFAULTS) - {'kind','atoms','activeElectrons','activeOrbitals','activeMOIndices'}
    check(not unknown, 'Unknown Selected CI options: ' + ', '.join(sorted(unknown)))
    s = {**DEFAULTS, **spec}
    variant = s['variant']
    check(variant in ('cipsi','shci'), 'Use cipsi or shci')
    check(type(s['compareCASCI']) is bool, 'compareCASCI must be boolean')
    for key in ('cores','memoryMB','maxSeconds','batchSize','maxIterations','maxDeterminants','samples'):
        integer(s[key],key)
    integer(s['replicas'],'replicas',2)
    integer(s['seed'],'seed',0)
    threshold = unsigned(s['selectionThresholdHa'],'selectionThresholdHa')
    cutoff = unsigned(s['pt2ThresholdHa'],'pt2ThresholdHa') if variant=='shci' else 0.
    budget = Budget(s['memoryMB'],s['maxSeconds'])
    warnings = []
    if variant == 'cipsi' and set(spec).intersection({'pt2ThresholdHa','samples','replicas','seed'}):
        warnings.append('CIPSI evaluates the complete connected EN sum. Sampling controls only apply to SHCI.')
    with lib.with_omp_threads(s['cores']):
        h,eri,offset,sector,hf,info = prepare_molecule(s,budget)
        n = len(h)
        model = Determinants(h,eri,sector,budget)
        model.enable_cache(min(s['maxDeterminants'],1+s['batchSize']*(s['maxIterations']-1)))
        check(abs(model.diagonal(hf)+offset-info['referenceEnergyHa']) < 1e-7, 'HF determinant energy mismatch')
        model.grow([hf])
        state = None
        last = math.inf
        history = []
        termination = 'iteration budget'
        for iteration in range(1, s['maxIterations']+1):
            energy, state, residual, nnz = model.ground(state)
            check(energy <= last+1e-9, 'Variational energy increased. Check the CI solver residual.')
            count = len(model.basis)
            available = min(s['batchSize'],s['maxDeterminants']-count)
            if iteration==s['maxIterations']:
                available = 0
            new, eligible = model.select(energy,state,threshold,variant,available)
            history.append([iteration,count,energy+offset,None if math.isinf(last) else last-energy,eligible,residual])
            last = energy
            if eligible == 0:
                termination = 'selection threshold'
                break
            if count >= s['maxDeterminants']:
                termination = 'determinant budget'
                break
            if not new:
                break
            model.grow(new)
        if termination != 'selection threshold':
            warnings.append(f'Stopped at the {termination} with {eligible} eligible determinants remaining.')
        delta, err, pt = model.pt2(energy,state,cutoff,s['samples'],s['replicas'],s['seed'])
        model.drop_cache()
        if delta is None:
            warnings.append(pt['reason'])
        if pt.get('positiveDenominators'):
            warnings.append('External diagonals below the variational energy. Check for intruders before interpreting PT2.')
        if pt.get('nearestDenominatorHa') is not None and pt['nearestDenominatorHa'] < 1e-4:
            warnings.append('Near-degenerate external determinants. Tighten the selection threshold.')
        if cutoff:
            warnings.append('Paired-replica standard error estimates sampling noise only. Repeat with other seeds and more samples.')
        s2 = spin_squared(model.basis,state,n,(sector[0]-sector[1])/2)
        spin = (s['multiplicity']-1)/2
        if abs(s2 - spin*(spin+1)) > 1e-4:
            warnings.append('The variational wavefunction is not a pure target-spin state. Check spin and active orbitals.')
        evar = energy + offset
        corrected = evar + delta if delta is not None else None
        exact = None
        exact_s2 = None
        if s['compareCASCI']:
            # Independent PySCF determinant addresses and Hamiltonian contraction.
            # Use the same frozen core and transformed integrals as the selected calculation.
            model.check(8*model.dimension*48 + n**4*32)
            solver = fci.direct_spin1.FCI()
            solver.max_memory = s['memoryMB']
            solver.conv_tol = 1e-12
            solver.max_cycle = 150
            exact, coeff = solver.kernel(h,eri,n,sector,ecore=offset)
            exact = float(exact)
            budget.check()
            check(solver.converged and math.isfinite(exact), 'CASCI check did not converge')
            exact_s2 = float(solver.spin_square(coeff,n,sector)[0])
            check(evar >= exact - 2e-8, 'Selected energy is below the CASCI variational bound')
            if abs(exact_s2-s2) > 1e-3:
                warnings.append('CASCI and selected CI have different spin expectation values. Check state identity.')
        warnings.append('Fixed spatial orbitals and fixed spin projection. The PT2-corrected energy is not a variational bound.')
        budget.check()
        top = []
        for i in heapq.nlargest(min(12,count),range(count),key=lambda j:abs(state[j])):
            det = model.basis[i]
            top.append(dict(alpha=[p+1 for p in occupied(det & ((1<<n)-1))],
                            beta=[p+1 for p in occupied(det >> n)], weight=float(state[i]**2)))
        series = [dict(label='Variational CI', values=[r[2] for r in history])]
        if exact is not None:
            series.append(dict(label='CASCI',values=[exact]*len(history)))
        return dict(kind='selectedCI', format='aether.selected-ci.v1', variant=variant,
                    engine='Aether selected CI / PySCF '+__version__+' integrals', **info,
                    activeElectrons=s['activeElectrons'],activeOrbitals=n, cores=s['cores'],
                    selectionThresholdHa=threshold, selectionConverged=eligible==0, termination=termination,
                    iterations=iteration, determinants=count, spaceDimension=model.dimension, sparseNonzeros=nnz,
                    residualHa=residual, variationalEnergyHa=evar, pt2Ha=delta, pt2StdErrHa=err,
                    correctedEnergyHa=corrected, pt2=pt, exactEnergyHa=exact, exactSpinSquared=exact_s2,
                    variationalErrorHa=evar-exact if exact is not None else None,
                    correctedErrorHa=corrected-exact if exact is not None and corrected is not None else None,
                    spinSquared=s2, leadingDeterminants=top, warnings=warnings,
                    elapsedSeconds=time.monotonic()-budget.start,
                    table=dict(columns=['Iteration','Determinants','E variational (Ha)','Energy drop (Ha)',
                                        'Eligible','CI residual (Ha)'],rows=history),
                    plots=[dict(title='CI convergence',xLabel='Determinants',yLabel='Energy (Ha)',
                                x=[r[1] for r in history],series=series)])


if __name__ == '__main__':
    try:
        job = json.loads(sys.stdin.buffer.read().decode('utf-8-sig'))
        with contextlib.redirect_stdout(sys.stderr):
            result = calculate(job)
        print(json.dumps(result,allow_nan=False))
    except Exception as exc:
        sys.exit(str(exc) or type(exc).__name__)
