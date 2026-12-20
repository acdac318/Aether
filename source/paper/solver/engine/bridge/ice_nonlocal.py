"""Γ-point GTH nonlocal projectors in the original (nonorthogonal) AO basis."""
import numpy as np


def nonlocal_pp(cell, check):
    """Return V_nl only, without allocating atom × FFT or FFT × AO arrays.

    The local contribution and kinetic operator must be added by the caller
    before the change of AO basis. The analytic integrals avoid truncating
    projector overlaps on the potential grid. Their lattice-image sums still
    need a real-space cutoff, so tighten that separately on a shallow copy.
    """
    from pyscf.pbc.gto.cell import estimate_rcut
    from pyscf.pbc.gto.pseudo.pp_int import get_pp_nl

    check()
    n = cell.nao_nr()
    if not any(proj[1] for pp in cell._pseudo.values() for proj in pp[5:]):
        return np.zeros((n, n), dtype=np.float64)
    target = cell.copy(deep=False)
    target.precision = min(cell.precision, 1e-13)
    target.rcut = max(cell.rcut, estimate_rcut(target))
    result = np.asarray(get_pp_nl(target))
    check()
    if result.shape != (n, n) or result.dtype != np.float64 or not np.isfinite(result).all():
        raise ValueError('Expected a finite real FP64 Gamma nonlocal pseudopotential')
    if np.max(np.abs(result - result.T)) > 1e-12:
        raise ValueError('Asymmetric Gamma nonlocal pseudopotential')
    return result
