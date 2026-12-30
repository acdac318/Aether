"""Fitted-integral core shared by HF, DFT, MP2, excited states, geometry optimisation and vibrations."""
from .core import Surface, gradient, optimise, solve, supported
from .native import LIB as native_library

__all__ = ["Surface", "excite", "gradient", "hessian", "mp2", "native_library", "optimise", "response_fits", "solve", "supported"]


def response_fits(mf, field, nuclei=0):
    """Whether the response arrays, with the first derivatives for a number of nuclei, fit in the requested memory."""
    n, o, spins = mf.mol.nao, max(mf.mol.nelec), len(field.ne)
    words = (n-o)**2+3*n*o+(1.5*nuclei*o*o if field.a else 0)
    return 8e-6*field.coul.q*words*spins < .9*mf.mol.max_memory


def excite(mf, field, roots=5, tda=True):
    """Lowest excitation energies in eV, oscillator strengths, transition dipoles and amplitudes."""
    from .core import team
    from .response import Response
    with team(mf.mol.nao):
        return Response(mf, field).excite(roots, tda)


def hessian(mf, field):
    """Analytic Hessian. Meta-GGA functionals and molecules beyond the memory use differences of analytic gradients."""
    from .vibration import differences, hessian as analytic
    if field.ks and field.fine.nv > 4 or not response_fits(mf, field, mf.mol.natm):
        return differences(mf)
    return analytic(mf, field)


def mp2(mf, frozen=0, same=1., opposite=1.):
    """RI-MP2 correlation energy of a solution with accurate virtual orbitals, and its two spin parts."""
    from .correlated import mp2
    return mp2(mf, frozen, same, opposite)
