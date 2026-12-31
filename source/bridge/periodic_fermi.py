"""Spin-restricted finite-temperature filling of a periodic band spectrum."""
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit


def _real_array(value, ndim, name):
    try:
        array = np.asarray(value)
        if array.ndim != ndim or not array.size or array.dtype.kind not in "iuf":
            raise ValueError
        array = array.astype(float, copy=False)
        if not np.all(np.isfinite(array)):
            raise ValueError
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"Invalid {name}: expected finite real values") from error
    return array


def fermi_occupations(energies_ha, electrons, width_ha, weights=None):
    """Return (spin-summed occupations, chemical potential in Ha, S/k_B per cell).

    energies_ha has shape (k points, bands). The positive width is k_B T in
    Hartree. Weights integrate one Brillouin zone and default to equal weights.
    Each occupation lies in [0, 2] and does not include the integration weight.
    """
    energies = _real_array(energies_ha, 2, "band energies")
    nk, nb = energies.shape
    target = float(_real_array(electrons, 0, "electrons"))
    width = float(_real_array(width_ha, 0, "width_ha"))
    if not 0 < target < 2 * nb or width <= 0:
        raise ValueError("Require 0 < electrons < 2 * bands and positive width_ha")
    if weights is None:
        w = np.full(nk, 1.0 / nk)
    else:
        w = _real_array(weights, 1, "k weights")
        if w.size != nk or np.any(w < 0) or np.any(w > 1 + 1e-12):
            raise ValueError("Require one nonnegative normalized weight per k point")
        total = math.fsum(w)
        if abs(total - 1) > 1e-12:
            raise ValueError("Require k weights summing to one")
        w = w / total

    # Split near the zero-T filling. Counting thermal holes against excited
    # electrons avoids subtracting two nearly equal totals in a cold insulator.
    index = np.argsort(energies, axis=None)
    index = index[w[index // nb] > 0]
    levels = energies.ravel()[index]
    capacity = 2 * w[index // nb]
    cut = int(np.argmin(np.abs(np.r_[0., np.cumsum(capacity)] - target)))
    excess = target - math.fsum(capacity[:cut])
    if cut == len(levels):
        excess = target - 2 * nb
    if 0 < cut < len(levels) and abs(excess) <= 8 * np.finfo(float).eps * target:
        excess = 0.
        reference = 0.5 * levels[cut - 1] + 0.5 * levels[cut]
    else:
        reference = levels[cut if excess > 0 else cut - 1]

    # Solve for (mu - reference)/kBT so narrow widths retain precision even
    # with a large common energy offset. Treat saturated tails in log space.
    with np.errstate(over="ignore", under="ignore"):
        x = (levels - reference) / width
        log_capacity = np.log(capacity)
        extra = math.log(abs(excess)) if excess else -np.inf

        def balance(shift):
            particles = np.logaddexp.reduce(
                log_capacity[cut:] - np.logaddexp(0., x[cut:] - shift),
                initial=extra if excess < 0 else -np.inf)
            holes = np.logaddexp.reduce(
                log_capacity[:cut] - np.logaddexp(0., shift - x[:cut]),
                initial=extra if excess > 0 else -np.inf)
            if particles == holes:
                return 0.
            return math.tanh(0.5 * (particles - holes))

        bound = 1.
        while bound < 2048 and (balance(-bound) > 0 or balance(bound) < 0):
            bound *= 2
        shift = brentq(balance, -bound, bound, xtol=1e-14)
        mu = float(reference) + width * shift
        z = (energies - reference) / width - shift
        occ = 2 * expit(-z)
        # s(p) = log(1+exp(-|z|)) + |z|/(1+exp(|z|)), including |z|=inf.
        a = np.abs(z)
        tail = np.exp(-a)
        s = np.log1p(tail) + np.multiply(a, tail, out=np.zeros_like(a),
                                        where=np.isfinite(a)) / (1 + tail)
        entropy = float(2 * (w @ s.sum(axis=1)))
    count = float(w @ occ.sum(axis=1))
    if not (math.isfinite(mu) and math.isfinite(entropy) and np.all(np.isfinite(occ))
            and math.isclose(count, target, rel_tol=1e-12, abs_tol=1e-12)):
        raise ValueError("Fermi filling failed to produce finite, charge-conserving results")
    return occ, mu, entropy
