"""Backend-neutral scalar decisions. No AO arrays, orbital transfers or GPU imports."""
import math
from statistics import median


def reached(delta, residual, energy_tolerance, residual_tolerance):
    """Callers supply the residual definition appropriate for their Hamiltonian."""
    return bool(delta is not None and residual is not None and residual>=0
                and abs(delta)<energy_tolerance and residual<residual_tolerance)


def trend(values, angle, gap, target):
    """Estimate cycles from local contractions. A heuristic, not confidence."""
    last = max(float(values[-1]), 1e-30)
    values = values[-5:]
    ratios = [b / max(a, 1e-30) for a,b in zip(values[:-1], values[1:])][-4:]
    rate = float(median(ratios)) if ratios else .65
    if last < target:
        kind = 'small'
    elif len(ratios) >= 2 and (ratios[-1] > 4 or min(ratios[-2:]) > 1.22):
        kind = 'diverging'
    elif angle < -.65 and ratios and ratios[-1] > .68:
        kind = 'oscillating'
    elif len(ratios) >= 4 and rate > .91:
        kind = 'stalled'
    else:
        kind = 'contracting' if ratios else 'initial'
    remaining = None if rate >= 1 and last > target else max(0, math.ceil(
        math.log(max(1, last/target)) / -math.log(min(.999, max(rate, .01)))))
    close = max(0., 1 - gap/.12)
    risk = min(1., .42*close + .28*min(1.,rate) + .30*(kind in ('oscillating','stalled','diverging')))
    return kind, remaining, risk


class StageAudit:
    """Bounded scalar diagnostics for standard CPU and device SCF callbacks.

    Only read the last reported residual. Reading each GPU scalar during the
    loop would add synchronizations. No density or orbital array is retained.
    """
    def __init__(self):
        self.energy=None
        self.delta=None
        self.norm=None

    def observe(self, energy, env):
        previous=self.energy
        self.energy=energy
        self.delta=energy-previous if previous is not None else None
        value=env.get("norm_gorb")
        self.norm=value if value is not None and getattr(value,"ndim",0)==0 else None

    def report(self, tolerance, grad):
        if self.norm is None or self.delta is None:return None
        norm=float(self.norm)
        if not math.isfinite(norm) or norm<0 or not math.isfinite(self.delta):
            raise ValueError("Invalid SCF callback residual")
        limit=float(grad if grad is not None else math.sqrt(tolerance))
        return dict(deltaHa=self.delta,orbitalGradient=norm,
                    energyTolerance=tolerance,gradientTolerance=limit,
                    withinTolerance=reached(self.delta,norm,tolerance,limit),
                    source="last two SCF callbacks")
