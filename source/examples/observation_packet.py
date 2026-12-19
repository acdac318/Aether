"""Synthetic two-channel H/D example. Writes JSON to standard output only."""
import json
import numpy as np
from aether_research.observation_wave import convergence


def crossing(refinement):
    nx, ny = 64*refinement, 16*refinement
    x = np.linspace(-3., 3., nx, endpoint=False)
    y = np.linspace(-1.4, 1.4, ny, endpoint=False)
    X, Y = np.meshgrid(x, y, indexing="ij")
    v = np.empty((nx, ny, 2, 2))
    v[..., 0, 0] = -.25*X + .35*(Y-.12)**2
    v[..., 1, 1] = +.25*X + .35*(Y+.12)**2
    v[..., 1, 0] = v[..., 0, 1] = .06*np.exp(-(X/.44)**2)*(1+.45*Y)
    return dict(axes=[dict(min=-3., max=3., points=nx), dict(min=-1.4, max=1.4, points=ny)],
                states=2, potential=v, initial=dict(state=0, center=[0, 0], forceConstants=[.25, .7]),
                dt=.32, duration=70.4, stride=5,
                products=[dict(name="left", axis=0, state=1, side="left", start=-1.2, strength=.9),
                          dict(name="right", axis=0, state=0, side="right", start=1.2, strength=.9)],
                detectors=[dict(name="window", axis=0, state=1, weights=np.exp(-.5*((x+.8)/.18)**2))])


def replay(mass):
    result = convergence(crossing(1), None, dict(masses=[mass, 1.], temperature=0), crossing(2))
    fine = result.pop("refined")
    series = [[p["time"], p["detectors"]["window"]] for p in fine["trace"]]
    return dict(products=fine["products"], survival=fine["survival"], metadata=fine["metadata"],
                peak=max(series, key=lambda row: row[1]), windowTimeFsAndPopulation=series, refinement=result)


if __name__ == "__main__":
    print(json.dumps({name: replay(mass) for name, mass in (("H", 1.007825), ("D", 2.014102))},
                     indent=2, allow_nan=False))
