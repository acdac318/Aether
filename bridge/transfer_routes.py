"""Rank unconstrained Euclidean paths reached from simultaneous and ordered transfers."""
from itertools import permutations
from pathlib import Path
import runpy
import time

import numpy as np


solver = runpy.run_path(str(Path(__file__).with_name('instanton.py')))
check, number = solver['check'], solver['number']


def ordered_starts(labels, limit):
    """Cover each possible leader and both directions before filling lexically."""
    names = tuple(labels)
    seen = set()
    for i in range(len(names)):
        rotation = names[i:] + names[:i]
        for order in (rotation, rotation[::-1]):
            if order not in seen:
                seen.add(order)
                yield order
            if len(seen) == limit:
                return
    for order in permutations(names):
        if order not in seen:
            seen.add(order)
            yield order
        if len(seen) == limit:
            return


def inputs(job):
    check(type(job) is dict and job.get('kind') == 'transferRoutes', 'Expected transferRoutes')
    defaults = dict(pathToleranceA=.005, synchronousWindowFs=1.)
    resources = {'cores', 'memoryMB', 'maxSeconds'}
    check(set(job) <= set(defaults) | resources | {'kind', 'surface', 'orders', 'maxOrders', 'offsetSpanFs'},
          'Unknown transferRoutes field')
    nested = job.get('surface')
    check(type(nested) is dict and not {'initialPathA', 'seedOffsetsFs'}.intersection(nested),
          'Supply an instanton surface without manual path seeds')
    model, surface = solver['inputs']({**nested, **{k: job[k] for k in resources if k in job}})
    del model['seedOffsetsFs']
    labels = [surface.labels[i] for i in surface.t]
    check(len(labels) >= 2, 'At least two transfer coordinates are required')
    j = {**defaults, **job, 'surface': model}
    duration = model['durationFs']
    number(j['pathToleranceA'], 'pathToleranceA', 1.e-9, 1.)
    number(j['synchronousWindowFs'], 'synchronousWindowFs', 0, duration)
    span = number(j.setdefault('offsetSpanFs', .3*duration), 'offsetSpanFs', 1.e-6, .98*duration)
    check('orders' not in j or 'maxOrders' not in j, 'Choose orders or maxOrders')
    if 'orders' in j:
        check(type(j['orders']) is list and j['orders'], 'Supply a nonempty list of transfer orders')
        count = len(j['orders'])
    else:
        count = number(j.setdefault('maxOrders', 12), 'maxOrders', 1, 2**53-1, True)
    # Only count permutations up to the requested budget, even on large surfaces.
    possible = 1
    for i in range(2, len(labels)+1):
        possible *= i
        if possible > count:
            break
    count = min(possible, count)
    n, d = model['beadCounts'][-1], len(surface.labels)
    workspace = (4*d+128)*8*d*n
    candidates = (count+1)*(2 if surface.deuterate.any() else 1)
    retained = candidates*(80*(d+1)*n + 2048*d + 32768)
    check(workspace + retained < model['memoryMB']*1024**2,
          'Reduce maxOrders, orders, coordinates or beads, or increase memoryMB')
    if 'orders' in j:
        orders = j['orders']
        check(len(orders) <= possible, 'Too many orders')
        for order in orders:
            check(type(order) is list and len(order) == len(labels) and all(type(k) is str for k in order)
                  and set(order) == set(labels), 'Each order must be a permutation of all transfer labels')
        check(len(set(map(tuple, orders))) == count, 'Repeated order')
    else:
        orders = list(ordered_starts(labels, count))
    starts = [dict(id=0, order=None, offsetsFs={})]
    offsets = np.linspace(-span/2, span/2, len(labels)).tolist()
    for i, order in enumerate(orders, 1):
        starts.append(dict(id=i, order=list(order), offsetsFs=dict(zip(order, offsets))))
    return j, surface, starts, len(orders) == possible


def crossing_groups(timing, window):
    """Anchor each group to its earliest crossing to avoid chaining near ties."""
    crossings = timing['firstHalfCrossingFs']
    groups = []
    for label in sorted(crossings, key=crossings.get):
        if not groups or crossings[label] - crossings[groups[-1][0]] > window:
            groups.append([])
        groups[-1].append(label)
    return [sorted(group) for group in groups]


def path_distance(a, b, times):
    """Peak absolute displacement after translating the mean midpoint to time zero."""
    def aligned(state):
        half = list(state['synchronicity']['firstHalfCrossingFs'].values())
        return times-np.mean(half), np.array(state['pathA'])
    ta, qa = aligned(a)
    tb, qb = aligned(b)
    # Both piecewise linear paths are held at the fixed endpoints outside the window.
    # Their difference is extremal at one of the combined knot locations.
    knots = np.sort(np.concatenate((ta, tb)))
    return max(float(np.abs(np.interp(knots, ta, x)-np.interp(knots, tb, y)).max())
               for x, y in zip(qa.T, qb.T))


def classify(states, times, j, deadline):
    """Cluster only resolved paths against the lowest-action representative."""
    routes, attempts = [], []
    tolerance = j['surface']['actionTolerance']
    for index in sorted(range(len(states)), key=lambda k: states[k]['actionOverHbar']):
        check(time.perf_counter() < deadline, 'Transfer route deadline exceeded')
        state = states[index]
        timing = state['synchronicity']
        groups = crossing_groups(timing, j['synchronousWindowFs'])
        row = dict(start=index, actionOverHbar=state['actionOverHbar'], converged=state['converged'],
                   crossingGroups=groups, synchronicity=timing, refinements=state['refinements'],
                   route=None, distanceA=None)
        attempts.append(row)
        if not state['converged']:
            continue
        for route in routes:
            if abs(route['actionOverHbar'] - state['actionOverHbar']) > tolerance:
                continue
            check(time.perf_counter() < deadline, 'Transfer route deadline exceeded')
            distance = path_distance(state, route, times)
            if distance <= j['pathToleranceA']:
                row.update(route=route['id'], distanceA=distance)
                route['starts'].append(index)
                if groups != route['crossingGroups'] or any(timing['recrossings'].values()):
                    route['ambiguousTiming'] = True
                break
        else:
            # Keep the finest path and observables once per distinct stationary solution.
            route = {k: v for k, v in state.items() if k not in {'attempts', 'seed', 'refinements'}}
            route.update(id=len(routes)+1, representative=index, starts=[index], crossingGroups=groups,
                         ambiguousTiming=any(timing['recrossings'].values()))
            routes.append(route)
            row.update(route=route['id'], distanceA=0.)
    attempts.sort(key=lambda a: a['start'])
    best = routes[0] if routes else None
    for route in routes:
        route['deltaActionOverHbar'] = route['actionOverHbar'] - best['actionOverHbar']
    tied = [r['id'] for r in routes if r['deltaActionOverHbar'] <= tolerance]
    return dict(bestRoute=1 if best else None, routes=routes, attempts=attempts,
                collapsedStarts=sum(len(r['starts'])-1 for r in routes),
                converged=all(a['converged'] for a in attempts), competitiveRoutes=tied)


def compare(results, tolerance):
    if 'D' not in results:
        return dict(status='no-deuteration', possibleOrderChange=None)
    if not all(r['converged'] for r in results.values()):
        return dict(status='unresolved', possibleOrderChange=None)
    h, d = [results[k]['routes'][0] for k in ('H', 'D')]
    delta = d['actionOverHbar'] - h['actionOverHbar']
    if delta < -tolerance:
        return dict(status='lower-action-after-deuteration', possibleOrderChange=None)
    if any(len(r['competitiveRoutes']) > 1 or r['routes'][0]['ambiguousTiming'] for r in results.values()):
        return dict(status='ambiguous', possibleOrderChange=None, deltaActionDMinusH=delta)
    changed = h['crossingGroups'] != d['crossingGroups']
    return dict(status='different-crossing-groups' if changed else 'same-crossing-groups',
                possibleOrderChange=changed, deltaActionDMinusH=delta)


def calculate(job):
    start = time.perf_counter()
    j, surface, starts, exhaustive = inputs(job)
    model = j['surface']
    deadline = start + model['maxSeconds']
    times = np.linspace(0., model['durationFs'], model['beadCounts'][-1])
    masses = {'H': surface.mass}
    if surface.deuterate.any():
        masses['D'] = np.where(surface.deuterate, solver['DEUTERIUM'], surface.mass)
    results, rows, series = {}, [], []
    warnings = [
        'Initial crossing orders are unconstrained guesses. Distinct starts may converge to one path.',
        'Action rankings apply to a fixed imaginary time on the supplied model. No rates, splittings or KIEs are inferred.',
        'Check seed spacing, time window, alignment tolerances and other paths before assigning a mechanism.'
    ]
    if not exhaustive:
        warnings.append('Only a subset of the ordered starting permutations was searched.')
    for name, mass in masses.items():
        states = []
        for seed in starts:
            check(time.perf_counter() < deadline, 'Transfer route deadline exceeded')
            trial = dict(model, seedOffsetsFs=[seed['offsetsFs']])
            states.append(solver['solve'](surface, mass, trial, deadline))
        result = classify(states, times, j, deadline)
        results[name] = result
        for row in result['attempts']:
            order = ' → '.join(' + '.join(group) for group in row['crossingGroups'])
            rows.append([name, row['start'], row['route'], row['actionOverHbar'], order,
                         row['synchronicity']['spreadFs'], row['converged']])
        series.append(dict(label=name, values=[a['actionOverHbar'] for a in result['attempts']]))
        del states
    comparison = compare(results, model['actionTolerance'])
    converged = all(r['converged'] for r in results.values())
    if comparison['status'] == 'lower-action-after-deuteration':
        converged = False
        warnings.append('Deuteration lowered the best action. Search more starting paths and refine the grids.')
    if not converged:
        warnings.append('The search is unresolved. Inspect each start for residual, curvature and grid failures.')
    if comparison['status'] == 'ambiguous':
        warnings.append('Near-degenerate routes or ambiguous crossings prevent an isotope order assignment.')
    check(time.perf_counter() < deadline, 'Transfer route deadline exceeded')
    counts = ', '.join(f"{k} {len(r['routes'])}" for k, r in results.items())
    return dict(kind='transferRoutes', format='aether.transfer-routes.v1', settings=j,
                engine='Aether · fixed-endpoint transfer routes',
                summary=f'{len(starts)} starts per isotope · distinct converged paths · {counts}',
                labels=surface.labels, imaginaryTimeFs=times.tolist(), starts=starts, allOrdersSeeded=exhaustive,
                comparison=comparison, **results, converged=converged, physicalConvergence='unresolved',
                convergenceScope='local numerical checks for the attempted starts', warnings=warnings,
                table=dict(columns=['Isotope', 'Start', 'Route', 'S/ħ', 'Crossing groups', 'Spread (fs)', 'Converged'],
                           rows=rows),
                chart=dict(x=list(range(len(starts))), xLabel='Start', yLabel='S/ħ (all starts)', series=series),
                elapsedSeconds=time.perf_counter()-start)
