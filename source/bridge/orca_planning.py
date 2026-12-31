"""Offline allocation choice for a mixed ORCA study. No Slurm transport."""
import itertools
import json
import math
from pathlib import Path
import sys

if __package__:
    from . import orca_controller as c
else:
    if __name__ == '__main__':
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    import orca_controller as c


def _simulate(selection, limits):
    """Follow Controller._tick's list order and reserve slots during queue waits."""
    pending = list(selection)
    active = {}
    done = set()
    trace = []
    now = 0
    peak_jobs = peak_cpus = peak_ram = cpus = ram = 0
    while pending or active:
        for name, (finish, job) in list(active.items()):
            if finish <= now:
                done.add(name)
                del active[name]
                cpus -= job['cpus']
                ram -= job['memoryMiB']
        waiting = []
        for job, forecast in pending:
            if (not done.issuperset(job['depends']) or len(active) >= limits['jobs']
                    or cpus + job['cpus'] > limits['cpus']
                    or ram + job['memoryMiB'] > limits['memoryMiB']):
                waiting.append((job, forecast))
                continue
            finish = now + forecast['singleSeconds']
            c.check(math.isfinite(finish) and finish > now, 'Invalid projected duration')
            active[job['id']] = (finish, job)
            cpus += job['cpus']
            ram += job['memoryMiB']
            trace.append(dict(id=job['id'], submitSeconds=now, finishSeconds=finish, **forecast))
        peak_jobs = max(peak_jobs, len(active))
        peak_cpus = max(peak_cpus, cpus)
        peak_ram = max(peak_ram, ram)
        pending = waiting
        if active:
            now = min(end for end, _ in active.values())
        else:
            c.check(not pending, 'Unreachable plan')
    return dict(elapsedSeconds=now, cpuSeconds=sum(row['cpuSeconds'] for row in trace),
                peakJobs=peak_jobs, peakCpus=peak_cpus, peakMemoryMiB=peak_ram, schedule=trace)


def plan_study(groups, history, limits, *, max_core_minutes, max_queue_seconds,
               free_bytes, samples=3, search_limit=4096):
    """Choose pre-reviewed allocations jointly. This never issues a permit."""
    c.validate_limits(limits)
    c.check(c.positive(max_core_minutes) and c.number(max_queue_seconds)
            and type(free_bytes) is int and free_bytes >= 0 and c.positive(samples)
            and c.positive(search_limit) and isinstance(groups, list) and groups
            and isinstance(history, list), 'Missing or invalid study budget')
    rows = {}
    sample_ids = set()
    failed = set()
    for r in history:
        sample = r['sampleId']
        c.check(c.slug(sample) and sample not in sample_ids
                and c.checksum(r['modelSHA256']), 'Duplicate or invalid measurement')
        sample_ids.add(sample)
        if r['outcome'] == 'verified':
            rows.setdefault(r['modelSHA256'], []).append(r)
        elif r['outcome'] in ('TIMEOUT', 'OUT_OF_MEMORY'):
            c.check(c.checksum(r['inputKey']), 'Missing failed deck identity')
            failed.add(r['inputKey'])

    keys = set()
    template = []
    options = []
    excluded = []
    missing = []
    blocked = []
    site = None
    for group in groups:
        features, model = group['features'], group['modelSHA256']
        c.validate_features(features)
        site = site or features['site']
        c.check(features['site'] == site, 'Mixed sites')
        variants = group['variants']
        c.check(c.checksum(model) and isinstance(variants, list) and variants, 'No reviewed model')
        by_cpu = {}
        metadata = None
        for variant in variants:
            c.check(variant['modelSHA256'] == model, 'Scientific model changed')
            job = variant['task']
            locked = {k:v for k,v in job.items() if k not in (*c.RESOURCES, 'inputKey')}
            metadata = metadata or locked
            c.check(locked == metadata and set(locked) == {'id','depends','requires','generation'},
                    'Identity, conditions or gates changed')
            cpu, key = job['cpus'], job['inputKey']
            c.check(all(c.positive(job[k]) for k in c.RESOURCES) and cpu not in by_cpu
                    and c.checksum(key) and key not in keys, 'Invalid or duplicated reviewed variant')
            keys.add(key)
            by_cpu[cpu] = job
        # Validate DAG structure independently of which widths fit this host.
        template.append(dict(metadata, inputKey=key, **{k:1 for k in c.RESOURCES}))
        name = metadata['id']
        prediction = c.recommend(features, rows.get(model, []), list(by_cpu), limits,
                                 samples=samples, free_bytes=free_bytes)
        forecasts = {p['cpus']: p for p in prediction['forecasts']}
        calibration = {p['cpus']:p['missing'] for p in prediction['calibration']}
        viable = []
        needs_data = False
        for cpu, job in sorted(by_cpu.items()):
            forecast = forecasts.get(cpu)
            if job['inputKey'] in failed:
                reason = 'prior-resource-failure'
            elif (cpu > limits['perJobCpus'] or job['memoryMiB'] > limits['memoryMiB']
                  or job['reserveBytes'] > min(limits['storageBytes'], free_bytes)):
                reason = 'capacity'
            elif cpu in calibration:
                reason = 'calibration'
                needs_data = True
                missing.append(dict(id=name, cpus=cpu, samples=calibration[cpu]))
            elif not forecast:
                reason = 'measured-capacity'
            elif forecast['peakMiB'] > job['memoryMiB']:
                reason = 'ram'
            elif forecast['storageBytes'] > job['reserveBytes']:
                reason = 'storage'
            elif forecast['wallSeconds'] > job['minutes'] * 60:
                reason = 'wall'
            elif forecast['waitSeconds'] > max_queue_seconds:
                reason = 'queue'
            else:
                viable.append((job, forecast))
                continue
            excluded.append(dict(id=name, cpus=cpu, reason=reason))
        if not viable:
            blocked.append(dict(id=name, reason='calibration' if needs_data else 'capacity'))
        options.append(viable)

    c.validate(template, limits)
    size = math.prod(map(len, options))
    result = dict(site=site, plan=None, excluded=excluded, calibration=missing,
                  blocked=blocked, combinations=size,
                  budget=dict(coreMinutes=max_core_minutes, queueSeconds=max_queue_seconds,
                              freeBytes=free_bytes))
    if blocked:
        state = 'blocked' if any(b['reason']=='capacity' for b in blocked) else 'calibration'
        return dict(result, state=state)
    if size > search_limit:
        return dict(result, state='search-limit')

    best = None
    for choice in itertools.product(*options):
        plan = [job for job, _ in choice]
        # One fixed two-minute, one-core afterany reviewer per calculation.
        core_minutes = sum(job['cpus'] * job['minutes'] + 2 for job in plan)
        disk = sum(job['reserveBytes'] for job in plan)
        if core_minutes > max_core_minutes or disk > min(limits['storageBytes'], free_bytes):
            continue
        sim = _simulate(choice, limits)
        rank = sim['elapsedSeconds'], sim['cpuSeconds'], core_minutes
        if best is None or rank < best:
            best = rank
            result.update(state='review', plan=plan, limits=limits, forecast=sim,
                          reservedCoreMinutes=core_minutes, retainedBytes=disk)
    if best is None:
        return dict(result, state='budget')
    c.validate(result['plan'], limits)
    spec = c.encoded(dict(plan=result['plan'], limits=limits))
    result.update(planSHA256=c.digest(spec.encode()))
    return json.loads(c.encoded(result))


if __name__ == '__main__':
    try:
        print(c.encoded(plan_study(**json.load(sys.stdin))))
    except (ValueError, KeyError, TypeError, OverflowError, AttributeError) as exc:
        print(c.encoded(dict(state='invalid', error=str(exc), plan=None)))
        sys.exit(2)
