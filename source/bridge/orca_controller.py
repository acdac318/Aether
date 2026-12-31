"""Site-side ORCA scheduling. No network, subprocess or arbitrary job text.

The operator provides a trusted Slurm adapter, staged artifact checks and an
out-of-band zero-cost permit. A client may disappear without owning the jobs.
"""
import hashlib
from contextlib import closing
import json
import math
from pathlib import Path
import re
import secrets
import sqlite3
from statistics import median
import time


def check(ok, why):
    if not ok:
        raise ValueError(why)


def encoded(x):
    return json.dumps(x, sort_keys=True, separators=(',', ':'), allow_nan=False)


def digest(x):
    return hashlib.sha256(x).hexdigest()


def positive(x):
    return type(x) is int and x > 0


def number(x):
    return type(x) in (int, float) and math.isfinite(x) and x >= 0


def slug(x):
    return isinstance(x, str) and re.fullmatch('[a-zA-Z0-9][a-zA-Z0-9_-]{0,62}', x)


def checksum(x):
    return isinstance(x, str) and re.fullmatch('[a-f0-9]{64}', x)


def job_id(x):
    check(isinstance(x, str) and re.fullmatch('[1-9][0-9]{0,15}', x), 'Invalid Slurm ID')
    return x


def input_key(input_bytes, engine_sha256, companions=None):
    """Fingerprint the literal ORCA deck, engine build and ALL side inputs."""
    companions = companions or {}
    check(isinstance(input_bytes, bytes) and input_bytes and checksum(engine_sha256)
          and isinstance(companions, dict) and all(isinstance(k, str) and k and checksum(v)
          for k, v in companions.items()), 'Invalid manifest')
    return digest(encoded([digest(input_bytes), engine_sha256, companions]).encode())


LIMITS = {'jobs', 'cpus', 'perJobCpus', 'memoryMiB', 'storageBytes', 'generations'}
RESOURCES = ('cpus', 'memoryMiB', 'reserveBytes', 'minutes')
CATEGORIES = ('site', 'task', 'method', 'basis', 'openShell', 'solvent', 'grid', 'seeded')
SIZES = ('atoms', 'electrons', 'basisFunctions', 'scfIterations')
ACTIVE = {'SUBMIT_UNKNOWN', 'ACCEPTED', 'RUNNING', 'PENDING'}
FAILURES = {'FAILED', 'TIMEOUT', 'OUT_OF_MEMORY', 'CANCELLED', 'NODE_FAIL',
            'PREEMPTED', 'BOOT_FAIL', 'DEADLINE'}
GATES = {'stability': 'unstable', 'geometry': 'optimization-unconverged',
         'seed': 'seed-unverified', 'target': 'state-mismatch', 'frequency': 'frequency-unverified',
         'gradient': 'gradient-unverified', 'irc': 'irc-unverified'}
OUTCOMES = {'verified', 'scf-unconverged', *GATES.values()}


def validate_limits(limits):
    check(set(limits) == LIMITS and all(positive(limits[k]) for k in LIMITS-{'generations'})
          and limits['perJobCpus'] <= limits['cpus'], 'Invalid project limits')
    gens = limits['generations']
    check(isinstance(gens, dict) and gens and all(slug(k) and positive(v) for k, v in gens.items()),
          'Specify finite generation caps')


def validate_features(x):
    check(isinstance(x, dict) and all(isinstance(x.get(k), str) and x[k]
          for k in CATEGORIES if k not in ('openShell', 'seeded'))
          and all(type(x.get(k)) is bool for k in ('openShell', 'seeded'))
          and all(positive(x.get(k)) for k in SIZES), 'Incomplete resource features')


def recommend(features, history, choices, limits, *, count=1, samples=3, free_bytes=None):
    """Rank measured allocations for a wave of similar jobs. Never submit."""
    validate_limits(limits)
    validate_features(features)
    check(positive(count) and positive(samples) and choices and all(positive(c) for c in choices)
          and (free_bytes is None or number(free_bytes)), 'Invalid sizing request')
    rows = []
    for row in history:
        if row.get('outcome') != 'verified':
            continue
        x = row['features']
        validate_features(x)
        if any(x[k] != features[k] for k in CATEGORIES):
            continue
        distances = [abs(math.log(x[k]/features[k])) for k in SIZES]
        # Restrict extrapolation. SCF history is the recent reference count.
        if max(distances[:3]) > math.log(1.25) or distances[-1] > math.log(2):
            continue
        check(positive(row['cpus']) and all(number(row[k]) for k in
              ('wallSeconds','waitSeconds','cpuSeconds','peakMiB','storageBytes'))
              and min(row['wallSeconds'],row['peakMiB'],row['storageBytes']) > 0,
              'Invalid measurement')
        rows.append((sum(distances), row))
    trials, forecasts = [], []
    for c in sorted(set(choices)):
        if c > limits['perJobCpus']:
            continue
        near = [r for d, r in sorted(rows, key=lambda v: v[0]) if r['cpus']==c][:max(7,samples)]
        if len(near) < samples:
            trials.append(dict(cpus=c, missing=samples-len(near)))
            continue
        ram = math.ceil(max(r['peakMiB'] for r in near))
        disk = math.ceil(max(r['storageBytes'] for r in near))
        lanes = min(count, limits['jobs'], limits['cpus']//c, limits['memoryMiB']//ram)
        capacity = min(limits['storageBytes'], free_bytes) if free_bytes is not None else limits['storageBytes']
        if not lanes or disk*count > capacity:
            continue
        wall, wait, cpu = [median(r[k] for r in near)
                           for k in ('wallSeconds','waitSeconds','cpuSeconds')]
        forecasts.append(dict(cpus=c, samples=len(near), peakMiB=ram, storageBytes=disk, lanes=lanes,
                              wallSeconds=wall, waitSeconds=wait, cpuSeconds=cpu,
                              singleSeconds=wall+wait, waveSeconds=math.ceil(count/lanes)*(wall+wait)))
    if forecasts:
        ref = forecasts[0]
        for f in forecasts:
            f['efficiencyVsSmallest'] = ref['cpus']*ref['wallSeconds']/(f['cpus']*f['wallSeconds'])
    def fastest(field):
        return min(forecasts, key=lambda f: (f[field],f['cpuSeconds'],f['cpus']))['cpus'] if forecasts else None
    return dict(mode='prediction' if forecasts else 'calibration' if trials else 'no-capacity',
                calibration=trials, forecasts=forecasts, individualCpus=fastest('singleSeconds'),
                waveCpus=fastest('waveSeconds'))


def validate(plan, limits):
    validate_limits(limits)
    ids, keys, counts = set(), set(), {}
    check(isinstance(plan, list) and plan, 'Empty plan')
    for job in plan:
        check(set(job) == {'id','generation','inputKey','requires','depends',*RESOURCES},
              'Unexpected job fields')
        name, gen, key = job['id'], job['generation'], job['inputKey']
        check(slug(name) and name not in ids and checksum(key) and key not in keys,
              'Duplicate or invalid job identity')
        counts[gen] = counts.get(gen,0)+1
        check(counts[gen] <= limits['generations'].get(gen,0), 'Generation cap exceeded')
        check(all(positive(job[k]) for k in RESOURCES) and job['cpus'] <= limits['perJobCpus']
              and job['memoryMiB'] <= limits['memoryMiB']
              and job['reserveBytes'] <= limits['storageBytes'], 'Invalid job resources')
        check(isinstance(job['requires'],list) and set(job['requires']) <= GATES.keys(),
              'Invalid science gates')
        deps = job['depends']
        check(isinstance(deps, dict) and all(k in ids and v in OUTCOMES for k,v in deps.items()),
              'List dependencies first and specify an allowed result')
        ids.add(name)
        keys.add(key)


def choose_variant(variants, features, history, limits, *, objective='wave', count=1, free_bytes=None):
    """Select before permit review, never rewrite ORCA's %pal or %maxcore."""
    check(objective in ('wave','individual') and variants, 'Invalid allocation objective')
    by_cpu = {}
    for variant in variants:
        n = variant['cpus']
        check(positive(n) and n not in by_cpu and checksum(variant['inputKey']),
              'Provide one reviewed variant for each allocation')
        check(positive(variant['memoryMiB']) and positive(variant['reserveBytes'])
              and positive(variant['minutes']), 'Invalid variant budget')
        by_cpu[n] = variant
    report = recommend(features,history,list(by_cpu),limits,count=count,free_bytes=free_bytes)
    viable = []
    for row in report['forecasts']:
        request = by_cpu[row['cpus']]
        ram, disk = request['memoryMiB'], request['reserveBytes']
        if (row['peakMiB'] > ram or row['storageBytes'] > disk or row['wallSeconds']>request['minutes']*60
                or count*disk > limits['storageBytes'] or (free_bytes is not None and count*disk>free_bytes)):
            continue
        lanes = min(row['lanes'],limits['memoryMiB']//ram)
        if lanes:
            seconds = row['singleSeconds']*(math.ceil(count/lanes) if objective=='wave' else 1)
            viable.append((seconds, row['cpuSeconds'], row['cpus']))
    if not viable:
        return dict(selection=None, reason='calibration' if report['calibration'] else 'budget', report=report)
    seconds, _, cpu = min(viable)
    return dict(selection=dict(by_cpu[cpu]), reason='prediction', seconds=seconds, report=report)


def from_review(review, *, seed_digest_matches=None, state_matches=None):
    """Condense the trusted orca-results.cjs review without retaining private coordinates."""
    rejected = review.get('rejected')
    check(isinstance(rejected, list) and all(isinstance(r,str) for r in rejected),
          'Missing parser evidence')
    if 'input-echo' in rejected or review.get('inputMatched') is not True:
        raise ValueError('Output does not attest to the input')
    stable = {'stable':True, 'unstable':False}.get(review.get('stability'))
    if 'stability-scope' in rejected:
        stable = None
    seed = review.get('readSeed') if seed_digest_matches is True else seed_digest_matches
    return dict(normal=review.get('terminated'), scf=review.get('scf'),
                parserVerified=review.get('verified') is True and not rejected,
                stability=stable, rootsRequested=review.get('requestedRoots'),
                geometry=False if review.get('optLimit') is True else review.get('optimized'),
                seed=seed, target=state_matches, frequency=review.get('finalFrequenciesVerified'),
                gradient=review.get('evaluated') is not None and not any(
                    k in rejected for k in ('fixed-geometry','engrad-energy','engrad-gradient')),
                irc=None, rejected=rejected)


def classify(job, report):
    if report.get('normal') is not True:
        return 'engine-failed' if report.get('normal') is False else 'review'
    if report.get('scf') is not True:
        return 'scf-unconverged' if report.get('scf') is False else 'review'
    for gate, reason in GATES.items():
        if gate in job['requires']:
            if report.get(gate) is False:
                return reason
            if report.get(gate) is not True:
                return 'review'
    return 'verified' if report.get('parserVerified') is True else 'review'


class Slurm:
    """Adapter for a trusted site gateway. All commands are fixed argv templates.

    The caller implements four callbacks on the protected submission host.
    Neither an executable name nor a shell fragment is accepted from job data.
    """
    def __init__(self, *, site, command, capacity, staged, collect):
        check(slug(site), 'Invalid site')
        self.site, self.command = site, command
        self.capacity, self.staged, self.collect = capacity, staged, collect

    def submit(self, token, job):
        check(slug(token) and checksum(job['inputKey']) and all(positive(job[k]) for k in RESOURCES),
              'Invalid submission')
        return self._submit(['--job-name='+token, '--ntasks='+str(job['cpus']),
                             '--mem='+str(job['memoryMiB'])+'M', '--time='+str(job['minutes']),
                             'aether-orca-worker.sh', token, job['inputKey']])

    def wake(self, token, jid):
        check(slug(token), 'Invalid review identity')
        # Fixed, separately authorized site reviewer. No user-provided scripts.
        return self._submit(['--job-name=review-'+token, '--dependency=afterany:'+job_id(jid),
                             '--ntasks=1','--mem=256M','--time=2',
                             'aether-orca-review.sh', token, jid])

    def _submit(self, args):
        reply = self.command(['sbatch','--parsable',*args]).strip()
        check(re.fullmatch(r'[1-9][0-9]{0,15}(?:;[A-Za-z0-9_.-]+)?', reply),
              'Uncertain scheduler response')
        return reply.split(';')[0]

    def query(self, token, jid):
        check(slug(token), 'Invalid job token')
        selector = ['-j', job_id(jid)] if jid else ['--name='+token]
        raw = self.command(['squeue','-h',*selector,'-o','%A|%j|%T'])
        if not raw.strip():
            raw = self.command(['sacct','-X','-n','-P',*selector,'-o','JobIDRaw,JobName,State'])
        found = set()
        for line in raw.splitlines():
            if not line.strip():
                continue
            ident, name, state = line.split('|')
            check(name == token and (jid is None or jid == ident), 'Slurm identity mismatch')
            found.add((job_id(ident), state.split()[0].rstrip('+')))
        check(len(found)<=1, 'Ambiguous scheduler record')
        return next(iter(found), None)


class Controller:
    """One immutable plan in a private, site-local SQLite file."""

    @classmethod
    def from_prediction(cls, path, proposal):
        """Open an offline allocation proposal. advance still needs its own permit."""
        check(proposal.get('state') == 'review', 'No allocation ready for review')
        serial = encoded(dict(plan=proposal['plan'], limits=proposal['limits']))
        check(digest(serial.encode()) == proposal.get('planSHA256'), 'Allocation changed')
        return cls(path, **json.loads(serial))

    def __init__(self, path, plan, limits):
        validate(plan, limits)
        self.path = Path(path).absolute()
        self.serial = encoded(dict(plan=plan, limits=limits))
        self.sha = digest(self.serial.encode())
        check(not self.path.is_symlink() and not Path(str(self.path)+'.owner').is_symlink(),
              'Use a private, non-link ledger')
        with closing(self._db()) as db, db:
            db.execute('CREATE TABLE IF NOT EXISTS config (id INTEGER PRIMARY KEY, spec TEXT, project TEXT)')
            db.execute('CREATE TABLE IF NOT EXISTS history (seq INTEGER PRIMARY KEY, stamp INTEGER, '
                       'job TEXT, state TEXT, detail TEXT)')
            db.execute('INSERT OR IGNORE INTO config VALUES (1,?,?)', (self.serial, secrets.token_hex(10)))
            saved, self.project = db.execute('SELECT spec,project FROM config WHERE id=1').fetchone()
            check(saved == self.serial, 'Different project plan or limits')

    def _db(self):
        return sqlite3.connect(self.path, timeout=5)

    def _record(self, name, state, **detail):
        db = self._db()
        try:
            with db:
                db.execute('INSERT INTO history(stamp,job,state,detail) VALUES (?,?,?,?)',
                           (time.time_ns(), name, state, encoded(detail)))
        finally:
            db.close()

    def monitor(self):
        return snapshot(self.path, self.sha)

    @staticmethod
    def _snapshot(spec, project, signature, log):
        rows = {j['id']:dict(id=j['id'], state='waiting') for j in spec['plan']}
        for item in log:
            rows[item['id']] = item
        active = []
        for j in spec['plan']:
            row = rows[j['id']]
            if row['state'] in ACTIVE:
                active.append(j)
            elif row['state']=='waiting':
                row['waitingFor'] = {k:v for k,v in j['depends'].items() if rows[k]['state']!=v}
        reserved = {k:sum(j[k] for j in active) for k in RESOURCES[:3]}
        return dict(project=project, planSHA256=signature, jobs=rows, history=log,
                    reserved=dict(jobs=len(active), **reserved), limits=spec['limits'])

    def advance(self, backend, permit, *, owner_wait=0):
        """A host-side review tick. Reserve durably before any submission RPC."""
        check(permit == dict(project=self.project, planSHA256=self.sha, site=backend.site,
                             noAdditionalCost=True, maxCost=0, afterany=True)
              and permit['noAdditionalCost'] is True and permit['afterany'] is True
              and type(permit['maxCost']) is int, 'Missing exact operator permit')
        # A separate SQLite write lock remains held across submission and all
        # receipt commits. OS process death releases it without a stale lease.
        check(number(owner_wait) and owner_wait<=90, 'Invalid owner wait')
        owner = sqlite3.connect(str(self.path)+'.owner', timeout=owner_wait)
        try:
            owner.execute('BEGIN IMMEDIATE')
            self._tick(backend)
        finally:
            owner.close()
        return self.monitor()

    def _tick(self, backend):
        spec = json.loads(self.serial)
        plan, limits = spec['plan'], spec['limits']
        rows = self.monitor()['jobs']
        for job in plan:
            name = job['id']
            row = rows[name]
            if row['state']=='waiting':
                continue
            check(row['site']==backend.site, 'Ledger belongs to another site')
            if row['state'] not in ACTIVE:
                continue
            token, jid = row['token'], row.get('jobId')
            receipt = backend.query(token, jid)
            if receipt is None:
                # Accounting lag or lost acceptance. Never infer failure or resubmit.
                continue
            identity, state = receipt
            job_id(identity)
            check(jid is None or jid == identity, 'Unexpected job ID')
            fields = dict(site=backend.site, token=token, jobId=identity, inputKey=job['inputKey'])
            if state in FAILURES:
                self._record(name, state, **fields)
            elif state=='COMPLETED':
                record, output = backend.collect(token, identity)
                check(record.get('inputKey')==job['inputKey'] and record.get('jobId')==identity
                      and isinstance(output,bytes) and output and record.get('sha256')==digest(output),
                      'Unverified result')
                result = record['result']
                status = classify(job,result)
                self._record(name,status,**fields,sha256=record['sha256'],result=result,
                             metrics=record.get('metrics',{}),outputBytes=len(output))
            elif state in {'RUNNING','PENDING'}:
                if row['state'] == 'SUBMIT_UNKNOWN':
                    self._accepted(backend, name, fields)
                elif row['state'] != state:
                    self._record(name,state,**fields,reviewId=row.get('reviewId'))
        rows = self.monitor()['jobs']
        active = [j for j in plan if rows[j['id']]['state'] in ACTIVE]
        for job in plan:
            name = job['id']
            if rows[name]['state']!='waiting' or any(rows[k]['state']!=v for k,v in job['depends'].items()):
                continue
            if len(active)>=limits['jobs']:
                break
            cpus, ram, disk = (sum(j[k] for j in active)+job[k] for k in RESOURCES[:3])
            if cpus > limits['cpus'] or ram > limits['memoryMiB']:
                continue
            room = backend.capacity()
            check(all(type(room[k]) is int and room[k]>=0 for k in
                      ('freeBytes','usedBytes','freeCpus','freeMemoryMiB')), 'Invalid capacity check')
            if (disk>room['freeBytes'] or disk+room['usedBytes']>limits['storageBytes'] or
                    cpus>room['freeCpus'] or ram>room['freeMemoryMiB']):
                continue
            for parent in job['depends']:
                r = rows[parent]
                receipt, output = backend.collect(r['token'], r['jobId'])
                check(receipt['jobId']==r['jobId'] and receipt['inputKey']==r['inputKey']
                      and receipt['result']==r['result'] and receipt['sha256']==r['sha256']
                      and digest(output)==r['sha256'], 'Changed parent artifact')
            check(backend.staged(job['inputKey']) == job['inputKey'], 'Staged manifest changed')
            token = 'ae'+self.project+'-'+digest(name.encode())[:20]
            fields = dict(site=backend.site,token=token,inputKey=job['inputKey'])
            self._record(name,'SUBMIT_UNKNOWN',**fields)
            jid = job_id(backend.submit(token,job))
            self._accepted(backend,name,dict(**fields,jobId=jid))
            active.append(job)

    def _accepted(self, backend, name, fields):
        self._record(name,'ACCEPTED',**fields)
        # Never repeat a possibly accepted reviewer either.
        rid = job_id(backend.wake(fields['token'],fields['jobId']))
        self._record(name,'ACCEPTED',**fields,reviewId=rid)


def snapshot(path, expected_plan_sha256=None):
    """Read a local ledger without taking ownership or contacting the scheduler."""
    path = Path(path).absolute()
    check(path.is_file() and not path.is_symlink(), 'Expected an existing site ledger')
    with closing(sqlite3.connect(path.as_uri()+'?mode=ro', uri=True, timeout=5)) as db:
        db.execute('PRAGMA trusted_schema=OFF')
        db.execute('BEGIN')
        serial, project = db.execute('SELECT spec,project FROM config WHERE id=1').fetchone()
        sig = digest(serial.encode())
        check(expected_plan_sha256 is None or sig==expected_plan_sha256, 'Unexpected plan')
        plan = json.loads(serial)
        validate(plan['plan'], plan['limits'])
        log = [dict(seq=i, timeNs=t, id=name, state=s, **json.loads(data))
               for i,t,name,s,data in db.execute('SELECT * FROM history ORDER BY seq')]
    return Controller._snapshot(plan, project, sig, log)


def table(status):
    r,limits = status['reserved'],status['limits']
    out = ['Reserved   jobs {jobs}   CPUs {cpus}   RAM {memoryMiB} MiB   disk {reserveBytes} B'.format(**r),
           'Limits     jobs {jobs}   CPUs {cpus}   RAM {memoryMiB} MiB   disk {storageBytes} B'.format(**limits),
           'Job                       State                     Slurm ID           Dependencies']
    for k,row in status['jobs'].items():
        wait = ', '.join(f'{name}={state}' for name,state in row.get('waitingFor',{}).items())
        out.append(f"{k:<25} {row['state']:<25} {row.get('jobId','-'):<18} {wait}")
    return '\n'.join(''.join(ch if ch.isprintable() else '?' for ch in line) for line in out)


if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description='Read a local ORCA study ledger. No SSH or submission.')
    parser.add_argument('ledger')
    parser.add_argument('--json',action='store_true')
    parser.add_argument('--plan-sha256')
    args = parser.parse_args()
    view = snapshot(args.ledger, args.plan_sha256)
    print(encoded(view) if args.json else table(view))
