"""PCET series for fast pre-equilibrating configurations with user-specified populations."""
from pathlib import Path
import json, math, runpy, sys

rate = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/isotope_pcet.py'))['pcet_rate']


def positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def series(data):
    if not isinstance(data,dict) or data.keys() != {'configurations','observations'}:
        raise ValueError('Supply configurations and observations')
    configs, obs = data['configurations'], data['observations']
    if not isinstance(configs,list) or not isinstance(obs,list) or not 0<len(configs)<=128 or not 0<len(obs)<=512 or len(obs)*len(configs)>8192:
        raise ValueError('Limit to 128 configurations, 512 temperatures and 8192 pairs')
    if any(not isinstance(c,dict) or 'temperature' in c for c in configs):
        raise ValueError('Supply temperature in the observation only')
    if any('verticalGapsEV' in c for c in configs) and len(obs)>1:
        raise ValueError('Use separate runs with temperature-specific vertical gap ensembles')
    for point in obs:
        if not isinstance(point,dict) or not {'temperature','weightH','weightD'} <= point.keys() <= {'temperature','weightH','weightD','kie','sigmaLog10Kie'}:
            raise ValueError('Expected temperature and two arrays of weights')
    # Sweep temperatures while the spectra for both isotopes are resident.
    # Retain only the scalars used for averaging, in the original input order.
    rows = [dict(temperature=p['temperature'],levelsUsed=[],warnings=set(),H=[],D=[]) for p in obs]
    for cfg in configs:
        for point,row in zip(obs,rows):
            parameters = dict(cfg,temperature=point['temperature'])
            r = rate(parameters,summary_only=True)
            while not r['converged'] and r['parameters']['levels']<64:
                if any(r[iso].get(key,0.)>=1.e-4 for iso in ('H','D')
                       for key in ('gridLogRateChange','boxLogRateChange')):
                    raise ValueError('Refine the proton grid or extend the sampled domain')
                parameters['levels'] = min(64, r['parameters']['levels']*2)
                r = rate(parameters,summary_only=True)
            if not r['converged']:
                raise ValueError('Insufficient vibronic levels at '+str(point['temperature'])+' K')
            row['levelsUsed'].append(r['parameters']['levels'])
            row['warnings'].update(r['warnings'])
            for key in ('H','D'):
                row[key].append(r[key]['log10Rate'])
    for point,row in zip(obs,rows):
        row['warnings'] = sorted(row['warnings'])
        for key in ('H','D'):
            rates = row[key]
            weights = point['weight'+key]
            if (not isinstance(weights,list) or len(weights)!=len(rates)
                    or any(not (positive(w) or type(w) in (int,float) and w==0) for w in weights)
                    or max(weights)<=0):
                raise ValueError('Need one nonnegative weight per configuration and positive total')
            logs = [math.log10(w) if w else -math.inf for w in weights]
            terms = [u+r for u,r in zip(logs,rates)]
            def logsum(v):
                m = max(v)
                return m+math.log10(math.fsum(10**(x-m) for x in v))
            total, norm = logsum(terms), logsum(logs)
            row[key] = dict(log10Rate=total-norm, populations=[10**(x-norm) for x in logs],
                            rateFractions=[10**(x-total) for x in terms],
                            componentLog10Rates=rates)
        row['log10Kie'] = row['H']['log10Rate']-row['D']['log10Rate']
        row['kie'] = 10**row['log10Kie'] if -300<row['log10Kie']<300 else None
        if 'kie' in point or 'sigmaLog10Kie' in point:
            if not positive(point.get('kie')) or not positive(point.get('sigmaLog10Kie')):
                raise ValueError('Provide positive observed KIE and its log10 standard deviation together')
            row['residualSigma'] = (row['log10Kie']-math.log10(point['kie']))/point['sigmaLog10Kie']
    return dict(format='aether.pcet-series.v1',input=data,rows=rows,
                interpretation='Fast equilibrium. Rates in 1/s. Supplied populations. Residuals include only supplied experimental uncertainty. Inspect convergence and model assumptions.')


if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('Pass a PCET series JSON input path')
    print(json.dumps(series(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig'))),
                     allow_nan=False,indent=2))
