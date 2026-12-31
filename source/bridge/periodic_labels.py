"""Periodic KS energy, force and stress labels with group-separated scoring."""
from collections import defaultdict
from copy import deepcopy
from pathlib import Path
import runpy
import math

import numpy as np


def _check(ok, reason):
    if not ok:
        raise ValueError(reason)


def ks_labels(job, *, displacements="all", strains="all", step_A=.002, strain_step=.001,
              fft_mesh=None, tolerance_Ha=1.e-10, charge=0, neutralization=None,
              reuse_center=True, max_seconds=600, max_solves=256, partial=False):
    """Compute a single energy/force/stress label or a directional validation.

    The same FFT grid, electronic settings and tolerance apply throughout.
    A failed stencil has diagnostics but no usable top-level label.
    """
    api = runpy.run_path(str(Path(__file__).with_name('periodic_probes.py')))
    _check(job.get('kind','bands')=='bands','Use a periodic KS cell')
    _check(type(reuse_center) is bool,'Specify boolean reuse_center')
    q = deepcopy(job)
    q.setdefault('maxSeconds',600)
    grid = fft_mesh
    if grid is None:
        # If strain changes any FFT minimum, use one extra shell on each side.
        opts = dict(q)
        width = opts.pop('smearingHa', None)
        cell, _ = api['_elements'](opts,None,None,charge,0,neutralization,fractional=width is not None)
        grid = [int(m)+2*int(len(strains)>0) for m in cell.mesh]
    rows = []
    center = {}
    def solve(probe):
        r = api['ks_probe'](probe, charge=charge, neutralization=neutralization,
                            fft_mesh=grid, tolerance_Ha=tolerance_Ha,
                            export=not rows and reuse_center, dm0=center.get('density'))
        if not rows:
            center.update(parameters=r['parameters'],density=r.get('density'))
        rows.append({k:r[k] for k in ('converged','elapsedSeconds','stage','trace','reason',
                                      'fftMesh','mesh','warmStart','toleranceHa') if k in r})
        return r
    result = api['derivatives'](q, displacements=displacements, strains=strains,
                    states=['electronic'], solver=solve, step_A=step_A, strain_step=strain_step,
                    max_seconds=max_seconds, max_solves=max_solves, partial=partial)
    result.update(scf=rows,parameters=center.get('parameters'),fftMesh=grid)
    if not result['complete']:
        return result
    key = result['surface']
    label = dict(surface=key,nAtoms=len(q['atoms']),energyEV=result['probes'][0][key]['electronic']*api['HA_EV'])
    if 'forcesHaPerA' in result:
        label['forcesEVPerA'] = (np.asarray(result['forcesHaPerA']['electronic'])*api['HA_EV']).tolist()
    if 'stressOrder' in result:
        label['stressGPa'] = [row['fine']['electronic'] for row in result['stress']]
        label['stressOrder'] = list(result['stressOrder'])
    result['label'] = label
    return result


def _index(records):
    data = {}
    for row in records:
        _check(isinstance(row,dict) and all(isinstance(row.get(k),str) and row[k].strip()
                                          for k in ('id','group')),'Each row needs a string id and group')
        _check(row['id'] not in data,'Duplicate id')
        data[row['id']] = row
    _check(data,'No records')
    return data


def group_holdout(records, validation_groups, *, test_groups=(), shared_keys=()):
    """Keep all related frames together. Group choices are explicit and reproducible."""
    data = _index(records)
    _check(all(not isinstance(k,str) for k in (validation_groups,test_groups,shared_keys)),
           'Use collections of group names and optional common source keys')
    val, test = set(validation_groups), set(test_groups)
    names = {row['group'] for row in data.values()}
    _check(val and not (val & test) and (val | test)<names,
           'Use distinct known validation/test groups and leave training data')
    out = dict(train=[],validation=[],test=[])
    seen = {}
    shared_keys = tuple(shared_keys)
    for row in data.values():
        group = row['group']
        split = 'validation' if group in val else 'test' if group in test else 'train'
        for key in shared_keys:
            value = row.get(key)
            _check(isinstance(value,str) and value.strip(),f'Need a source key {key}')
            _check(seen.setdefault((key,value),split)==split,f'{key} shared across splits')
        out[split].append(deepcopy(row))
    return out


def label_errors(records, predictions, *, barriers=()):
    """Compare same-surface labels by ID, per group and pooled. No offset fitting.

    Reference rows contain id, group, label and optional composition metadata.
    Predictions map ID to label. Barriers are ordered pairs (initial, saddle).
    """
    refs = _index(records)
    _check(set(predictions)==set(refs), 'Prediction IDs must match the evaluation set')
    group_errors = defaultdict(lambda:defaultdict(list))
    pooled = defaultdict(list)
    def record(group,key,deltas):
        v = np.asarray(deltas,dtype=float).ravel().tolist()
        group_errors[group][key].extend(v)
        pooled[key].extend(v)
    def arr(label,key,shape):
        x = np.asarray(label.get(key))
        _check(x.dtype.kind in 'iuf' and x.shape==shape and np.isfinite(x).all(),
               f'Expected finite {key} of shape {shape}')
        return x.astype(float,copy=False)
    energy_delta = {}
    surface = None
    for ident,row in refs.items():
        group = row['group']
        ref,pred = row.get('label'),predictions[ident]
        _check(isinstance(ref,dict) and isinstance(pred,dict),'Require completed labels')
        n = ref.get('nAtoms')
        _check(type(n) is int and n>0 and pred.get('nAtoms')==n,'Check nAtoms')
        if surface is None:
            surface = ref.get('surface')
        _check(surface in ('energyHa','freeEnergyHa') and ref.get('surface')==pred.get('surface')==surface,
               'Declare one common electronic energy surface')
        delta = float(arr(pred,'energyEV',()) - arr(ref,'energyEV',()))
        energy_delta[ident] = delta
        record(group,'energyEV',delta)
        record(group,'energyMeVPerAtom',1000*delta/n)
        if 'forcesEVPerA' in ref:
            key = 'forcesEVPerA'
            record(group,key,arr(pred,key,(n,3))-arr(ref,key,(n,3)))
        if 'stressGPa' in ref:
            _check(ref.get('stressOrder')==pred.get('stressOrder')==['xx','yy','zz','yz','xz','xy'],
                   'Check stress order')
            record(group,'stressGPa',arr(pred,'stressGPa',(6,))-arr(ref,'stressGPa',(6,)))
    for start,saddle in barriers:
        _check(start!=saddle and start in refs and saddle in refs,'Barriers need distinct known IDs')
        a,b = refs[start],refs[saddle]
        _check(a['group']==b['group'] and a['label']['nAtoms']==b['label']['nAtoms']
               and a.get('composition')==b.get('composition'),'Barriers need matched group and composition')
        record(a['group'],'barrierEV',energy_delta[saddle]-energy_delta[start])
    def summarize(errors):
        answer = {}
        for key,v in errors.items():
            _check(np.isfinite(v).all(),'Nonfinite error')
            answer[key] = dict(count=len(v),bias=math.fsum(v)/len(v),mae=math.fsum(map(abs,v))/len(v),
                               rmse=math.hypot(*v)/math.sqrt(len(v)),maxAbs=max(map(abs,v)))
        return answer
    return dict(surface=surface,pooled=summarize(pooled),byGroup={k:summarize(v) for k,v in group_errors.items()})
