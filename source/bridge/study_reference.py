"""Record a reference separately from calculated values. Never infer experimental status."""
import math
import re
from urllib.parse import urlsplit
from datetime import datetime

UNITS={'energyHa':'Ha','gapEV':'eV','deltaGapMeV':'meV','H.gapEV':'eV','D.gapEV':'eV',
       'dipoleDebye':'D','spinSquare':'dimensionless','exactEnergyHa':'Ha'}
ENERGY={'Ha':27.211386245981,'eV':1.,'meV':.001}

def guard(value,msg):
    if not value:raise ValueError(msg)

def assess(study,spec):
    """Explicit controls use normalized Study input fields. No model or network access."""
    fields={'id','metric','value','unit','origin','url','doi','locator','retrievedUTC','version','license',
            'conditions','uncertainty','tolerance','observable','sourceSHA256'}
    guard(isinstance(spec,dict) and not set(spec)-fields,'Unknown evidence field')
    for key in ('id','metric','unit','origin','locator','observable'):
        guard(isinstance(spec.get(key),str) and spec[key].strip(),'Specify '+key)
    for key in ('value','uncertainty','tolerance'):
        x=spec.get(key)
        if key=='value' or x is not None:
            guard(type(x) in (float,int) and math.isfinite(x) and (key=='value' or x>=0),'Check '+key)
    origin=spec['origin']
    guard(origin in ('measurement','published-theory','external-calculation','estimate','hypothesis'),'Declare the evidence origin')
    url=spec.get('url')
    doi=spec.get('doi')
    if url:
        parts=urlsplit(url)
        guard(parts.scheme=='https' and parts.hostname and not parts.username and not parts.password,'Provide a public https source')
    if doi:guard(re.fullmatch(r'10\.\d{4,9}/[^\s?#]+',doi),'Invalid DOI format')
    if spec.get('retrievedUTC'):
        t=datetime.fromisoformat(spec['retrievedUTC'].replace('Z','+00:00'))
        guard(t.tzinfo is not None and t.utcoffset().total_seconds()==0,'Use a UTC retrieval time')
    if spec.get('sourceSHA256'):guard(re.fullmatch('[0-9a-f]{64}',spec['sourceSHA256']),'Invalid source digest')
    if origin in ('measurement','published-theory'):
        guard((url or doi) and spec.get('retrievedUTC'),'Provide source URL or DOI, retrieval time and location in source')
    if origin=='external-calculation':guard(spec.get('sourceSHA256') and spec.get('version'),'Provide external output hash and version')
    r=study.get(spec['id'])
    metric=spec['metric']
    guard(r['status']=='complete' and metric in r['metrics'] and metric in UNITS,'Use an accepted job and a supported scalar with known units')
    unit=UNITS[metric]
    conditions=spec.get('conditions',{})
    guard(isinstance(conditions,dict),'Expected a map of comparison controls')
    different=[key for key,v in conditions.items() if key not in r['input'] or v!=r['input'][key]]
    missing=sorted(set(r['input'])-set(conditions))
    reasons=[]
    if origin in ('estimate','hypothesis'):reasons.append('An estimate or hypothesis is not independent validation.')
    if different:reasons.append('Incompatible or unknown controls. Check temperature, pressure, geometry and model.')
    if missing:reasons.append('Source did not specify all calculation controls.')
    if origin=='measurement':
        reasons.append('Verify correspondence to the measured observable independently. Eigenvalue gaps are not optical thresholds.')
    factor=None
    if unit==spec['unit']:factor=1.
    elif unit in ENERGY and spec['unit'] in ENERGY:factor=ENERGY[spec['unit']]/ENERGY[unit]
    else:reasons.append('Incompatible units.')
    result=dict(id=r['id'],digest=r['digest'],metric=metric,calculated=r['metrics'][metric],unit=unit,
                reference=spec,unmatched=different,missing=missing,reasons=reasons,
                status='withheld',citationVerified=False,physicalConvergence='unresolved')
    if not reasons:
        reference=spec['value']*factor
        residual=result['calculated']-reference
        guard(math.isfinite(residual),'Non-finite residual')
        result.update(status='compared',scale=factor,referenceInTargetUnit=reference,residual=residual)
        if spec.get('uncertainty') is not None:result.update(referenceUncertainty=spec['uncertainty']*factor)
        if spec.get('tolerance') is not None:result.update(withinTolerance=abs(residual)<=spec['tolerance']*factor)
    study.note('reference-comparison',result)
    return result
