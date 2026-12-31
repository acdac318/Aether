"""Aether study MCP over stdio. Start with python -I bridge/study_mcp.py --root DIR."""
import argparse
import json
from pathlib import Path
import runpy
import sys

api=runpy.run_path(str(Path(__file__).with_name('study_api.py')))
Study=api['Study']
encode=api['encode']
defs={
 'trace':('boolean','Include Chrome trace events for each finished job and recorded phase.'),
 'forecast':('boolean','Include an estimate using recent similar verified molecular jobs.'),
 'replayTolerances':('object','Pre-register absolute replay limits by recorded metric name.'),
 'spec':('object','One local Aether calculation, including kind and all scientific settings.'),
 'requests':('array','Ordered job objects. Each has a kind.'),
 'id':('string','Persistent job id.'),
 'ids':('array','Subset of job ids. Omit for all.'),
 'text':('string','Research question, reasoning, caveats or next step to preserve.'),
 'changes':('object','Explicit top-level replacements. The old attempt remains available.'),
 'axes':('object','Parameter path to a nonempty array. E.g. {"bands.mesh":[[1,1,1],[2,2,2]]}.'),
 'scan':('array','Paths for one-factor comparisons, such as bands.mesh and toleranceHa.'),
 'maxNew':('integer','At most this many new jobs. Zero plans without running.'),
 'workers':('integer','Maximum simultaneous local CPU processes. Defaults to 1.'),
 'reuseWorker':('boolean','Reuse a bounded local Python process for compatible serial PySCF jobs. Requires workers=1. Default false.'),
 'maxCores':('integer','Total reserved CPU cores across active jobs, within host and operator limits.'),
 'maxMemoryMB':('integer','Total reserved solver memory in MB across active jobs. Leave room for interpreter and OS.'),
 'limit':('integer','Page size.'),'offset':('integer','Zero-based result offset.'),
 'metric':('string','Metric as recorded, e.g. deltaGapMeV or energyHa.'),
 'tolerance':('number','Largest tolerated sampled spread in the requested metric units.'),
 'force':('boolean','Record a new independent attempt even on an exact cache hit.'),
 'name':('string','Ice Ic, Ice Ih, Ice XI or another phase supported by iceRules.'),
 'repeat':('array','Three positive repetition counts.'),
 'options':('object','Options for the crystal generator.')}
tools={
 'compare_isotopes':('Compare static molecular D minus H energies. spec needs molecule (atom array in angstrom), sites (one-based H), method (NEO-HF or NEO-DFT), basis (string or series). For DFT set functional and epc. Optional target_accuracy with units, auto_recovery, max_seconds, reuse. One pair per new job.','spec! maxNew'),
 'timing':('Verified Study wall time, worker and failure costs, dependencies and optional Chrome trace.','trace'),
 'budget':('Read local CPU budget or set fixed limits once before launch. No billing or remote execution.','spec'),
 'preflight':('Screen inputs and check for existing attempts without starting a calculation.','requests!'),
 'skills':('Search research skills by goal (text) or return a single skill and pilot input (id).','text id limit'),
 'solve':('Use spec.goal and spec.job. Nuclear choices include static H/D energy or gap, NEO-TDDFT states or H/D centroid with spec.windowEV, proton tunnelling action or splitting, PCET rates or KIE, Lindblad populations and H/D infrared pulse excitation. Use the model inputs from the corresponding skill or examples/hd-pulse.json. Preview with maxNew=0. Repeat the same request with an authorized budget to resume. Report methodFacts, scope and units.','spec! maxNew workers maxCores maxMemoryMB'),
 'observable':('Read or check one scalar against a completed job. Supply id and spec with goal, optional action, unit, value, modeIndex. Withhold unmatched claims.','id! spec!'),
 'reparse':('Check a completed ORCA record with a second isolated reader. Set maxNew to 1 to authorize analysis.','id! maxNew'),
 'crosscheck':('Compare identical single points across installed PySCF, ORCA and Psi4. Preview by default. Supply engines, atoms, basis, charge, multiplicity, method, toleranceHa.','spec! maxNew workers maxCores maxMemoryMB'),
 'reference':('Check source, units and matched conditions for a recorded scalar. Saves reasons for withheld comparisons.','spec!'),
 'workflow':('Preview a scientific workflow. maxNew authorizes local jobs. Resume via spec.resume.','spec! maxNew workers maxCores maxMemoryMB reuseWorker'),
 'capabilities':('Discover available dispatchers, versions, local budgets and safety limits.',''),
 'studies':('List saved study titles and job counts on this server.',''),
 'crystal':('Generate a crystal structure for a local or periodic study.','name! repeat options'),
 'plan':('Save inputs without starting jobs.','requests! text'),
 'note':('Save an explanation, decision or handover.','text!'),
 'estimate':('Estimate from identical prior runs. Optional separate similar-job forecast.','requests! forecast'),
 'run':('Run one local job and persist the result. No remote submission.','spec! force'),
 'sweep':('Plan all combinations, then run local points within an optional shared budget.','spec! axes! maxNew workers maxCores maxMemoryMB reuseWorker'),
 'monitor':('Read the job ledger, saved handover and latest publication status.','offset limit'),
 'record':('Retrieve a saved input, result, versions and hashes.','id!'),
 'resume':('Run pending work and jobs orphaned on this host.','ids maxNew workers maxCores maxMemoryMB reuseWorker'),
 'recover':('Retry an excluded or failed calculation. Never changes the earlier attempt.','id! changes'),
 'recover_scf':('Preview or authorize up to two solver-only retries of a failed local SCF. Check state warnings.','id! maxNew'),
 'validate':('Check records and compare sampled convergence while holding other inputs constant.','metric tolerance scan'),
 'converge':('Compare one axis at a time about a reference spec. Defaults to planning only.','spec! axes! metric! tolerance! maxNew'),
 'compare':('Descriptive statistics over accepted values.','metric! ids'),
 'figure':('Save an SVG linked to completed jobs by id.','metric ids'),
 'cite':('Return required manuscript citations for Aether and guidance for the recorded methods.',''),
 'manuscript':('Export a new immutable publication bundle with linked evidence, methods and SI.','metric tolerance scan replayTolerances'),
 'supporting_info':('Build a full new publication bundle including the SI and failure ledger.','metric tolerance scan replayTolerances'),
 'audit':('Verify the latest export against its manifest and subsequent calculations.',''),
 'reproduce':('Recompute selected local results and compare metrics in a new set of jobs.','ids! maxNew')}


def schema(name):
    description,fields=tools[name]
    props={}
    required=[]
    if name not in ('capabilities','crystal','studies','skills'):
        props['study']=dict(type='string',minLength=1,description='Use the same exact study title to resume later.')
        required.append('study')
    for field in fields.split():
        key=field.rstrip('!')
        t,helptext=defs[key]
        props[key]=dict(type=t,description=helptext)
        if key in ('workers','maxCores','maxMemoryMB'):props[key]['minimum']=1
        if t=='array':props[key]['items']=dict(type={'requests':'object','repeat':'integer'}.get(key,'string'))
        if field.endswith('!'):required.append(key)
    return dict(name='aether_'+name,description=description,
                inputSchema=dict(type='object',properties=props,required=required,additionalProperties=False))


def call(name,args,config):
    if not name.startswith('aether_') or name[7:] not in tools:raise ValueError('Unknown tool')
    op=name[7:]
    desc=schema(op)['inputSchema']
    if not isinstance(args,dict) or set(args)-set(desc['properties']) or not set(desc['required'])<=set(args):
        raise ValueError('Check arguments for '+name)
    kinds={'integer':(int,), 'number':(float,int),'boolean':(bool,),'string':(str,), 'object':(dict,), 'array':(list,)}
    for k,val in args.items():
        field=desc['properties'][k]
        if type(val) not in kinds[field['type']] or (isinstance(val,list) and any(type(x) not in kinds[field['items']['type']] for x in val)):
            raise ValueError('Invalid '+k)
    if op=='skills':return Study.skills(args.get('text',''),key=args.get('id'),limit=args.get('limit',8))
    if op=='studies':return api['studies'](config.root)
    caps={k:getattr(config,k,None) for k in ('max_workers','max_cores','max_memory_mb')}
    if op=='capabilities':
        return dict(materials=sorted(api['module']('materials_study')['ROUTES']),
            molecular=['pyscf','orca','psi4','IR','NMR','NEO-HF','NEO-DFT','NEO-TDDFT','NEO-FCI','NEO-CASCI','NEO-CASSCF',
                       'NEO-MP2','NEO-CCSD','NEO-CCSD(T)','TDA','DeltaSCF','predictiveSCF','selectedCI','activeSpace'],
            isolatedSkills=sorted(api['module']('isolated_skills')['REGISTRY']),other=['isolatedSkill','ISOTOPE','neoPair','PCET','bands','sqd','vqe'],versions=api['versions'](),timeoutSeconds=config.timeout,
            localSchedule=api['_capacity'](api['_operator'](**caps)),
            scope='Local execution. SALMON preparation and output analysis. Node and local JS required for SQD/VQE. No uploads or remote jobs.',
            limits='Per-model physical and numerical checks apply. No queue time or price predictions for external systems.',
            example=dict(study='Nitrogen',spec=dict(kind='pyscf',method='casci',basis='sto-3g',
                atoms=[dict(el='N',x=0,y=0,z=z) for z in [0,1.1]],pyscf=dict(activeElectrons=6,activeOrbitals=6))))
    if op=='crystal':return api['crystal'](args['name'],args.get('repeat',[1,1,1]),**args.get('options',{}))
    s=Study(args['study'],config.root,timeout=config.timeout,profile=getattr(config,'profile',False),**caps)
    if op=='timing':return s.timing(trace=args.get('trace',False))
    if op=='budget':return s.budget(args.get('spec'))
    if op=='preflight':return s.preflight(args['requests'])
    if op=='compare_isotopes':
        return api['module']('study_isotopes')['compare'](s,**args['spec'],max_new=args.get('maxNew',0))
    local=dict(workers=args.get('workers',1),max_cores=args.get('maxCores'),max_memory_mb=args.get('maxMemoryMB'))
    if op in ('sweep','resume','workflow'):local['reuse_worker']=args.get('reuseWorker',False)
    def summary(d):
        return {k:d[k] for k in ('id','method','status','error','digest','metrics','inputHash')}
    def listing(tasks):return [summary(r) for r in s._records(tasks.ids)]
    ids=args.get('ids')
    budget=args.get('maxNew')
    if budget is not None and budget<0:raise ValueError('Specify a nonnegative maxNew')
    if op=='solve':return s.solve(args['spec'],max_new=args.get('maxNew',0),**local)
    if op=='observable':return s.observable(args['id'],args['spec'])
    if op=='reparse':return s.reparse(args['id'],max_new=args.get('maxNew',0))
    if op=='crosscheck':return s.crosscheck(args['spec'],max_new=args.get('maxNew',0),**local)
    if op=='reference':return s.reference(args['spec'])
    if op=='workflow':return s.workflow(args['spec'],max_new=args.get('maxNew',0),**local)
    if op=='plan':
        tasks=s.plan(args['requests'])
        if args.get('text'):s.note('plan',dict(text=args['text'],ids=tasks.ids))
        return listing(tasks)
    if op=='note':
        s.note('handover',args['text'])
        return dict(saved=True)
    if op=='estimate':
        if args.get('forecast'):return s.estimate(args['requests'],forecast=True)
        return s.estimate(args['requests'])
    if op=='run':return summary(s.run(args['spec'],force=args.get('force',False)))
    if op=='sweep':return listing(s.sweep(args['spec'],axes=args['axes'],max_new=budget,**local))
    if op=='monitor':
        offset,limit=args.get('offset',0),args.get('limit',100)
        page=s.monitor_page(offset,limit)
        events=[e if e['category']!='export' else dict(e,text={'directory':e['text']['directory']}) for e in s.events()]
        return dict(**page,events=events,
                    publishedSnapshot=any(e['category']=='export' for e in events))
    if op=='record':return s.get(args['id'])
    if op=='resume':return listing(s.resume(ids,max_new=budget,**local))
    if op=='recover':return summary(s.retry(args['id'],args.get('changes')))
    if op=='recover_scf':return s.recover_scf(args['id'],max_new=args.get('maxNew',0))
    options=dict(metric=args.get('metric'),tolerance=args.get('tolerance'),axes=args.get('scan'))
    if op=='converge':return s.converge(args['spec'],args['axes'],metric=args['metric'],tolerance=args['tolerance'],max_new=budget or 0)
    if op=='validate':return s.validate(**options)
    if op=='compare':return s.compare(args['metric'],ids)
    if op=='figure':return dict(path=s.figure([s.get(i) for i in ids] if ids else list(s.monitor(detail=True)),args.get('metric')))
    if op=='audit':return s.audit()
    if op in ('manuscript','supporting_info'):
        if 'replayTolerances' in args:options['replay_tolerances']=args['replayTolerances']
        return s.export(**options)
    if op=='cite':
        citation=runpy.run_path(str(Path(__file__).with_name('aether_citation.py')))['CITATION']
        exports=[e['text'] for e in s.events() if e['category']=='export']
        bib=(s.path/exports[-1]['directory']/'references.bib') if exports else None
        prior=bib.read_text(encoding='utf8') if bib and bib.is_file() and bib.resolve().is_relative_to(s.path.resolve()) else ''
        return dict(bibtex=prior if citation['bib'].strip() in prior else citation['bib'],
                    manuscriptCitationRequired=True,citation=citation['text'],keys=citation['keys'],ris=citation['ris'],cff=citation['cff'],
                    archivedBibliography=prior or None,
                    methods=sorted({d['method'] for d in s.monitor() if d['status']=='complete'}),
                    versions=s.env,referenceFile='references.bib in the publication bundle',
                    guidance='Citation is required for manuscripts. Cite the version actually used and the Aether paper when listed. Check archived records, basis, pseudopotential, engine and method citations before submission.')
    if op=='reproduce':
        if not ids:raise ValueError('Select explicit record ids')
        old=[s.get(i) for i in ids]
        if any(r['status']!='complete' for r in old):raise ValueError('Only completed jobs can be replicated')
        rows=[]
        for r in old if budget is None else old[:budget]:
            new=s.run(r['input'],force=True)
            rows.append(dict(original=r['id'],repeat=summary(new),sameEnvironment=r['versions']==new['versions'],
                differences={k:v-r['metrics'][k] for k,v in new['metrics'].items() if k in r['metrics']}))
        s.note('replication',rows)
        return rows


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--timeout',type=int,default=1800)
    parser.add_argument('--profile',action='store_true')
    parser.add_argument('--max-workers',type=int)
    parser.add_argument('--max-cores',type=int)
    parser.add_argument('--max-memory-mb',type=int)
    config=parser.parse_args()
    api['_operator'](config.max_workers,config.max_cores,config.max_memory_mb)
    for line in sys.stdin.buffer:
        obj={}
        try:
            obj=json.loads(line)
            if not isinstance(obj,dict):raise ValueError('Expected JSON-RPC object')
            if 'id' not in obj:continue
            method=obj['method']
            params=obj.get('params',{})
            if method=='initialize':
                v=params.get('protocolVersion')
                result=dict(protocolVersion=v if v in ('2024-11-05','2025-03-26','2025-06-18','2025-11-25') else '2025-06-18',
                            capabilities=dict(tools={}),serverInfo=dict(name='aether-studies',version=api['AETHER_VERSION']))
            elif method=='ping':result={}
            elif method=='tools/list':result=dict(tools=[schema(k) for k in tools])
            elif method=='tools/call':
                try:
                    value=call(params['name'],params.get('arguments',{}),config)
                    result=dict(content=[dict(type='text',text=encode(value))])
                except Exception as e:result=dict(isError=True,content=[dict(type='text',text=str(e))])
            else:raise ValueError('Unknown method')
            reply=dict(jsonrpc='2.0',id=obj['id'],result=result)
        except Exception as error:
            reply=dict(jsonrpc='2.0',id=obj.get('id') if isinstance(obj,dict) else None,error=dict(code=-32600,message=str(error)))
        sys.stdout.buffer.write(encode(reply).encode()+b'\n')
        sys.stdout.buffer.flush()


if __name__=='__main__':main()
