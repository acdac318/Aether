"""Screen complete single-thread Gamma jobs against a warmed reference.

Set AETHER_RUST_LIBRARY and AETHER_RADIAL_LIBRARY to trusted absolute paths.
python tests/pbc101.py --previous previous/bridge --cases LiH displaced
"""
import argparse
import json
import os
from pathlib import Path
import runpy
import statistics
import time

ROOT=Path(__file__).resolve().parents[1]
os.environ['AETHER_RUST_THREADS']='1'
validation=runpy.run_path(str(ROOT/'tests'/'periodic_speed_100.py'))
compare=validation['compare']
new=validation['NEO']['calculate']
labels=validation['LABELS']


def job(case):
    if case=='H4':
        return validation['cell']()
    if case=='H4-asym':
        return validation['cell'](2,.08)
    j=json.loads((ROOT/'tests'/'rust-lih.json').read_text(encoding='utf8'))
    if case=='displaced':
        j['bands']['atoms'][1]['x']+=.02
    if case=='z':
        j['bands']['atoms'][1]['z']+=.02
    return j


def screen(old,case,args):
    j=job(case)
    def run(tag):
        os.environ['AETHER_GAMMA_JOINT']='on' if tag in ('joint','all') else 'off'
        os.environ['AETHER_RUST_LC']='auto' if tag in ('lc','both','all') else 'off'
        os.environ['AETHER_GAMMA_PRODUCT_DAG']='auto' if tag in ('dag','both','all') else 'off'
        fun=old if tag=='standard' else new
        t=time.perf_counter()
        c=time.process_time()
        result=fun(j)
        dt=time.perf_counter()-t
        cpu=time.process_time()-c
        return result,dt,cpu
    reference=run('standard')[0]
    def record(tag):
        test,dt,cpu=run(tag)
        metrics=compare(reference,test)
        return dict(elapsed=dt,cpu=cpu,differences=metrics,
                    cycles=[len(test[label]['trace']) for label in labels],
                    shiftMeV=test['deltaGapMeV'],dag=test['acceleration'].get('productDAG'),
                    joint=test['acceleration'].get('jointInverseSteps'),lc=test['acceleration'].get('rustLCVerified'))
    base=[record('standard') for _ in range(args.repeats)]
    ref=statistics.median(x['elapsed'] for x in base)
    print(json.dumps(dict(case=case,method='standard',baselineSeconds=ref,records=base)),flush=True)
    methods=args.methods
    if case in ('H4','H4-asym','z'):
        methods=['all' if 'all' in methods else 'both']
    kept={name:[] for name in methods}
    for i in range(args.repeats):
        if args.interleave and i%2==0 and kept:
            print(json.dumps(dict(case=case,method='paired-standard',records=[record('standard')])),flush=True)
        for name in (methods if i%2==0 else methods[::-1]):
            if name not in kept:
                continue
            entry=record(name)
            kept[name].append(entry)
            if entry['elapsed']>ref or i+1==args.repeats:
                rows=kept.pop(name)
                median=statistics.median(x['elapsed'] for x in rows)
                print(json.dumps(dict(case=case,method=name,baselineSeconds=ref,
                    aboveStandard=entry['elapsed']>ref,records=rows,medianSeconds=median,
                    ratio=ref/median)),flush=True)
        if args.interleave and i%2==1:
            print(json.dumps(dict(case=case,method='paired-standard',records=[record('standard')])),flush=True)
        if not kept:
            break


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--previous',required=True,type=Path)
    parser.add_argument('--cases',nargs='+',choices=['H4','H4-asym','LiH','displaced','z'],default=['LiH'])
    parser.add_argument('--repeats',type=int,default=3)
    parser.add_argument('--interleave',action='store_true',help='Retest the original in alternating trial order')
    parser.add_argument('--methods',nargs='+',choices=['lc','dag','both','joint','all'],default=['both','dag','lc'])
    args=parser.parse_args()
    if args.repeats<1:
        parser.error('Use a positive repeat count')
    old=runpy.run_path(str(args.previous/'periodic_neo.py'))['calculate']
    for case in args.cases:
        screen(old,case,args)

