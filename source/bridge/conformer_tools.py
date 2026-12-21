"""Explicit local GFN2-xTB optimization / CREST search. No installation or networking."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import time

ELEMENTS = ' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ')
FLOAT = r'[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][-+]?[0-9]+)?'
LIMIT = 64 * 1024**2


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def number(s):
    check(re.fullmatch(FLOAT,s), 'Expected plain numeric XYZ coordinates')
    value=float(s.replace('D','E').replace('d','e'))
    check(math.isfinite(value),'Non-finite value')
    return value


def xyz_records(text, output=False):
    check(len(text)<=LIMIT and '\x00' not in text, 'Invalid XYZ file')
    lines=iter(text.splitlines())
    count=0
    for line in lines:
        if not line.strip():
            continue
        check(re.fullmatch(r'[0-9]{1,3}',line.strip()) and 2<=int(line)<=256,'Use 2–256 atoms')
        n=int(line)
        comment=next(lines,None)
        check(comment is not None,'Missing XYZ comment')
        atoms=[]
        for _ in range(n):
            row=next(lines,'').split()
            check(len(row)==4 and row[0].capitalize() in ELEMENTS[1:],'Use H–Ar XYZ coordinates without attributes')
            point=tuple(number(x) for x in row[1:])
            check(all(abs(x)<=10000 for x in point) and all(math.dist(point,a[1:])>=.1 for a in atoms),
                  'Atom collision or coordinate out of bounds')
            atoms.append((row[0].capitalize(),*point))
        count+=1
        check(count<=4096 if output else count==1,'Expected one input molecule or at most 4096 output frames')
        yield comment,atoms
    check(count,'Empty XYZ file')


def as_xyz(atoms, comment):
    return str(len(atoms))+'\n'+comment+'\n'+''.join(
        a[0]+' '+' '.join(format(x,'.16g') for x in a[1:])+'\n' for a in atoms)


def load(path, maxsize=LIMIT):
    check(path.is_file() and not path.is_symlink() and path.stat().st_size<=maxsize,'Missing, linked or oversized '+path.name)
    return path.read_text(encoding='utf-8-sig')


def parse(tool, log, frames, source):
    if tool=='xtb':
        check(re.search(r'geometry\s+optimization\s+converged\b',log,re.I) and
              re.search(r'\bnormal termination of xtb\b',log,re.I),'xTB optimization not confirmed')
    else:
        check(tool=='crest' and re.search(r'CREST\s+terminated normally\b',log,re.I),'CREST termination not confirmed')
    found=[]
    for i,(comment,atoms) in enumerate(xyz_records(frames,True),1):
        check([x[0] for x in atoms]==[x[0] for x in source],'Output atom order mismatch')
        if tool=='xtb':
            m=re.fullmatch(r'\s*energy\s*:\s*('+FLOAT+r')(?:\s+gnorm\s*:?\s*'+FLOAT+r'(?:\s+.*)?)?\s*',comment,re.I)
        else:
            m=re.fullmatch(r'\s*('+FLOAT+r')\s*',comment)
        check(m,'Missing or ambiguous energy in plain XYZ comment')
        e=number(m[1])
        check(abs(e)<1e7,'Energy outside supported range')
        found.append(dict(sourceIndex=i,energy=e,atoms=atoms))
    check(tool!='xtb' or len(found)==1,'Expected one optimized geometry')
    found.sort(key=lambda x:(x['energy'],x['sourceIndex']))
    for rank,row in enumerate(found,1):
        row.update(rank=rank,deltaKJmol=(row['energy']-found[0]['energy'])*2625.49963948)
    return found


def version(tool, header):
    check(re.search(r'\b'+tool+r'\b',header,re.I),'Unexpected executable banner')
    m=re.search(r'\bversion\s*[:=]?\s*v?([0-9]+\.[0-9]+(?:\.[0-9]+)?)',header,re.I)
    check(m and m[1].split('.')[0]==('6' if tool=='xtb' else '3'),'Use xTB 6.x or CREST 3.x')
    return m[1]


def available():
    if hasattr(os,'sched_getaffinity'):
        return len(os.sched_getaffinity(0))
    return (getattr(os,'process_cpu_count',os.cpu_count)() or 1)


def invoke(cmd, work, log, env, deadline):
    remaining=deadline-time.monotonic()
    check(remaining>0,'Time limit reached')
    # This adapter is a single-threaded CLI. Children also inherit the Linux CPU mask.
    child_setup=None
    if hasattr(os,'sched_setaffinity'):
        mask=sorted(os.sched_getaffinity(0))[:int(env['OMP_THREAD_LIMIT'])]
        def child_setup():
            os.sched_setaffinity(0,mask)
    with log.open('xb') as f:
        proc=subprocess.Popen(cmd,cwd=work,stdin=subprocess.DEVNULL,stdout=f,stderr=subprocess.STDOUT,
                              env=env,start_new_session=os.name!='nt',preexec_fn=child_setup)
        try:
            rc=proc.wait(timeout=remaining)
        except subprocess.TimeoutExpired:
            if os.name=='nt':
                taskkill=Path(os.environ['SystemRoot'])/'System32'/'taskkill.exe'
                subprocess.run([str(taskkill),'/PID',str(proc.pid),'/T','/F'],capture_output=True,check=False)
                if proc.poll() is None:
                    proc.kill()
            else:
                try:
                    os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:
                    pass
            proc.wait()
            raise TimeoutError('Local job stopped at time limit')
    check(rc==0,'Engine failed. Read '+log.name)
    return load(log)


def run(args):
    check(args.confirm,'Review the local executable, input, limits and directory before --confirm')
    check(1<=args.cpus<=min(128,available()) and 1<=args.seconds<=86400,'CPU or time limit exceeds availability')
    exe=Path(args.exe)
    check(exe.is_absolute() and exe.is_file() and os.access(exe,os.X_OK) and (os.name!='nt' or exe.suffix.lower()=='.exe'),
          'Supply an absolute path to your trusted local executable')
    tool=args.tool
    _,atoms=list(xyz_records(load(args.xyz,1024**2)))[0]
    electrons=sum(ELEMENTS.index(a[0]) for a in atoms)-args.charge
    spin=args.multiplicity-1
    check(abs(args.charge)<=32 and 0<=spin<=32 and 0<electrons and spin<=electrons and (electrons-spin)%2==0,
          'Check charge and multiplicity')
    work=args.out.absolute()
    work.mkdir(mode=0o700,exist_ok=False)
    env=dict(os.environ,OMP_NUM_THREADS=str(args.cpus),OMP_THREAD_LIMIT=str(args.cpus),OMP_DYNAMIC='false',
             OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',BLIS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
             TMPDIR=str(work),TEMP=str(work),TMP=str(work))
    start=time.monotonic()
    deadline=start+args.seconds
    banner=invoke([str(exe),'--version'],work,work/'version.log',env,min(deadline,start+15))
    release=version(tool,banner)
    canonical=as_xyz(atoms,'Aether local structure')
    with (work/'molecule.xyz').open('x',encoding='ascii',newline='\n') as f:
        f.write(canonical)
    cmd=[str(exe),'molecule.xyz','--chrg',str(args.charge),'--uhf',str(spin)]
    if tool=='xtb':
        cmd+=['--gfn','2','--opt','tight','--parallel',str(args.cpus)]
        filename='xtbopt.xyz'
    else:
        cmd+=['--gfn2','--T',str(args.cpus)]
        filename='crest_conformers.xyz'
    log=invoke(cmd,work,work/'calculation.log',env,deadline)
    check(not (work/'.xtboptfail').exists(),'Failed xTB optimization')
    rows=parse(tool,log,load(work/filename),atoms)
    result=dict(format='aether.conformers.v1',engine=tool,version=release,method='GFN2-xTB',
                charge=args.charge,multiplicity=args.multiplicity,energyUnit='Ha',cpus=args.cpus,
                timeLimitSeconds=args.seconds,elapsed=time.monotonic()-start,
                geometrySHA256=hashlib.sha256(canonical.encode('ascii')).hexdigest(),conformers=[])
    with (work/'ranked.xyz').open('x',encoding='ascii') as xyz:
        for r in rows:
            record=as_xyz(r['atoms'],'%.15g'%r['energy'])
            xyz.write(record)
            if r['rank']==1:
                with (work/'best.xyz').open('x',encoding='ascii') as best:
                    best.write(record)
            result['conformers'].append(dict(r,atoms=[dict(zip(('el','x','y','z'),a)) for a in r['atoms']]))
    with (work/'conformers.json').open('x',encoding='utf8') as out:
        json.dump(result,out,allow_nan=False)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tool',choices=['xtb','crest'])
    parser.add_argument('xyz',type=Path)
    parser.add_argument('--exe',required=True)
    parser.add_argument('--out',type=Path,required=True,help='new directory')
    parser.add_argument('--cpus',type=int,required=True)
    parser.add_argument('--seconds',type=int,required=True)
    parser.add_argument('--charge',type=int,default=0)
    parser.add_argument('--multiplicity',type=int,default=1)
    parser.add_argument('--confirm',action='store_true',help='I trust this local executable and its environment')
    args=parser.parse_args()
    try:
        result=run(args)
    except (OSError,ValueError,subprocess.SubprocessError) as e:
        parser.error(str(e))
    print(result['engine'],result['version'],len(result['conformers']),'geometry records, minimum',
          result['conformers'][0]['energy'],'Ha')


if __name__=='__main__':
    main()
