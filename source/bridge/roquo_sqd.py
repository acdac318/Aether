"""Send a verified numerical SQD packet from Aether over WSL SSH. Never forward IBM credentials."""
import argparse
import base64
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time


def ssh(command, payload=None):
    argv=['ssh','-T','-o','BatchMode=yes','-o','ConnectTimeout=10','-o','StrictHostKeyChecking=yes',
          '-o','ForwardAgent=no','-o','ClearAllForwardings=yes','-o','SendEnv=-*']
    sock=Path('/run/user')/str(os.getuid())/'windows-ssh-agent.socket'
    if sock.is_socket(): argv+=['-o','IdentityAgent='+str(sock)]
    env={k:os.environ[k] for k in ('HOME','USER','PATH','LANG','SSH_AUTH_SOCK') if k in os.environ}
    proc=subprocess.run(argv+['roquo',command],input=payload,text=True,capture_output=True,
                        env=env,timeout=70)
    if proc.returncode:
        if 'Permission denied' in proc.stderr:raise RuntimeError('SSH authentication required')
        reason=next((x for x in (proc.stderr+'\n'+proc.stdout).splitlines() if x.startswith(('sbatch:','ssh:','squeue:','Bad configuration','command-line','bash:','mkdir:','slurm:'))),'status '+str(proc.returncode))
        raise RuntimeError('Remote action failed. '+reason[:140])
    return proc.stdout.strip()


def jobscript(inp,chain=False):
    code=Path(__file__).with_name("hybrid_sqd.py").read_text(encoding="utf8")
    # No shell syntax, user metadata or Python from the input enters the script.
    worker=(code[:code.index('def prepare(')]+code[code.index('def operators('):code.index('def compare(')])
    if chain:
        code=Path(__file__).with_name('hubbard_sqd.py').read_text(encoding='utf8')
        worker=code[code.index('def validate('):code.index('def check(')]
    data=base64.b64encode(gzip.compress(json.dumps(inp,allow_nan=False).encode(),mtime=0)).decode()
    return """#!/bin/bash
#SBATCH -J aether-sqd
#SBATCH -p work
#SBATCH -t 00:05:00
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=3G
#SBATCH --export=NIL
#SBATCH --output=slurm.out
#SBATCH --error=slurm.err
set -eu
umask 077
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
/usr/bin/python3 -I -B - <<'PY'
import gzip,base64,time,numpy as np,hashlib,json,pathlib
"""+worker+"""
t0=time.monotonic()
data=json.loads(gzip.decompress(base64.b64decode('"""+data+"""')))
out=solve(data)
out['computeSeconds']=time.monotonic()-t0
out['numpy']=np.__version__
with open('result.tmp','x') as f:json.dump(out,f,allow_nan=False)
pathlib.Path('result.tmp').rename('result.json')
PY
"""


def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('packet',type=Path)
    p.add_argument('result',type=Path)
    group=p.add_mutually_exclusive_group()
    group.add_argument('--submit',action='store_true')
    group.add_argument('--collect',action='store_true')
    args=p.parse_args()
    if args.result.exists():raise FileExistsError('Choose a new result path')
    source=json.loads(args.packet.read_text())
    chain=source.get('format')=='aether.hubbard.v1'
    import runpy
    api=runpy.run_path(str(Path(__file__).with_name("hybrid_sqd.py")))
    if chain:
        clean=runpy.run_path(str(Path(__file__).with_name("hubbard_sqd.py")))['validate'](source)
    else:
        if source.get('format')!='aether.sqd.packet.v1' or not re.fullmatch('[0-9a-f]{64}',source['model']):
            raise ValueError('Packet expected')
        # Repeat the numeric allowlist at the client boundary. Extra keys never travel.
        rows=source['rows']
        cleanrows=[{k:r[k] for k in ('n','pairs','h1','eri','hf','core','angstrom')} for r in rows]
        model={'rows':cleanrows}
        sig=api['digest'](model)
        clean=api['packet']({'model':model,'fingerprint':sig},
            {'model':sig,'format':'aether.sqd.samples.v1','source':source['source'],
            'counts':[r['counts'] for r in rows],'shots':sum(rows[0]['counts'].values())})
        clean['model']=source['model']
        if api['digest'](source)!=api['digest'](clean):raise ValueError('Unexpected packet fields')
    script=jobscript(clean,chain)
    path='.aether-sqd/'+api['digest'](source)[:24]
    # Reuse only the unambiguous allocation of this user's existing work jobs.
    account='acct=$(squeue --me -t RUNNING -p work -h -o "%a" |sort -u); [[ "$acct" =~ ^[[:alnum:]_-]+$ ]] || exit 40; '
    if args.submit:
        out=ssh(account+'set -eu; umask 077; mkdir -p .aether-sqd; mkdir '+path+'; cd '+path+
                '; cat > run.sh; sbatch --account="$acct" --parsable run.sh > job.id; cat job.id',script)
        if not re.fullmatch(r'[0-9]+(;[\w.-]+)?',out):raise RuntimeError('Check scheduler record before any retry')
        print('Submitted one job. Use --collect with the same packet to resume.',flush=True)
    elif not args.collect:
        print(ssh(account+'sbatch --account="$acct" --test-only 2>&1',script)[:240])
        return
    for _ in range(45):
        data=ssh('set -eu; cd '+path+'; if test -s result.json; then cat result.json; '
                 'else id=$(cut -d";" -f1 job.id); squeue -h -j "$id" -o %T; fi')
        if data.startswith('{'):
            parsed=json.loads(data)
            if parsed['packet']!=api['digest'](source) or (not chain and parsed['model']!=source['model']):
                raise ValueError('Mismatched job')
            api['save'](args.result,parsed)
            print('Collected',len(parsed['rows']),'points in',round(parsed['computeSeconds'],3),'s on ROQUO')
            return
        if data not in ('RUNNING','PENDING','CONFIGURING','COMPLETING'):
            raise RuntimeError('Result unavailable. Inspect the existing job at '+path)
        if _%6==0:print(data,flush=True)
        time.sleep(10)
    print('Pending. Resume with --collect.')
    sys.exit(2)


if __name__=='__main__':run()
