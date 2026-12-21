"""Reviewed, pinned one-file Python skills. No user-supplied code, paths or launch arguments."""
import io,json,os,sys,subprocess,hashlib,math,zipfile,time
from pathlib import Path
PIN='5a870a583c179d9b9ee843e7cbde116a6110b4c7'
REGISTRY={
    'voltage':('mat-intercalation-voltage/scripts/calculate_voltage.py','c2e42c64a8eb542740b56de4cb276eb4b64804a613a2798e95f3b45a32df4646'),
    'orca-output':('chem-dft-orca-advanced-calculation/scripts/parse_orca_output.py','ccabfdca845529e7cf0cbb4847469264b461eac4a396b7cbef7f0275dadb882f')}
def check(ok,why):
    if not ok:raise ValueError(why)
def validate(q):
    check(set(q)=={'kind','skill','input'} and q['kind']=='isolatedSkill' and q['skill'] in REGISTRY,'Choose a reviewed isolatedSkill')
    payload=q['input']
    check(isinstance(payload,dict),'Expected a JSON object')
    if q['skill']=='voltage':
        check(set(payload)=={'e_full','e_empty','e_metal','n_metal','n_ions','electrons_per_ion'},'Specify three energies in eV, both atom counts and valence')
        check(all(type(v) in (int,float) and math.isfinite(v) and abs(v)<1e12 for v in payload.values()),'Invalid values')
        check(all(type(payload[k])==int and payload[k]>0 for k in ('n_metal','n_ions')) and payload['electrons_per_ion']>0,'Invalid stoichiometry')
    else:
        check(set(payload)=={'text'} and isinstance(payload['text'],str) and 0<len(payload['text'].encode())<=512*1024,'Supply ORCA text up to 512 KiB')
        check('ORCA TERMINATED NORMALLY' in payload['text'] and 'SCF CONVERGED AFTER' in payload['text'] and 'NOT CONVERGED' not in payload['text'],'Require completed converged output')
        check(payload['text'].count('FINAL SINGLE POINT ENERGY')==1,'Single point only')
    return REGISTRY[q['skill']]

def reviewed(q):
    name,expected=validate(q)
    p=Path(os.environ.get('AETHER_SKILL_ARCHIVE',''))
    check(p.is_absolute() and p.is_file(),'Operator must set AETHER_SKILL_ARCHIVE to a reviewed local git archive')
    with zipfile.ZipFile(p) as z:
        entry='skills/'+name
        check(z.comment==PIN.encode() and z.namelist().count(entry)==1 and z.getinfo(entry).file_size<=128*1024,'Review source revision')
        raw=z.read(entry)
    check(hashlib.sha256(raw).hexdigest()==expected,'Skill hash mismatch. No code executed.')
    return raw.decode('utf8')

CHILD=r"""
import ctypes as c,errno,json,sys,io,contextlib,resource
for key,n in [(resource.RLIMIT_AS,192*1024**2),(resource.RLIMIT_CPU,3),(resource.RLIMIT_CORE,0),
              (resource.RLIMIT_FSIZE,0),(resource.RLIMIT_NOFILE,16),(resource.RLIMIT_NPROC,0)]:
    resource.setrlimit(key,(n,n))
lib=c.CDLL('libseccomp.so.2')
lib.seccomp_init.restype=c.c_void_p
ctx=c.c_void_p(lib.seccomp_init(0x7fff0000))
if not ctx:raise SystemExit(42)
for name in ('socket socketpair connect accept accept4 bind listen sendto sendmsg sendmmsg ptrace clone fork vfork clone3 execve execveat mount umount2 setns unshare pivot_root bpf keyctl add_key request_key io_uring_setup userfaultfd memfd_create process_vm_readv process_vm_writev').split():
    num=lib.seccomp_syscall_resolve_name(name.encode())
    if num>=0 and lib.seccomp_rule_add(ctx,0x50000|errno.EPERM,num,0)!=0:raise SystemExit(42)
if lib.seccomp_load(ctx)!=0:raise SystemExit(42)
obj=json.load(sys.stdin)
mod={'__name__':'reviewed','__file__':'/skill/main.py'}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(obj['source'],mod['__file__'],'exec'),mod)
    val=obj['input']
    if obj['skill']=='voltage':data=mod['calculate_voltage'](**val)
    elif obj['skill']=='orca-output':
        data={k:mod['parse_'+k](val['text']) for k in ('energy','frequencies','orbital_energies')}
    else:data=mod['probe']()
print(json.dumps(data,allow_nan=False))
"""
def sandbox(obj):
    check(sys.platform=='linux','Requires Linux namespaces. Run inside Linux or WSL.')
    import sysconfig
    arch=sysconfig.get_config_var('MULTIARCH')
    stdlib='/usr/lib/python%d.%d'%sys.version_info[:2]
    loader={'aarch64-linux-gnu':'/lib/ld-linux-aarch64.so.1','x86_64-linux-gnu':'/lib64/ld-linux-x86-64.so.2'}.get(arch)
    check(loader and Path(stdlib).is_dir(),'Use distro Python on Linux arm64 or x86_64')
    cmd=['/usr/bin/bwrap','--unshare-all','--die-with-parent','--new-session','--cap-drop','ALL','--clearenv',
         '--ro-bind',sys.executable,'/usr/bin/python3','--ro-bind',stdlib,stdlib,
         '--ro-bind','/usr/lib/'+arch,'/usr/lib/'+arch,'--symlink','usr/lib','/lib',
         '--ro-bind',loader,loader,'--remount-ro','/','--','/usr/bin/python3','-I','-S','-B','-X','utf8','-c',CHILD]
    import selectors,signal,tempfile
    # Read at most 1 MiB combined. A stuck process or oversized output fails closed.
    with tempfile.TemporaryFile() as f,selectors.DefaultSelector() as sel:
        f.write(json.dumps(obj,allow_nan=False).encode());f.seek(0)
        with subprocess.Popen(cmd,env={'PATH':'/usr/bin:/bin'},stdin=f,stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True) as p:
            try:
                end=time.monotonic()+8
                for stream in (p.stdout,p.stderr):sel.register(stream,selectors.EVENT_READ,bytearray())
                out=sel.get_key(p.stdout).data
                err=sel.get_key(p.stderr).data
                while sel.get_map():
                    events=sel.select(max(0,end-time.monotonic()))
                    check(events and time.monotonic()<end,'Isolation timeout')
                    for key,_ in events:
                        chunk=os.read(key.fd,65536)
                        if not chunk:sel.unregister(key.fileobj)
                        key.data.extend(chunk)
                        check(len(out)+len(err)<=1048576,'Too much output')
                check(p.wait(timeout=max(.1,end-time.monotonic()))==0,'Isolated execution failed: '+err.decode(errors='replace')[-360:])
                return json.loads(out)
            finally:
                if p.poll() is None:os.killpg(p.pid,signal.SIGKILL)

def calculate(q):
    src=reviewed(q)
    name,sha=REGISTRY[q['skill']]
    obj=dict(skill=q['skill'],input=q['input'],source=src)
    if os.name=='nt':
        # WSL runner rechecks the digest. Never pass user input to a shell.
        host=Path(__file__).resolve()
        cmd=[str(Path(os.environ['SystemRoot'])/'System32/wsl.exe'),'--cd',str(host.parent),'--exec','/usr/bin/python3','-I','-B',host.name,'--host']
        r=subprocess.run(cmd,input=json.dumps(obj).encode(),capture_output=True,timeout=30)
        check(r.returncode==0,'WSL isolation failed. '+r.stderr.decode(errors='replace')[-320:])
        data=json.loads(r.stdout)
    else:data=sandbox(obj)
    result=dict(kind='isolatedSkill',skill=q['skill'],commit=PIN,source='https://github.com/learningmatter-mit/AtomisticSkills/blob/'+PIN+'/skills/'+name,
                license='MIT',copyright='Copyright (c) 2026 Bowen Deng',sha256=sha,output=data,execution='Linux bwrap + seccomp')
    if q['skill']=='voltage':
        result['voltageV']=data['voltage_V']
        v=q['input']
        ref=(v['e_empty']-v['e_full']+v['n_ions']*v['e_metal']/v['n_metal'])/(v['n_ions']*v['electrons_per_ion'])
        check(math.isclose(result['voltageV'],ref,abs_tol=1e-10,rel_tol=1e-12),'Inconsistent voltage')
    else:
        result['energyHa']=data['energy']['final_energy_hartree']
        check(math.isfinite(result['energyHa']),'Invalid energy')
    return result

if __name__=='__main__' and sys.argv[1:]==['--host']:
    obj=json.load(sys.stdin)
    name,sha=validate(dict(kind='isolatedSkill',skill=obj['skill'],input=obj['input']))
    check(hashlib.sha256(obj['source'].encode()).hexdigest()==sha,'Host digest mismatch')
    print(json.dumps(sandbox(obj),allow_nan=False))
