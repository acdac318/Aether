"""GFN2-xTB through the native libxtb C ABI. All handles are job-local."""
import ctypes as c
import hashlib
import math
import os
from pathlib import Path
import sys
import time
from contextlib import ExitStack

BOHR_A = 0.529177210903
# A fixed proper rotation (quaternion 2,3,5,7) avoids an axis-aligned
# out-of-plane derivative discontinuity observed with libxtb 6.7.1.
_FRAME = ((-61,2,62),(58,-29,58),(22,82,19))
_INVERSE = tuple(zip(*_FRAME))


def _rotate(v, matrix=_FRAME):
    return [(a*x+b*y+d*z)/87.0 for x,y,z in _triples(v) for a,b,d in matrix]


ELEMENTS = ("_ H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
            "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te "
            "I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt "
            "Au Hg Tl Pb Bi Po At Rn").split()


def _library_file():
    # Native code is a host dependency, never an input from a job or a web client.
    explicit = os.environ.get('AETHER_XTB_LIBRARY')
    if explicit:
        p = Path(explicit)
        if not p.is_absolute() or not p.is_file():
            raise ValueError('AETHER_XTB_LIBRARY must point to an installed library by absolute path')
        return p.resolve()
    if os.name == 'nt':
        names = ('libxtb.dll', 'xtb.dll', 'libxtb-6.dll', 'libxtb-0.dll')
        folders = [Path(sys.prefix)/'Library'/'bin']
    else:
        import sysconfig
        names = ('libxtb.6.dylib', 'libxtb.dylib') if sys.platform=='darwin' else ('libxtb.so.6', 'libxtb.so')
        folders = [Path(sys.prefix)/'lib', Path('/usr/local/lib'), Path('/opt/homebrew/lib'),
                   Path('/usr/lib')/(sysconfig.get_config_var('MULTIARCH') or ''), Path('/usr/lib64'), Path('/usr/lib')]
    return next((p.resolve() for d in folders for f in names if (p:=d/f).is_file()), None)


def identity():
    p = _library_file()
    if p is None:
        return None
    return dict(file=p.name, sha256=hashlib.sha256(p.read_bytes()).hexdigest())


def _bind():
    file = _library_file()
    if file is None:
        raise RuntimeError('Install native libxtb and set AETHER_XTB_LIBRARY to its absolute path. See docs/gfn2-xtb.md')
    lib = c.CDLL(str(file))
    ptr, i, d = c.c_void_p, c.c_int, c.c_double
    pi, pd = c.POINTER(i), c.POINTER(d)
    def bind(name, out, *args):
        fn = getattr(lib, 'xtb_'+name)
        fn.restype, fn.argtypes = out, args
    bind('getAPIVersion', i)
    version = lib.xtb_getAPIVersion()
    if version//10000 not in (1,2):
        raise RuntimeError('Unsupported libxtb C API '+str(version))
    for key in ('Environment','Molecule','Results','Calculator'):
        bind('del'+key, None, c.POINTER(ptr))
        if key!='Molecule':
            bind('new'+key, ptr)
    bind('newMolecule', ptr, ptr, pi, pi, pd, pd, pi, pd, c.POINTER(c.c_bool))
    bind('updateMolecule', None, ptr, ptr, pd, pd)
    bind('checkEnvironment', i, ptr)
    bind('getError', None, ptr, c.c_char_p, pi)
    bind('setVerbosity', None, ptr, i)
    bind('loadGFN2xTB', None, ptr, ptr, ptr, c.c_char_p)
    bind('setAccuracy', None, ptr, ptr, d)
    bind('setMaxIter', None, ptr, ptr, i)
    bind('setElectronicTemp', None, ptr, ptr, d)
    bind('singlepoint', None, ptr, ptr, ptr, ptr)
    bind('copyResults', ptr, ptr)
    for field in ('Energy','Gradient','Charges','Dipole'):
        bind('get'+field, None, ptr, ptr, pd)
    return lib,version


def _own(stack, lib, name, address):
    if not address:
        raise RuntimeError('libxtb returned an empty '+name)
    obj = c.c_void_p(address)
    stack.callback(getattr(lib,'xtb_del'+name), c.byref(obj))
    return obj


class _System:
    def __init__(self, stack, numbers, xyz, charge, mult, accuracy, cycles, temp):
        lib,self.version = _bind()
        self.lib = lib
        self.n = n = len(numbers)
        self.env = _own(stack, lib, 'Environment', lib.xtb_newEnvironment())
        self.call('setVerbosity',0)
        self.mol = _own(stack, lib, 'Molecule', self.call('newMolecule', c.byref(c.c_int(n)),
            (c.c_int*n)(*numbers), (c.c_double*(3*n))(*_rotate(xyz)), c.byref(c.c_double(charge)),
            c.byref(c.c_int(mult-1)), None, None))
        self.calc = _own(stack, lib, 'Calculator', lib.xtb_newCalculator())
        self.call('loadGFN2xTB', self.mol, self.calc, None)
        self.call('setAccuracy', self.calc, accuracy)
        self.call('setMaxIter', self.calc, cycles)
        self.call('setElectronicTemp', self.calc, temp)
        self.centre = _own(stack, lib, 'Results', lib.xtb_newResults())
        self.calls = 0

    def call(self,name,*args):
        value = getattr(self.lib,'xtb_'+name)(self.env,*args)
        if self.lib.xtb_checkEnvironment(self.env):
            buf = c.create_string_buffer(4096)
            self.lib.xtb_getError(self.env,buf,c.byref(c.c_int(len(buf)-1)))
            raise RuntimeError('libxtb '+name+' failed: '+buf.value.decode('utf-8','replace').strip())
        return value

    def solve(self, xyz=None, restart=False, *, energy_only=False):
        with ExitStack() as temporary:
            if xyz is None:
                result = self.centre
            else:
                self.call('updateMolecule', self.mol, (c.c_double*(3*self.n))(*_rotate(xyz)), None)
                # Start both sides from the centre, never from the other displaced geometry.
                handle = self.lib.xtb_copyResults(self.centre) if restart else self.lib.xtb_newResults()
                result = _own(temporary,self.lib,'Results',handle)
            self.call('singlepoint', self.mol,self.calc,result)
            self.calls += 1
            def get(key,size):
                a = (c.c_double*size)(*([math.nan]*size))
                self.call('get'+key,result,a)
                if not all(map(math.isfinite,a)):
                    raise ArithmeticError('Nonfinite GFN2-xTB '+key)
                return list(a)
            row = dict(energyHa=get('Energy',1)[0])
            if not energy_only:
                row['gradientHaBohr']=_rotate(get('Gradient',3*self.n),_INVERSE)
            if xyz is None:
                row.update(chargesE=get('Charges',self.n),dipoleEBohr=_rotate(get('Dipole',3),_INVERSE))
            return row


def _real(val, name, low, high):
    if type(val) not in (int,float) or not low<=val<=high:
        raise ValueError(f'Invalid {name}: expected {low} through {high}')
    return float(val)


def _integer(val,name,minimum=1):
    if type(val)!=int or not minimum<=val<=2147483647:
        raise ValueError('Invalid '+name)
    return val


def _triples(v):
    return [v[i:i+3] for i in range(0,len(v),3)]


def calculate(job):
    start = time.monotonic()
    keys = {'kind','atoms','charge','multiplicity','accuracy','temperatureK','maxCycles',
            'task','coordinates','stepBohr','reuse','verify','memoryMB','maxSeconds','cores'}
    if type(job)!=dict or job.get('kind')!='gfn2Xtb' or not set(job)<=keys:
        raise ValueError('Use a gfn2Xtb job for an isolated molecule with supported options')
    task = job.get('task','gradient')
    reuse,verify = job.get('reuse',True),job.get('verify','sample')
    if task not in ('energy','gradient','hessian','batch') or type(reuse)!=bool or verify not in ('sample','all','none'):
        raise ValueError('Check task, reuse and verify settings')
    atoms = job.get('atoms')
    if not isinstance(atoms,list) or not atoms:
        raise ValueError('Supply atoms with el,x,y,z in angstrom')
    numbers,xyz = [],[]
    for a in atoms:
        if not isinstance(a,dict) or set(a)!={'el','x','y','z'} or a['el'] not in ELEMENTS[1:]:
            raise ValueError('Use el,x,y,z records for H through Rn')
        numbers.append(ELEMENTS.index(a['el']))
        xyz.extend(_real(a[k],k,-1e6,1e6)/BOHR_A for k in 'xyz')
    n = len(atoms)
    q = _integer(job.get('charge',0),'charge',-sum(numbers))
    m = _integer(job.get('multiplicity',1),'multiplicity')
    ne = sum(numbers)-q
    if ne<1 or ne<m-1 or (ne-m+1)%2 or abs(q)>n*4:
        raise ValueError('Check electron count, charge and multiplicity')
    acc = _real(job.get('accuracy',0.001),'accuracy',1e-4,1e3)
    temp = _real(job.get('temperatureK',300),'temperatureK',1,1e5)
    cycles = _integer(job.get('maxCycles',250),'maxCycles')
    budget = _integer(job.get('memoryMB',1024),'memoryMB')
    deadline = start+_integer(job.get('maxSeconds',720),'maxSeconds')
    if _integer(job.get('cores',1),'cores')!=1:
        raise ValueError('Use one CPU thread per GFN2 worker and distribute independent jobs with Study')
    step = _real(job.get('stepBohr',0.001),'stepBohr',1e-6,0.1)
    if task in ('energy','gradient') and 'coordinates' in job:
        raise ValueError('Select hessian or batch to displace coordinates')
    coords = job.get('coordinates') if task not in ('gradient','energy') else []
    if coords is None:
        coords = [dict(atom=i,axis=k) for i in range(n) for k in 'xyz']
    if not isinstance(coords,list) or (not coords and task not in ('gradient','energy')):
        raise ValueError('Use a nonempty coordinate list')
    ids = []
    for a in coords:
        if (type(a)!=dict or set(a)!={'atom','axis'} or type(a['atom'])!=int or
                not 0<=a['atom']<n or a['axis'] not in ('x','y','z')):
            raise ValueError('Each coordinate needs an atom index from zero and axis x, y or z')
        ids.append(3*a['atom']+'xyz'.index(a['axis']))
    if len(set(ids))!=len(ids):
        raise ValueError('Duplicate coordinate')
    nc = len(ids)
    # Dense native matrices plus the retained Python results. Estimate, not an OS limit.
    estimate = 32+math.ceil((8*24*(9*n)**2+160*nc*(nc if task=='hessian' else 3*n))/2**20)
    if estimate>budget:
        raise MemoryError(f'Estimated GFN2 workspace {estimate} MiB exceeds memory budget')
    if len({tuple(v) for v in _triples(xyz)})!=n:
        raise ValueError('Duplicate positions')
    checks,rows,columns = [],[],[]
    with ExitStack() as stack:
        system = _System(stack,numbers,xyz,q,m,acc,cycles,temp)
        centre = system.solve(energy_only=True) if task=='energy' else system.solve()
        if abs(sum(centre['chargesE'])-q)>1.e-5:
            raise ArithmeticError('Partial charge sum mismatch')
        for col,j in enumerate(ids):
            pair = []
            for sign in (1,-1):
                if time.monotonic()>=deadline:
                    raise TimeoutError('GFN2 displacement budget exceeded')
                displaced = xyz.copy()
                displaced[j] += sign*step
                row = system.solve(displaced,reuse)
                if reuse and (verify=='all' or (verify=='sample' and col==0)):
                    ref = system.solve(displaced,False)
                    de = abs(row['energyHa']-ref['energyHa'])
                    dg = max(abs(x-y) for x,y in zip(row['gradientHaBohr'],ref['gradientHaBohr']))
                    checks.append(dict(index=col,sign=sign,energyErrorHa=de,maxGradientErrorHaBohr=dg))
                    if de>1.e-8 or dg>1.e-6:
                        raise ArithmeticError('GFN2 restart check failed. Set reuse=false and check the electronic state.')
                if task=='batch':
                    rows.append(dict(coordinate=coords[col],offsetBohr=sign*step,energyHa=row['energyHa'],
                                     gradientHaBohr=_triples(row['gradientHaBohr'])))
                pair.append(row)
            if task=='hessian':
                columns.append([(pair[0]['gradientHaBohr'][a]-pair[1]['gradientHaBohr'][a])/(2*step) for a in ids])
        calls = system.calls
    if time.monotonic()>=deadline:
        raise TimeoutError('GFN2 time budget exceeded')
    if task=='energy':
        centre['gradientPolicy']='libxtb singlepoint may compute gradients internally; no gradient retrieval'
    else:
        centre['maxGradientHaBohr']=max(map(abs,centre['gradientHaBohr']))
        centre['gradientHaBohr'] = _triples(centre['gradientHaBohr'])
    result = dict(format='aether.gfn2-xtb.v1',kind='gfn2Xtb',method='GFN2-xTB',engine='libxtb',
                  apiVersion=system.version,library=identity(),task=task,temperatureK=temp,
                  charge=q,multiplicity=m,accuracy=acc,maxCycles=cycles,converged=True,
                  coordinates=coords,evaluations=calls,
                  restartCount=2*nc if reuse else 0,restartChecks=checks,stepBohr=step if nc else None,
                  estimatedMemoryMB=estimate,warnings=[],**centre)
    if rows:
        result['points']=rows
    if columns:
        result['hessianHaBohr2'] = [[(columns[i][j]+columns[j][i])*0.5 for j in range(nc)] for i in range(nc)]
        result['rawAsymmetryHaBohr2'] = max(abs(columns[i][j]-columns[j][i]) for i in range(nc) for j in range(nc))
        if result['rawAsymmetryHaBohr2']>1e-4:
            result['warnings'].append('Large raw Hessian asymmetry. Check tighter SCC, step size and frame dependence.')
        result['warnings'].append('Central differences of analytic gradients. Test step size and SCC accuracy before interpreting modes.')
    if nc and reuse and len(checks)<nc*2:
        result['warnings'].append('Not every restart was checked against a cold start. Use verify=all for that comparison.')
    result['elapsedSeconds']=time.monotonic()-start
    return result
