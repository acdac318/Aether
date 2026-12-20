"""Activate the matching packaged FP64 pair only in a local crystal worker."""
from contextlib import contextmanager
import ctypes
from functools import lru_cache
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
import sysconfig

ROOT = Path(__file__).resolve().parents[1]
RUST = 'AETHER_RUST_LIBRARY'
RADIAL = 'AETHER_RADIAL_LIBRARY'
THREADS = 'AETHER_RUST_THREADS'


def target():
    if sys.maxsize < 2**32:
        return None
    if sys.platform == 'win32':
        # The x64 Python interpreter can also run on an ARM64 Windows host.
        return 'x86_64-pc-windows-msvc' if sysconfig.get_platform() == 'win-amd64' else None
    arch = platform.machine().lower()
    arch = {'amd64': 'x86_64', 'arm64': 'aarch64'}.get(arch, arch)
    if arch not in ('x86_64', 'aarch64'):
        return None
    if sys.platform == 'darwin':
        return arch + '-apple-darwin'
    if sys.platform == 'linux':
        return arch + '-unknown-linux-gnu'
    return None


def bundled(root, triple, rust=True):
    """No executable search path, remote input, current directory or user cache."""
    folder = root / 'native' / triple
    if folder.resolve() != folder:
        raise ValueError('Unexpected native directory')
    manifest = json.loads((folder/'manifest.json').read_bytes())
    if manifest['target'] != triple:
        raise ValueError('Unexpected native target')
    if 'windows' in triple:
        names = {RADIAL:'gamma_radial.dll', RUST:'aether.dll'}
    else:
        suffix = '.dylib' if 'apple' in triple else '.so'
        names = {RADIAL:'gamma_radial'+suffix, RUST:'libaether'+suffix}
    paths = {}
    for key, name in names.items():
        if key == RUST and not rust:
            continue
        path = folder / name
        if path.resolve() != path or path.stat().st_size > 2**20:
            raise ValueError('Invalid native path')
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest['sha256'][name]:
            raise ValueError('Native library digest mismatch')
        paths[key] = str(path)
    radial = ctypes.CDLL(paths[RADIAL])
    if radial.aether_radial_abi() != 1:
        raise ValueError('Incompatible radial ABI')
    for symbol in ('aether_radial', 'aether_axial_v1', 'aether_axial_density_v1'):
        getattr(radial, symbol)
    if rust:
        dll = ctypes.CDLL(paths[RUST])
        for symbol in ('aether_rust_axial_v1', 'aether_rust_density_v1'):
            getattr(dll, symbol)
    return paths


def selection(job):
    """The desktop budget is a ceiling for both override and default concurrency."""
    off = os.environ.get('AETHER_RUST','').strip().lower() in ('0','off','false')
    changes = {RUST:None} if off else {}
    if (job.get('kind') != 'periodicNEO' or job.get('gammaKernel') == 'reference'
            or job.get('device','cpu') != 'cpu' or job.get('gradient') or job.get('angular')
            or job.get('optimization') or 'edgeMesh' in job or job.get('radialMode') == 'dense'
            or job.get('aoMode','auto') not in ('auto', 'separable')
            or job.get('bands',{}).get('mesh') != [1,1,1]):
        return changes
    triple = target()
    if (triple and (ROOT/'native').is_dir() and not os.environ.get(RADIAL)
            and not os.environ.get(RUST)):
        try:
            changes.update(bundled(ROOT, triple, rust=not off))
        except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
            print('Using standard periodic NEO kernels:', exc, file=sys.stderr)
    if not off and (changes.get(RUST) or os.environ.get(RUST)):
        available = len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count() or 1
        workers = int(os.environ.get(THREADS, '4'))
        if workers < 1:
            raise ValueError('AETHER_RUST_THREADS must be positive')
        changes[THREADS] = str(min(workers, available, job['cores']))
    return changes


@contextmanager
def activate(job):
    changes = selection(job)
    before = {key:os.environ.get(key) for key in changes}
    def apply(state):
        for key,value in state.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
    try:
        apply(changes)
        yield
    finally:
        apply(before)

@lru_cache(maxsize=4)
def _packed_library(path, root, triple):
    if not path:
        if not triple or not (root/'native').is_dir():
            return None
        path = bundled(root, triple)[RUST]
    if not Path(path).is_absolute():
        return None
    return ctypes.CDLL(path)


def kernel_library():
    """Use a configured library or the same verified desktop build as periodic NEO."""
    if os.environ.get('AETHER_RUST','').strip().lower() in ('0','off','false'):
        return None
    try:
        return _packed_library(os.environ.get(RUST), ROOT, target())
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None


@lru_cache(maxsize=4)
def _exchange_function(dll):
    fn = getattr(dll, 'aether_exchange_s8_v1', None)
    if fn is not None:
        fn.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_size_t]
        fn.restype = ctypes.c_int
    return fn


def half_exchange(eri, n):
    """Return packed symmetric K/2 or leave unsupported buffers to NumPy."""
    import numpy as np
    if (not isinstance(n, (int,np.integer)) or not 0 < n <= 65535 or
            not isinstance(eri,np.ndarray) or eri.dtype != np.float64 or
            not eri.flags.c_contiguous or not eri.flags.aligned):
        return None
    p = int(n)*(int(n)+1)//2
    if eri.shape != (p*(p+1)//2,):
        return None
    fn = _exchange_function(kernel_library())
    if fn is None:
        return None
    out = np.empty(eri.shape, dtype=np.float64)
    if fn(eri.ctypes.data, out.ctypes.data, n, eri.size):
        return None
    return out


def vwn_functions(evaluate, cfg):
    """Bind only a verified unpolarized LDA_X + LDA_C_VWN implementation."""
    import numpy as np
    from pyscf.dft import libxc
    if evaluate is not libxc.eval_xc:
        return None
    dll = kernel_library()
    args = getattr(dll, 'aether_vwn_args_v1', None)
    combine = getattr(dll, 'aether_vwn_sum_v1', None)
    if args is None or combine is None:
        return None
    args.argtypes = [ctypes.c_void_p]*2 + [ctypes.c_size_t]
    combine.argtypes = [ctypes.c_void_p]*5 + [ctypes.c_size_t]
    args.restype = combine.restype = None

    def evaluate_block(rho):
        if (rho.ndim != 1 or rho.dtype != np.float64 or not rho.flags.aligned
                or not rho.flags.c_contiguous or not rho.size):
            return None
        e, v = np.empty_like(rho), np.empty_like(rho)
        n = min(16384, rho.size)
        # Reuse the output rows for x and the cube root before back substitution.
        work = np.empty(4*n)
        for start in range(0, rho.size, n):
            region = slice(start, start+n)
            r, en, vr = rho[region], e[region], v[region]
            if not np.isfinite(r).all() or r.max() > 1e6:
                return None
            size = r.size
            np.maximum(r, 1e-15, out=vr)
            np.cbrt(vr, out=vr)
            np.divide(0.6203504908994, vr, out=en)
            np.sqrt(en, out=en)
            args(en.ctypes.data, work.ctypes.data, size)
            np.log(work[:2*size], out=work[:2*size])
            np.arctan(work[2*size:3*size], out=work[2*size:3*size])
            combine(r.ctypes.data, vr.ctypes.data, work.ctypes.data,
                    en.ctypes.data, vr.ctypes.data, size)
            # Keep the selected library's convention within a handful of
            # representable values of the exchange threshold.
            scratch = work[:size]
            np.subtract(r, 2e-15, out=scratch)
            np.abs(scratch, out=scratch)
            edge = scratch < 1e-29
            if edge.any():
                ex, vx = evaluate('lda,vwn',r[edge],spin=0,deriv=1)[:2]
                en[edge], vr[edge] = ex, vx[0]
        return e, v

    cuts = np.array([1e-15, 2e-15])
    sample = np.r_[0., -1e-16, np.nextafter(cuts,0.), cuts, np.nextafter(cuts,np.inf),
                   cuts*(1+1e-12), cuts*(1-1e-12), np.geomspace(1e-18,1e6,257)]
    ex, vx = evaluate('lda,vwn',sample,spin=0,deriv=1)[:2]
    a, b = evaluate_block(sample)
    if not (np.allclose(a, ex, rtol=6e-15, atol=3e-16) and
            np.allclose(b, vx[0], rtol=6e-15, atol=3e-16)):
        return None
    return evaluate_block
