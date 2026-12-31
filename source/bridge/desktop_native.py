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


def _vwn_numpy(r, en, vr, scratch_rows=None):
    """Binary64 counterpart of rust/lib.rs aether_vwn_args_v1 and sum_v1.

    On entry en holds sqrt(r_s), vr holds cbrt(rho). Reuse both rows
    as output. r=None means all densities are above both cutoffs.
    """
    import numpy as np
    x = en
    if scratch_rows is None:
        scratch_rows = np.empty((4,x.size))
    corr, den, t, tmp = scratch_rows[:,:x.size]
    np.multiply(x, x, out=corr)
    np.multiply(3.72744, x, out=den)
    den += corr
    den += 12.9352
    np.add(x, .10498, out=t)
    corr /= den
    np.log(corr, out=corr)
    np.multiply(t, t, out=tmp)
    tmp /= den
    np.log(tmp, out=tmp)
    tmp *= .031167608678943783
    corr += tmp
    np.multiply(2., x, out=tmp)
    tmp += 3.72744
    np.divide(6.15199081975908, tmp, out=tmp)
    np.arctan(tmp, out=tmp)
    tmp *= 1.2474243062431214
    corr += tmp
    corr *= .0310907
    np.multiply(3.72744*.10498, x, out=tmp)
    tmp /= t
    tmp += 12.9352
    tmp *= -.0310907/3
    tmp /= den
    derivative = tmp
    vr *= -.7385587663820223
    if r is not None:
        vr[r <= 2e-15] = 0.
    np.add(vr, corr, out=en)
    vr *= 4./3.
    vr += corr
    vr += derivative
    if r is not None:
        empty = r < 1e-15
        en[empty] = vr[empty] = 0.


def vwn_functions(evaluate, cfg):
    """Bind only a verified unpolarized LDA_X + LDA_C_VWN implementation."""
    import numpy as np
    from pyscf.dft import libxc
    if (evaluate is not libxc.eval_xc or 'lda,vwn' in getattr(libxc, '_CUSTOM_FUNC_R', {})
            or libxc.parse_xc('lda,vwn') != ((0.,0.,0.),((1,1.),(7,1.)))
            or os.environ.get('AETHER_RUST','').strip().lower() in ('0','off','false')):
        return None
    dll = kernel_library()
    args = getattr(dll, 'aether_vwn_args_v1', None)
    combine = getattr(dll, 'aether_vwn_sum_v1', None)
    rust = args is not None and combine is not None
    if rust:
        args.argtypes = [ctypes.c_void_p]*2 + [ctypes.c_size_t]
        combine.argtypes = [ctypes.c_void_p]*5 + [ctypes.c_size_t]
        args.restype = combine.restype = None

    # On Windows x64 the NumPy cube-root loop dominates the portable
    # path. Keep a single rounding path for dense and mixed-density
    # blocks, including their tails. Native kernels use the original cbrt.
    refine = not rust and target() == 'x86_64-pc-windows-msvc'

    def evaluate_block(rho, *, hartree=None):
        if ('lda,vwn' in getattr(libxc, '_CUSTOM_FUNC_R', {})
                or rho.ndim != 1 or rho.dtype != np.float64 or not rho.flags.aligned
                or not rho.flags.c_contiguous or not rho.size):
            return None
        n = min(16384, rho.size)
        bulk = not rust and rho.size>n and rho.min()>2e-15+1e-29 and rho.max()<=1e6
        # Optional single-owner inverse FFT. Reject the entire request before
        # the first write if any tile could require edge or fallback handling.
        if hartree is not None and not (
                refine and bulk and type(hartree) is np.ndarray
                and hartree.dtype == np.float64 and hartree.shape == rho.shape
                and hartree.flags.c_contiguous and hartree.flags.writeable
                and hartree.flags.aligned and not np.may_share_memory(rho, hartree)):
            return None
        e = np.empty(n) if hartree is not None else np.empty_like(rho)
        v = np.empty_like(rho)
        # Reuse the output rows for x and the cube root before back substitution.
        work = np.empty(4*n) if rust else None
        scratch_rows = None if rust else np.empty((4,n))
        for start in range(0, rho.size, n):
            region = slice(start, start+n)
            r, vr = rho[region], v[region]
            en = e[region] if hartree is None else e[:r.size]
            dense = bulk
            if rust:
                if not np.isfinite(r).all() or r.max() > 1e6:
                    return None
            elif not bulk:
                # Extrema also reject NaN and either infinity. Bulk densities
                # outside the cutoff region need no masks or edge corrections.
                lo, hi = r.min(), r.max()
                if not (lo > -np.inf and hi <= 1e6):
                    return None
                if hi < 1e-15:
                    en.fill(0.)
                    vr.fill(0.)
                    continue
                dense = lo > 2e-15 + 1e-29
            size = r.size
            source = r
            if not dense:
                source = np.maximum(r, 1e-15, out=en)
            if not refine:
                np.cbrt(source, out=vr)
            else:
                # The positive density is bounded by [1e-15, 1e6].
                # Correct the log/exp seed by (rho / y**2 - y) / 3.
                # Use the residual form to avoid adding two large terms.
                np.log2(source, out=vr)
                vr *= 1./3.
                np.exp2(vr, out=vr)
                tmp = scratch_rows[0,:size]
                np.multiply(vr, vr, out=tmp)
                np.divide(source, tmp, out=tmp)
                tmp -= vr
                tmp *= 1./3.
                vr += tmp
            np.divide(0.6203504908994, vr, out=en)
            np.sqrt(en, out=en)
            if rust:
                args(en.ctypes.data, work.ctypes.data, size)
                np.log(work[:2*size], out=work[:2*size])
                np.arctan(work[2*size:3*size], out=work[2*size:3*size])
                combine(r.ctypes.data, vr.ctypes.data, work.ctypes.data,
                        en.ctypes.data, vr.ctypes.data, size)
            else:
                _vwn_numpy(None if dense else r, en, vr, scratch_rows)
            if hartree is not None:
                # Keep the separate FP64 operations of the scalar field.
                # Do one full energy dot after the loop, never per tile.
                h = hartree[region]
                np.add(h, vr, out=vr)
                h *= .5
                h += en
                continue
            if dense:
                continue
            # Keep the selected library's convention within a handful of
            # representable values of the exchange threshold.
            # Both outputs are complete. Reuse the dead correlation row
            # for the cutoff check, including mixed tails after dense tiles.
            scratch = work[:size] if rust else scratch_rows[0,:size]
            np.subtract(r, 2e-15, out=scratch)
            np.abs(scratch, out=scratch)
            edge = scratch < 1e-29
            if edge.any():
                ex, vx = evaluate('lda,vwn',r[edge],spin=0,deriv=1)[:2]
                en[edge], vr[edge] = ex, vx[0]
        if hartree is not None:
            return v, np.dot(hartree, rho)
        return e, v

    cuts = np.array([1e-15, 2e-15])
    sample = np.r_[0., -1e-16, np.nextafter(cuts,0.), cuts, np.nextafter(cuts,np.inf),
                   cuts*(1+1e-12), cuts*(1-1e-12), np.geomspace(1e-18,1e6,257)]
    ex, vx = evaluate('lda,vwn',sample,spin=0,deriv=1)[:2]
    a, b = evaluate_block(sample)
    if not (np.allclose(a, ex, rtol=6e-15, atol=3e-16) and
            np.allclose(b, vx[0], rtol=6e-15, atol=3e-16)):
        return None
    evaluate_block.backend = 'rust' if rust else 'numpy'
    evaluate_block.dense_hartree = refine
    return evaluate_block
