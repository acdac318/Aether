"""Activate the matching packaged FP64 pair only in a local crystal worker."""
from contextlib import contextmanager
import ctypes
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
