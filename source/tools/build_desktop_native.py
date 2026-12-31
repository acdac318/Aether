"""Cross-build Aether's own desktop kernels using rustc, rust-lld and Zig cc.

Install Rust targets separately using rustup target add TARGET. Only the
build host needs compilers. No third-party libraries are linked.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'work/desktop-native'
TARGETS = {
    'Windows': ('x86_64-pc-windows-msvc',),
    'Linux': ('x86_64-unknown-linux-gnu', 'aarch64-unknown-linux-gnu'),
    'Mac': ('x86_64-apple-darwin', 'aarch64-apple-darwin'),
}
SOURCES = ('rust/lib.rs', 'bridge/gamma_radial.c')
EXPORTS = ('aether_rust_axial_v1', 'aether_rust_density_v1', 'aether_fock_v1', 'aether_exchange_s8_v1',
           'aether_vwn_args_v1', 'aether_vwn_sum_v1', 'aether_lc_plane_v1',
           'aether_spin_pair_v1', 'aether_diis_fock_v1', 'aether_rhf_s8_v1', 'aether_gamma_sp_v1')


def libraries(target):
    if 'windows' in target:
        return 'aether.dll', 'gamma_radial.dll'
    suffix = '.dylib' if 'apple' in target else '.so'
    return 'libaether' + suffix, 'gamma_radial' + suffix


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sources():
    return {src: digest((ROOT / src).read_bytes()) for src in SOURCES}


def check_target(target, data):
    # Reject accidentally mixed target architectures before distribution.
    arm = target.startswith('aarch64')
    if 'windows' in target:
        pe = int.from_bytes(data[60:64], 'little')
        ok = data[:2] == b'MZ' and data[pe:pe+6] == b'PE\x00\x00\x64\x86'
    elif 'apple' in target:
        ok = data[:4] == b'\xcf\xfa\xed\xfe' and int.from_bytes(data[4:8], 'little') == (0x100000c if arm else 0x1000007)
    else:
        ok = data[:6] == b'\x7fELF\x02\x01' and int.from_bytes(data[18:20], 'little') == (183 if arm else 62)
    if not ok:
        raise ValueError(f'Native library does not match {target}')


def package(osname, directory=OUT):
    files = {}
    for target in TARGETS[osname]:
        folder = directory / target
        if not (folder / 'manifest.json').is_file():
            raise FileNotFoundError(f'Run python tools/build_desktop_native.py {target} before packaging')
        manifest = (folder / 'manifest.json').read_bytes()
        meta = json.loads(manifest)
        if meta['target'] != target or meta['sources'] != sources():
            raise ValueError('Rebuild stale desktop libraries for ' + target)
        for name in libraries(target):
            path = folder / name
            if path.resolve() != directory.resolve() / target / name:
                raise ValueError('Unexpected native path')
            data = path.read_bytes()
            check_target(target, data)
            if meta['sha256'][name] != digest(data):
                raise ValueError('Native library digest mismatch for ' + target)
            files['native/' + target + '/' + name] = data
        files['native/' + target + '/manifest.json'] = manifest
    return files


def build(target, linker, zig, reuse_radial=False):
    arch = target.split('-')[0]
    mac, win = 'apple' in target, 'windows' in target
    zig_target = arch + ('-macos' if mac else '-windows-gnu' if win else '-linux-gnu')
    folder = OUT / target
    folder.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        tmp = Path(temp)
        for src, name in zip(SOURCES, libraries(target)):
            obj, path = tmp / 'library.o', tmp / name
            rust = src.endswith('.rs')
            if not rust and reuse_radial:
                # Never link or execute the prior library in the build process.
                # Reuse only a local artifact verified against its source and target.
                meta = json.loads((folder/'manifest.json').read_bytes())
                prior = (folder/name).read_bytes()
                if (meta['target'] != target or meta['sources'][src] != sources()[src]
                        or meta['sha256'][name] != digest(prior)):
                    raise ValueError('Changed radial kernel. Rebuild both kernels.')
                check_target(target, prior)
                continue
            if rust:
                subprocess.run(['rustc', '--edition=2021', '-Copt-level=3', '-Cpanic=abort',
                                '--crate-type=cdylib', '--target', target, '--emit=obj', src, '-o', obj],
                               cwd=ROOT, check=True)
            else:
                flags = ['-DAETHER_PAIRED_ADJOINT=1'] if arch == 'aarch64' else []
                subprocess.run([zig, 'cc', '-target', zig_target, '-O3', '-g0', '-ffp-contract=off', *flags,
                                '-ffreestanding', '-fno-stack-protector', '-fPIC', '-c', src, '-o', obj],
                               cwd=ROOT, check=True)
            if win:
                args = ['link', '/dll', '/noentry', '/nodefaultlib', '/machine:x64',
                        '/noimplib', '/timestamp:0', '/out:'+str(path)]
                if rust:
                    args.extend('/export:'+x for x in EXPORTS)
            elif mac:
                args = ['darwin', '-dylib', '-arch', 'arm64' if arch=='aarch64' else 'x86_64',
                        '-platform_version', 'macos', '14.0', '14.0', '-install_name', '@loader_path/'+name,
                        '-adhoc_codesign', '-o', path]
            else:
                args = ['gnu', '-m', 'aarch64elf' if arch=='aarch64' else 'elf_x86_64', '-shared',
                        '--no-undefined', '-z', 'noexecstack', '-z', 'relro', '-z', 'now', '-o', path]
            subprocess.run([linker, '-flavor', *args, obj], check=True)
            check_target(target, path.read_bytes())
        meta = dict(target=target, sources=sources(),
                    sha256={name: digest((tmp/name).read_bytes() if (tmp/name).is_file() else prior) for name in libraries(target)})
        for name in libraries(target):
            if (tmp/name).is_file():
                (tmp/name).replace(folder/name)
        (folder/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n', encoding='utf8')
        print(target, meta['sha256'], flush=True)


if __name__ == '__main__':
    targets = [t for group in TARGETS.values() for t in group]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('targets',nargs='*',help='Rust triples. Default builds all desktop targets.')
    parser.add_argument('--reuse-radial',action='store_true',help='Verify and keep the matching local C kernel when rebuilding Rust only')
    parser.add_argument('--zig',default='zig')
    args = parser.parse_args()
    if not set(args.targets).issubset(targets):
        parser.error('Choose from '+', '.join(targets))
    root = Path(subprocess.check_output(['rustc','--print','sysroot'],encoding='utf8').strip())
    host = next(line.split()[1] for line in subprocess.check_output(['rustc','-vV'],encoding='utf8').splitlines()
                if line.startswith('host:'))
    linker = root / 'lib/rustlib' / host / 'bin' / ('rust-lld.exe' if sys.platform=='win32' else 'rust-lld')
    for target in args.targets or targets:
        build(target,linker,args.zig,args.reuse_radial)
