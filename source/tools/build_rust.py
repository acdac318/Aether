"""Build the no-dependency FP64 kernels. No downloads, package installation or elevation."""
import argparse
import base64
import json
import hashlib
from pathlib import Path
import re
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT/'rust/lib.rs'
ABI = ('aether_rust_density_v1', 'aether_rust_axial_v1', 'aether_fock_v1', 'aether_exchange_s8_v1',
           'aether_vwn_args_v1', 'aether_vwn_sum_v1', 'aether_lc_plane_v1',
           'aether_spin_pair_v1', 'aether_diis_fock_v1', 'aether_gamma_sp_v1')


def build(directory, target, wasm):
    directory.mkdir(parents=True, exist_ok=True)
    command = ['rustc', '--edition', '2021', SRC.relative_to(ROOT).as_posix(), '-C', 'opt-level=3',
               '-C', 'panic=abort', '--crate-type', 'cdylib', '--target', target]
    if wasm:
        path = directory/'aether.wasm'
        subprocess.run(command + ['-C', 'link-arg=--export=__heap_base', '-C',
                                   'strip=symbols', '-o', str(path)], cwd=ROOT, check=True)
        if str(ROOT).encode() in path.read_bytes() or ROOT.as_posix().encode() in path.read_bytes():
            raise ValueError('Local source path in Wasm')
        # Inline the payload for workers launched from a file URL, also offline.
        binding = ROOT/'src/rust-kernels.js'
        text = binding.read_text(encoding='utf8')
        payload = base64.b64encode(path.read_bytes()).decode('ascii')
        new, hits = re.subn(r"atob\('[A-Za-z0-9+/=]+'\)", "atob('"+payload+"')", text)
        if hits != 1:
            raise ValueError("Missing WebAssembly payload in binding")
        binding.write_text(new, encoding='utf8', newline='\n')
    elif target.endswith('windows-msvc'):
        path = directory/'aether.dll'
        root = Path(subprocess.check_output(['rustc', '--print', 'sysroot'], encoding='utf8').strip())
        linker = root/'lib/rustlib'/host/'bin/rust-lld.exe'
        machine = {'x86_64':'x64','aarch64':'arm64'}[target.split('-')[0]]
        with tempfile.TemporaryDirectory(dir=directory) as d:
            obj = Path(d)/'kernels.obj'
            subprocess.run(command + ['--emit=obj', '-o', str(obj)], cwd=ROOT, check=True)
            subprocess.run([str(linker), '-flavor','link','/dll','/noentry','/nodefaultlib',
                            '/machine:'+machine,'/noimplib','/out:'+str(path),
                            *('/export:'+name for name in ABI),str(obj)], check=True)
    else:
        path = directory/('libaether.dylib' if 'apple' in target else 'libaether.so')
        subprocess.run(command + ['-o',str(path)], cwd=ROOT, check=True)
    print(json.dumps(dict(target=target,path=str(path),
                          sha256=hashlib.sha256(path.read_bytes()).hexdigest())))


if __name__ == '__main__':
    host = next(line.split()[1] for line in subprocess.check_output(
        ['rustc','-vV'], encoding='utf8').splitlines() if line.startswith('host:'))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--target',default=host,help='Native target matching the Python process')
    parser.add_argument('--out',type=Path,default=ROOT/'work/rust')
    parser.add_argument('--wasm',action='store_true',help='Regenerate the embedded browser module only')
    args = parser.parse_args()
    build(args.out.resolve(),'wasm32-unknown-unknown' if args.wasm else args.target,args.wasm)
