"""Build the optional kernels of bridge/fitted with rustc alone. No crates, downloads or elevation.

    python tools/build_fitted.py                     this computer
    python tools/build_fitted.py --target aarch64-pc-windows-msvc
"""
import argparse, os, platform, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--target", default="", help="Rust target triple")
    p.add_argument("--cpu", default="", help="rustc target-cpu, for example native")
    a = p.parse_args()
    windows = "windows" in a.target or not a.target and os.name == "nt"
    mac = "apple" in a.target or not a.target and platform.system() == "Darwin"
    x86 = "x86_64" in a.target or not a.target and platform.machine().lower() in ("x86_64", "amd64")
    name = "aether_fitted.dll" if windows else "libaether_fitted.dylib" if mac else "libaether_fitted.so"
    cpu = a.cpu or ("x86-64-v3" if x86 else "")      # AVX2 and FMA on x86-64. NEON is always present on ARM64
    out = ROOT/"bridge/fitted"/name
    subprocess.run(["rustc", "--edition", "2021", "rust/fitted/lib.rs", "--crate-type", "cdylib", "-C", "opt-level=3", "-C", "panic=abort",
                    *(["-C", "target-cpu="+cpu] if cpu else []), *(["--target", a.target] if a.target else []), "-o", str(out)], cwd=ROOT, check=True)
    print(out, out.stat().st_size)

if __name__ == "__main__":
    main()
