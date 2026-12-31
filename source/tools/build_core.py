"""Build aether-core with rustc alone. No crates, downloads or elevation.

    python tools/build_core.py            native library for this computer -> work/core
    python tools/build_core.py --wasm     WebAssembly payload -> src/aether-core.js (from src/aether-core.template.js)
"""
import argparse, base64, os, platform, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "rust/core/lib.rs"

def rustc(*extra):
    subprocess.run(["rustc", "--edition", "2021", SOURCE, "--crate-type", "cdylib", "-C", "opt-level=3", "-C", "panic=abort", *extra], cwd=ROOT, check=True)

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--wasm", action="store_true")
    p.add_argument("--target", help="Rust target triple, for example aarch64-pc-windows-msvc")
    p.add_argument("--x86-v3", action="store_true", help="Require a compatible x86-64-v3 CPU (AVX2, FMA). Default is portable.")
    a = p.parse_args()
    if a.wasm and (a.target or a.x86_v3):
        p.error("--wasm takes no native target options")
    out = ROOT/"work/core"; out.mkdir(parents=True, exist_ok=True)
    if a.wasm:
        w = out/"aether_core.wasm"
        rustc("-C", "target-feature=+simd128", "-C", "lto=fat", "-C", "codegen-units=1", "-C", "strip=symbols", "--target", "wasm32-unknown-unknown", "-o", str(w))
        text = (ROOT/"src/aether-core.template.js").read_text(encoding="utf8")
        if text.count("%%WASM%%") != 1:
            raise ValueError("Expected exactly one Wasm placeholder")
        (ROOT/"src/aether-core.js").write_text(text.replace("%%WASM%%", base64.b64encode(w.read_bytes()).decode()), encoding="utf8", newline="\n")
        print(w, w.stat().st_size)
        return
    target = a.target or ""
    system = "windows" if "windows" in target or not target and os.name == "nt" else "darwin" if "apple" in target or not target and platform.system() == "Darwin" else "linux"
    name = dict(windows="aether_core.dll", darwin="libaether_core.dylib", linux="libaether_core.so")[system]
    x86 = "x86_64" in target or not target and platform.machine().lower() in ("x86_64", "amd64")
    if a.x86_v3 and not x86:
        p.error("--x86-v3 requires an x86-64 target")
    rustc(*(["-C", "target-cpu=x86-64-v3"] if a.x86_v3 else []), *(["--target", target] if target else []), "-o", str(out/name))
    print(out/name)

if __name__ == "__main__":
    main()
