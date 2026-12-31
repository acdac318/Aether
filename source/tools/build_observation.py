"""Build the optional observation kernels locally for the running Python.

Linux/macOS: python tools/build_observation.py [--cc cc]
Windows x64: python tools/build_observation.py --zig path/to/zig.exe
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import tempfile

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here if (here / "observation_native.py").is_file() else here.parent / "bridge"))
from observation_native import BINARY, BUILD, ROOT, SOURCES, digest


FLAGS = ("-O3", "-ffp-contract=off", "-fno-strict-aliasing")


def windows_build(tmp, zig):
    """Use Zig's Clang and LLD directly, with only system DLL imports."""
    include = zig.parent / "lib"
    objects = []
    for src in SOURCES:
        obj = Path(src).with_suffix(".obj")
        subprocess.run([zig, "clang", "-target", "x86_64-pc-windows-gnu",
                        "-isystem", include / "include",
                        "-isystem", include / "libc/include/any-windows-any",
                        *FLAGS, "-fno-stack-protector", "-c", ROOT / src, "-o", obj],
                       cwd=tmp, check=True)
        objects.append(obj)

    imports = {"kernel32": ("__chkstk",),
               "ucrtbase": ("sin", "cos", "sqrt", "atan2", "memcpy", "memset")}
    for dll, symbols in imports.items():
        text = f"LIBRARY {dll}.dll\nEXPORTS\n" + "\n".join(symbols) + "\n"
        (tmp / f"{dll}.def").write_text(text, encoding="ascii")
        subprocess.run([zig, "lld-link", "/lib", "/machine:x64",
                        f"/def:{dll}.def", f"/out:{dll}.lib"], cwd=tmp, check=True)
    subprocess.run([zig, "lld-link", "/dll", "/nodefaultlib", "/noentry", "/machine:x64",
                    "/alternatename:___chkstk_ms=__chkstk", "/timestamp:0", "/noimplib",
                    f"/out:{BINARY}", *objects, *(f"{dll}.lib" for dll in imports)],
                   cwd=tmp, check=True)


def build(out, cc, zig):
    out.mkdir(parents=True, exist_ok=True)
    record = {src: digest(ROOT / src) for src in SOURCES}
    with tempfile.TemporaryDirectory(dir=out) as staging:
        tmp = Path(staging)
        binary = tmp / BINARY
        if os.name == "nt":
            windows_build(tmp, zig)
        else:
            shared = "-dynamiclib" if sys.platform == "darwin" else "-shared"
            subprocess.run([cc, shared, "-fPIC", *FLAGS, *(ROOT / src for src in SOURCES),
                            "-o", binary, "-lm"], check=True)

        # A separate process releases the DLL before installation on Windows.
        subprocess.run([sys.executable, "-B", "-c",
                        "import ctypes, sys; lib = ctypes.CDLL(sys.argv[1]); "
                        "lib.aether_esipt_v1; lib.aether_esipt_wide_v1; "
                        "lib.aether_open_steps_v1; lib.aether_open_wide_v1",
                        binary], check=True)
        if any(record[src] != digest(ROOT / src) for src in SOURCES):
            raise RuntimeError("Kernel sources changed during compilation. Rebuild.")
        record[BINARY] = digest(binary)
        meta = tmp / "build.json"
        meta.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        binary.replace(out / BINARY)
        meta.replace(out / "build.json")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=BUILD, help="Output directory (default: loader build directory)")
    parser.add_argument("--cc", default=os.environ.get("CC", "cc"), help="C compiler executable for Linux/macOS")
    parser.add_argument("--zig", default="zig", help="Zig executable for Windows x64")
    args = parser.parse_args()
    zig = None
    if os.name == "nt":
        if sysconfig.get_platform() != "win-amd64":
            parser.error("Windows builds require x64 Python.")
        executable = shutil.which(args.zig)
        if not executable:
            parser.error("Specify a local Zig executable with --zig.")
        zig = Path(executable).resolve()
    build(args.out.resolve(), args.cc, zig)
