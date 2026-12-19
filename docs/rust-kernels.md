# FP64 Rust kernels

Aether ships its molecular SCF code as a WebAssembly module inside the calculation worker. The same worker runs on the web and in the offline desktop workspace. The embedded module needs no download or local Rust installation.

The RHF, UHF and local exchange paths use the module for Fock construction from 12 basis functions upwards, including the SCF reference for MP2 and the electronic update in molecular NEO-HF. Smaller jobs and hosts without WebAssembly use JavaScript. The integral table is populated directly in the module's memory. A calculation using the module reports `diagnostics.fockBackend = "rust-wasm-fp64"`. The native and WebAssembly entry points use the same Rust source in `rust/lib.rs`.

## Native periodic NEO

Use an installation of Python with NumPy, SciPy and PySCF. In a source checkout, work from the directory containing `bridge`, `tools` and `rust`. This is `source` in the public repository. The desktop Research kit contains the same directories. Build the Rust library with a Rust compiler matching the Python process. No third-party Rust crates are used.

```sh
python tools/build_rust.py
cc -O3 -ffp-contract=off -fPIC -shared bridge/gamma_radial.c -o work/rust/gamma_radial.so
export AETHER_RADIAL_LIBRARY="$PWD/work/rust/gamma_radial.so"
export AETHER_RUST_LIBRARY="$PWD/work/rust/libaether.so"
export AETHER_RUST_THREADS=4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
python tests/rust_periodic.py lih lih-rust.json
```

Use `libaether.dylib` on macOS and `aether.dll` on Windows. For x64 Python on ARM Windows, install the x64 Rust target and build with `python tools/build_rust.py --target x86_64-pc-windows-msvc`. Use an x64 build of the existing radial kernel as well. For example, in a Visual Studio x64 developer prompt use `cl /O2 /fp:strict /LD bridge\gamma_radial.c /Fe:work\rust\gamma_radial.dll`. Set the corresponding absolute library paths in the environment of the process launching Aether. Only load libraries from a trusted build. Remove `AETHER_RUST_LIBRARY` to select the previous implementation. The native path is opt-in.

The streamed Γ-point solver evaluates separate grid tiles concurrently. Within a tile, Rust contracts the full signed potential and the adjoint density. The host calls the existing BLAS products with unchanged shapes. Screened trials keep the established C panel kernels and use the same tile scheduler. Their first plane runs serially for the original numerical checks. Potentials accumulate in grid order, even when later tiles finish earlier. The requested electronic basis, nuclear exponents, mesh, screening policy and stopping criteria are unchanged. Each worker uses a private packed triangle and scratch space. Plan for one thread per BLAS call and choose the worker count per MPI rank to fit the allocation. Check `acceleration.rustTileCalls` and `acceleration.rustWorkers` to confirm activation. A zero call count means this calculation took another route.

## Reproduction

With the same radial library and CPU settings, run the control without `AETHER_RUST_LIBRARY` and the comparison with it. Choose fresh output names. Use `ice` in place of `lih` for 192 atoms, 128 quantum sites, 384 electronic basis functions and a 247³ grid. The ice input requests 6550 MiB, one rank and separate grid reductions. Allow spare physical RAM for the OS and runtime.

```sh
env -u AETHER_RUST_LIBRARY python tests/rust_periodic.py lih control.json
python tests/rust_periodic.py lih repeat.json --compare control.json
```

The comparison checks the complete clamped, H and D records including the traces, plus the gap shift. Identical results on one system do not guarantee identical low bits across different BLAS builds. SCF convergence alone does not establish convergence with respect to the physical model. Periodic NEO still requires the native Python stack. The standalone browser does not run the full crystal calculation.

To rebuild the embedded worker module, install the `wasm32-unknown-unknown` Rust target and run `python tools/build_rust.py --wasm`. This regenerates the inline payload in `src/rust-kernels.js`. In the application tree, run `node build.mjs` to include it in both HTML bundles.
