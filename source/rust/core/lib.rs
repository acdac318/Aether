//! aether-core: one FP64 numerical core for WebAssembly and native builds. No external crates.
//!
//! integrals   shells, quartets, general, one     any s to f shells, any number of particle species
//! verbs       fields (J, K), transform (MO integrals), grid (DFT), grad1 / grad2 (derivatives of any density)
//! solvers     dense (eigh, CG, Davidson), solve (self-consistency, orbital response)
//! methods     mean, mp2, cis, neo: thin files that only combine the verbs above
include!("simd.rs");
include!("rtuv.rs");
include!("shells.rs");
include!("general.rs");
include!("quartets.rs");
include!("one.rs");
include!("dense.rs");
include!("fields.rs");
include!("chol.rs");
include!("transform.rs");
include!("grid.rs");
include!("solve.rs");
include!("methods/mean.rs");
include!("methods/mp2.rs");
include!("methods/cis.rs");
include!("methods/neo.rs");
include!("abi.rs");
