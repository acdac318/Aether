//! Kernels of the fitted core. No crates.
//!   three     (mn|Q) for rows of shell pairs, first and second nuclear derivatives contracted with a density
//!   values    AO values and derivatives through third order on a batch of points
//!   cells     Becke weights and their nuclear derivatives
//!   grid      densities, potentials and forces on a whole grid
//! Fitting functions arrive uncontracted and grouped by l, so a SIMD lane is a fitting shell.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::missing_safety_doc)]
use std::sync::atomic::{AtomicUsize, Ordering};
include!("simd.rs");
include!("rtuv.rs");
include!("three.rs");
include!("values.rs");
include!("cells.rs");
include!("grid.rs");
