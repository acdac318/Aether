// Fixed-width FP64 lanes. WebAssembly uses SIMD128, native builds let LLVM map [f64; N].
#[cfg(target_arch = "wasm32")]
mod lanes {
    use core::arch::wasm32::*;
    pub const N: usize = 2;
    #[derive(Clone, Copy)]
    pub struct V(v128);
    impl V {
        #[inline(always)] pub fn splat(x: f64) -> V { V(f64x2_splat(x)) }
        #[inline(always)] pub fn zero() -> V { V(f64x2_splat(0.0)) }
        #[inline(always)] pub unsafe fn load(p: *const f64) -> V { V(v128_load(p as *const v128)) }
        #[inline(always)] pub unsafe fn store(self, p: *mut f64) { v128_store(p as *mut v128, self.0) }
        #[inline(always)] pub fn new(a: [f64; N]) -> V { V(f64x2(a[0], a[1])) }
        #[inline(always)] pub unsafe fn gather(r: &[*const f64; N], k: usize) -> V {
            V(v128_load64_lane::<1>(v128_load64_zero(r[0].add(k) as *const u64), r[1].add(k) as *const u64))
        }
        #[inline(always)] pub fn arr(self) -> [f64; N] { [f64x2_extract_lane::<0>(self.0), f64x2_extract_lane::<1>(self.0)] }
        #[inline(always)] pub fn sum(self) -> f64 { f64x2_extract_lane::<0>(self.0) + f64x2_extract_lane::<1>(self.0) }
        #[inline(always)] pub fn sqrt(self) -> V { V(f64x2_sqrt(self.0)) }
        #[inline(always)] pub fn scale(self, x: f64) -> V { V(f64x2_mul(self.0, f64x2_splat(x))) }
        #[inline(always)] pub fn fma(self, a: V, b: V) -> V { V(f64x2_add(self.0, f64x2_mul(a.0, b.0))) }
        #[inline(always)] pub fn round(self) -> V { V(f64x2_nearest(self.0)) }
        #[inline(always)] pub fn pow2(self) -> V { V(i64x2_shl(i64x2_add(f64x2_add(self.0, f64x2_splat(6755399441055744.0)), i64x2_splat(1023)), 52)) }
        #[inline(always)] pub fn max(self, x: f64) -> V { V(f64x2_pmax(f64x2_splat(x), self.0)) }
    }
    impl core::ops::Add for V { type Output = V; #[inline(always)] fn add(self, o: V) -> V { V(f64x2_add(self.0, o.0)) } }
    impl core::ops::Sub for V { type Output = V; #[inline(always)] fn sub(self, o: V) -> V { V(f64x2_sub(self.0, o.0)) } }
    impl core::ops::Mul for V { type Output = V; #[inline(always)] fn mul(self, o: V) -> V { V(f64x2_mul(self.0, o.0)) } }
    impl core::ops::Div for V { type Output = V; #[inline(always)] fn div(self, o: V) -> V { V(f64x2_div(self.0, o.0)) } }
    impl core::ops::AddAssign for V { #[inline(always)] fn add_assign(&mut self, o: V) { self.0 = f64x2_add(self.0, o.0) } }
}
#[cfg(all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"))]
mod lanes {
    use core::arch::x86_64::*;
    pub const N: usize = 4;
    #[derive(Clone, Copy)]
    pub struct V(__m256d);
    #[allow(unused_unsafe)]
    impl V {
        #[inline(always)] pub fn splat(x: f64) -> V { unsafe { V(_mm256_set1_pd(x)) } }
        #[inline(always)] pub fn zero() -> V { unsafe { V(_mm256_setzero_pd()) } }
        #[inline(always)] pub unsafe fn load(p: *const f64) -> V { V(_mm256_loadu_pd(p)) }
        #[inline(always)] pub unsafe fn store(self, p: *mut f64) { _mm256_storeu_pd(p, self.0) }
        #[inline(always)] pub fn new(a: [f64; N]) -> V { unsafe { V(_mm256_loadu_pd(a.as_ptr())) } }
        #[inline(always)] pub unsafe fn gather(r: &[*const f64; N], k: usize) -> V {
            let lo = _mm_loadh_pd(_mm_load_sd(r[0].add(k)), r[1].add(k));
            let hi = _mm_loadh_pd(_mm_load_sd(r[2].add(k)), r[3].add(k));
            V(_mm256_insertf128_pd::<1>(_mm256_castpd128_pd256(lo), hi))
        }
        #[inline(always)] pub fn arr(self) -> [f64; N] { let mut a = [0.0; N]; unsafe { _mm256_storeu_pd(a.as_mut_ptr(), self.0) }; a }
        #[inline(always)] pub fn sum(self) -> f64 { unsafe { let s = _mm_add_pd(_mm256_castpd256_pd128(self.0), _mm256_extractf128_pd::<1>(self.0)); _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s))) } }
        #[inline(always)] pub fn sqrt(self) -> V { unsafe { V(_mm256_sqrt_pd(self.0)) } }
        #[inline(always)] pub fn scale(self, x: f64) -> V { self * V::splat(x) }
        #[inline(always)] pub fn fma(self, a: V, b: V) -> V { unsafe { V(_mm256_fmadd_pd(a.0, b.0, self.0)) } }
        #[inline(always)] pub fn round(self) -> V { unsafe { V(_mm256_round_pd::<{ _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC }>(self.0)) } }
        #[inline(always)] pub fn pow2(self) -> V { unsafe { V(_mm256_castsi256_pd(_mm256_slli_epi64::<52>(_mm256_add_epi64(_mm256_castpd_si256(_mm256_add_pd(self.0, _mm256_set1_pd(6755399441055744.0))), _mm256_set1_epi64x(1023))))) } }
        #[inline(always)] pub fn max(self, x: f64) -> V { unsafe { V(_mm256_max_pd(self.0, _mm256_set1_pd(x))) } }
    }
    macro_rules! op { ($t:ident, $f:ident, $o:ident) => { impl core::ops::$t for V { type Output = V; #[allow(unused_unsafe)] #[inline(always)] fn $f(self, o: V) -> V { unsafe { V($o(self.0, o.0)) } } } } }
    op!(Add, add, _mm256_add_pd); op!(Sub, sub, _mm256_sub_pd); op!(Mul, mul, _mm256_mul_pd); op!(Div, div, _mm256_div_pd);
    impl core::ops::AddAssign for V { #[inline(always)] fn add_assign(&mut self, o: V) { *self = *self + o } }
}
#[cfg(target_arch = "aarch64")]
mod lanes {
    use core::arch::aarch64::*;
    pub const N: usize = 2;
    #[derive(Clone, Copy)]
    pub struct V(float64x2_t);
    #[allow(unused_unsafe)]
    impl V {
        #[inline(always)] pub fn splat(x: f64) -> V { unsafe { V(vdupq_n_f64(x)) } }
        #[inline(always)] pub fn zero() -> V { V::splat(0.0) }
        #[inline(always)] pub unsafe fn load(p: *const f64) -> V { V(vld1q_f64(p)) }
        #[inline(always)] pub unsafe fn store(self, p: *mut f64) { vst1q_f64(p, self.0) }
        #[inline(always)] pub fn new(a: [f64; N]) -> V { unsafe { V(vld1q_f64(a.as_ptr())) } }
        #[inline(always)] pub unsafe fn gather(r: &[*const f64; N], k: usize) -> V { V(vld1q_lane_f64::<1>(r[1].add(k), vld1q_dup_f64(r[0].add(k)))) }
        #[inline(always)] pub fn arr(self) -> [f64; N] { let mut a = [0.0; N]; unsafe { vst1q_f64(a.as_mut_ptr(), self.0) }; a }
        #[inline(always)] pub fn sum(self) -> f64 { unsafe { vaddvq_f64(self.0) } }
        #[inline(always)] pub fn sqrt(self) -> V { unsafe { V(vsqrtq_f64(self.0)) } }
        #[inline(always)] pub fn scale(self, x: f64) -> V { self * V::splat(x) }
        #[inline(always)] pub fn fma(self, a: V, b: V) -> V { unsafe { V(vfmaq_f64(self.0, a.0, b.0)) } }
        #[inline(always)] pub fn round(self) -> V { unsafe { V(vrndnq_f64(self.0)) } }
        #[inline(always)] pub fn pow2(self) -> V { unsafe { V(vreinterpretq_f64_s64(vshlq_n_s64::<52>(vaddq_s64(vcvtq_s64_f64(self.0), vdupq_n_s64(1023))))) } }
        #[inline(always)] pub fn max(self, x: f64) -> V { unsafe { V(vmaxq_f64(self.0, vdupq_n_f64(x))) } }
    }
    macro_rules! op { ($t:ident, $f:ident, $o:ident) => { impl core::ops::$t for V { type Output = V; #[allow(unused_unsafe)] #[inline(always)] fn $f(self, o: V) -> V { unsafe { V($o(self.0, o.0)) } } } } }
    op!(Add, add, vaddq_f64); op!(Sub, sub, vsubq_f64); op!(Mul, mul, vmulq_f64); op!(Div, div, vdivq_f64);
    impl core::ops::AddAssign for V { #[inline(always)] fn add_assign(&mut self, o: V) { *self = *self + o } }
}
#[cfg(not(any(target_arch = "wasm32", all(target_arch = "x86_64", target_feature = "avx2", target_feature = "fma"), target_arch = "aarch64")))]
mod lanes {
    pub const N: usize = 4;
    #[derive(Clone, Copy)]
    #[repr(align(32))]
    pub struct V([f64; N]);
    impl V {
        #[inline(always)] pub fn splat(x: f64) -> V { V([x; N]) }
        #[inline(always)] pub fn zero() -> V { V([0.0; N]) }
        #[inline(always)] pub unsafe fn load(p: *const f64) -> V { V(*(p as *const [f64; N])) }
        #[inline(always)] pub unsafe fn store(self, p: *mut f64) { *(p as *mut [f64; N]) = self.0 }
        #[inline(always)] pub fn new(a: [f64; N]) -> V { V(a) }
        #[inline(always)] pub unsafe fn gather(r: &[*const f64; N], k: usize) -> V { let mut a = [0.0; N]; for l in 0..N { a[l] = *r[l].add(k); } V(a) }
        #[inline(always)] pub fn arr(self) -> [f64; N] { self.0 }
        #[inline(always)] pub fn sum(self) -> f64 { let mut s = 0.0; for l in 0..N { s += self.0[l]; } s }
        #[inline(always)] pub fn sqrt(self) -> V { let mut a = self.0; for l in 0..N { a[l] = a[l].sqrt(); } V(a) }
        #[inline(always)] pub fn scale(self, x: f64) -> V { self * V::splat(x) }
        #[inline(always)] pub fn fma(self, a: V, b: V) -> V {
            if cfg!(any(target_feature = "fma", target_arch = "aarch64")) { let mut r = self.0; for l in 0..N { r[l] = a.0[l].mul_add(b.0[l], r[l]); } V(r) } else { self + a * b }
        }
        #[inline(always)] pub fn round(self) -> V { let mut a = self.0; for l in 0..N { a[l] = a[l].round_ties_even(); } V(a) }
        #[inline(always)] pub fn pow2(self) -> V { let mut a = self.0; for l in 0..N { a[l] = f64::from_bits((a[l] + 6755399441055744.0).to_bits().wrapping_add(1023) << 52); } V(a) }
        #[inline(always)] pub fn max(self, x: f64) -> V { let mut a = self.0; for l in 0..N { a[l] = if a[l] > x { a[l] } else { x }; } V(a) }
    }
    macro_rules! op { ($t:ident, $f:ident, $o:tt) => { impl core::ops::$t for V { type Output = V;
        #[inline(always)] fn $f(self, o: V) -> V { let mut a = self.0; for l in 0..N { a[l] = a[l] $o o.0[l]; } V(a) } } } }
    op!(Add, add, +); op!(Sub, sub, -); op!(Mul, mul, *); op!(Div, div, /);
    impl core::ops::AddAssign for V { #[inline(always)] fn add_assign(&mut self, o: V) { *self = *self + o } }
}
use lanes::{N, V};

// exp(x) for x <= 0 to about one unit in the last place
#[inline(always)]
fn vexp(x: V) -> V {
    let x = x.max(-700.0);
    let k = x.scale(core::f64::consts::LOG2_E).round();
    let r = (x - k.scale(6.93147180369123816490e-01)) - k.scale(1.90821492927058770002e-10);
    let c = [1.0 / 479001600.0, 1.0 / 39916800.0, 1.0 / 3628800.0, 1.0 / 362880.0, 1.0 / 40320.0, 1.0 / 5040.0, 1.0 / 720.0, 1.0 / 120.0, 1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0, 1.0];
    let mut p = V::splat(c[0]);
    for a in &c[1..] { p = V::splat(*a).fma(p, r); }
    p * k.pow2()
}
