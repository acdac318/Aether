//! Small, real, closed-shell CI workspaces. No allocator, external packages, BLAS or
//! relaxed floating-point flags. The binding reserves aligned scratch arrays.
#![no_std]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo) -> ! { core::arch::wasm32::unreachable() }

#[inline(always)]
fn phase(x:usize, bit:usize)->f64 {
    if (x & (bit-1)).count_ones() & 1 == 0 {1.0} else {-1.0}
}

// Build the Slater determinant Hamiltonian. Spatial ERIs use chemists' order.
// Scratch layout: h, g, determinant masks, inverse indices, H, all f64.
#[no_mangle]
pub unsafe extern "C" fn ci_matrix(m:usize,d:usize,constant:f64,p:*mut f64) {
    if !(2..=6).contains(&m) || d>400 {return}
    let h=p;
    let g=h.add(m*m);
    let words=g.add(m*m*m*m);
    let index=words.add(d);
    let out=index.add(1<<(2*m));
    for i in 0..d*d {*out.add(i)=0.0;}
    for col in 0..d {
        let w=*words.add(col) as usize;
        *out.add(col*d+col)=constant;
        let mut occupied=w;
        while occupied!=0 {
            let q=occupied.trailing_zeros() as usize;
            occupied &= occupied-1;
            let bit=1<<q;
            let w1=w^bit;
            let s1=phase(w,bit);
            let sigma=if q<m {0} else {m};
            let mut u=w1;
            for k in 0..m {
                let b=1<<(k+sigma);
                if w1&b!=0 {continue}
                let row=*index.add(w1|b) as usize;
                *out.add(row*d+col)+=s1*phase(w1,b) * *h.add(k*m+q%m);
            }
            while u!=0 {
                let a=u.trailing_zeros() as usize;
                u &= u-1;
                let b=1<<a;
                let w2=w1^b;
                let tau=if a<m {0} else {m};
                let s2=s1*phase(w1,b);
                for k in 0..m {
                    let bk=1<<(k+tau);
                    if w2&bk!=0 {continue}
                    let w3=w2|bk;
                    let s3=0.5*s2*phase(w2,bk);
                    for l in 0..m {
                        let bl=1<<(l+sigma);
                        if w3&bl!=0 {continue}
                        let row=*index.add(w3|bl) as usize;
                        *out.add(row*d+col)+=s3*phase(w3,bl) * *g.add(((l*m+q%m)*m+k)*m+a%m);
                    }
                }
            }
        }
    }
}

// Input: a symmetric dense projected matrix followed by 2 n-vectors.
// Tridiagonalize with orthogonal reflectors, then bound the lowest root.
// Updating both triangles would duplicate half the rank-two updates.
#[no_mangle]
pub unsafe extern "C" fn ci_lowest(n:usize,a:*mut f64)->f64 {
    if n==0 || n>400 {return f64::NAN}
    let v=a.add(n*n);
    let w=v.add(n);
    for k in 0..n.saturating_sub(2) {
        let mut norm=0.0;
        for i in k+1..n {
            let t=*a.add(i*n+k);
            *v.add(i)=t;
            norm+=t*t;
        }
        if norm<1e-30 {continue}
        let b=if *v.add(k+1)>=0.0 {-sqrt(norm)} else {sqrt(norm)};
        let scale=1.0/sqrt(2.0*(norm-b * *v.add(k+1)));
        *v.add(k+1)-=b;
        for i in k+1..n {
            *v.add(i)*=scale;
            *w.add(i)=0.0;
        }
        let mut alpha=0.0;
        for i in k+1..n {
            let row=a.add(i*n);
            let vi=*v.add(i);
            let mut t=*w.add(i);
            for j in k+1..i {
                let x=*row.add(j);
                t+=x * *v.add(j);
                *w.add(j)+=x*vi;
            }
            *w.add(i)=t+*row.add(i)*vi;
        }
        for i in k+1..n {
            *w.add(i)*=2.0;
            alpha+=*v.add(i) * *w.add(i);
        }
        for i in k+1..n {*w.add(i)-=alpha * *v.add(i);}
        for i in k+1..n {
            let row=a.add(i*n);
            let vi=*v.add(i);
            let wi=*w.add(i);
            for j in k+1..=i {*row.add(j)-=vi * *w.add(j)+wi * *v.add(j);}
        }
        *a.add((k+1)*n+k)=b;
    }
    let (mut lo,mut hi)=(f64::INFINITY,f64::INFINITY);
    for i in 0..n {
        let diag=*a.add(i*n+i);
        let l=if i>0 {(*a.add(i*n+i-1)).abs()} else {0.0};
        let r=if i+1<n {(*a.add((i+1)*n+i)).abs()} else {0.0};
        lo=lo.min(diag-l-r); hi=hi.min(diag);
        *v.add(i)=diag;
        *w.add(i)=l*l;
    }
    for _ in 0..80 {
        if hi-lo<=1e-13 {break}
        let x=(lo+hi)*0.5;
        let mut pivot=*v-x;
        for i in 1..n {
            if pivot<=0.0 {break}
            pivot=*v.add(i)-x-*w.add(i)/pivot;
        }
        if pivot<=0.0 {hi=x} else {lo=x}
    }
    hi
}

// sqrt is a correctly rounded operation supplied by the host binding.
#[link(wasm_import_module="env")]
extern "C" {fn sqrt(x:f64)->f64;}

// Sparse C holds an orthonormal spin basis in compressed-column order.
// Contract C^T H C without materializing either H C or a full spin penalty.
// The binding validates all dimensions and determinant indices.
#[no_mangle]
pub unsafe extern "C" fn ci_project(d:usize,n:usize,p:*mut f64) {
    if n>d || d>400 || n==0 {return}
    let offsets=p.add(d*d);
    let entries=offsets.add(n+1);
    let out=entries.add(2*(*offsets.add(n) as usize));
    for i in 0..n {
        for j in 0..=i {
            let mut z=0.0;
            for k in *offsets.add(i) as usize..*offsets.add(i+1) as usize {
                let row=p.add((*entries.add(2*k) as usize)*d);
                let mut t=0.0;
                for l in *offsets.add(j) as usize..*offsets.add(j+1) as usize {
                    t+=*row.add(*entries.add(2*l) as usize) * *entries.add(2*l+1);
                }
                z+=t * *entries.add(2*k+1);
            }
            *out.add(i*n+j)=z;
            *out.add(j*n+i)=z;
        }
    }
}
