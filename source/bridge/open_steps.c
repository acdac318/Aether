/* Small driven density matrices. All matrices are contiguous row-major
 * complex128. Python supplies the pulse quadrature, exact event splits,
 * dissipator exponentials and instrument roots. No state is projected. */
#include <math.h>
#include <stdint.h>
#include <string.h>

typedef struct { double r, i; } Z;

static inline Z add(Z a, Z b) { return (Z){a.r+b.r, a.i+b.i}; }
static inline Z sub(Z a, Z b) { return (Z){a.r-b.r, a.i-b.i}; }
static inline Z scale(Z a, double t) { return (Z){a.r*t, a.i*t}; }
static inline Z mul(Z a, Z b) { return (Z){a.r*b.r-a.i*b.i, a.r*b.i+a.i*b.r}; }
static inline Z adj(Z a) { return (Z){a.r,-a.i}; }
static inline double norm2(Z a) { return a.r*a.r+a.i*a.i; }

static inline void product(int n, const Z *a, const Z *b, Z *out, int adjoint) {
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
        Z x = {0,0};
        for (int k=0; k<n; ++k)
            x = add(x, mul(a[i*n+k], adjoint ? adj(b[j*n+k]) : b[k*n+j]));
        out[i*n+j] = x;
    }
}

/* Return D=exp(-i H)-I without subtracting nearly equal numbers. Remove
 * scalar phases before exponentiation; they cancel in U rho U*. */
static inline int rotation(int n, Z *h, Z *d) {
    if (n==2) {
        double a = .5*(h[0].r-h[3].r);
        double angle = sqrt(a*a+norm2(h[1]));
        double s = angle==0 ? 1 : sin(angle)/angle;
        double t = sin(.5*angle);
        d[0] = (Z){-2*t*t,-a*s};
        d[3] = adj(d[0]);
        d[1] = (Z){h[1].i*s,-h[1].r*s};
        d[2] = (Z){-d[1].r,d[1].i};
        return 0;
    }

    /* For traceless Hermitian 3x3, H^3=p H+q I, p=tr(H^2)/2,
     * q=det(H). Reduce the Taylor recurrence to three complex scalars,
     * without dividing by energy gaps, including at level crossings. */
    double mean = (h[0].r+h[4].r+h[8].r)/3;
    h[0].r -= mean;
    h[4].r -= mean;
    h[8].r = -(h[0].r+h[4].r);
    double size2 = 0;
    for (int k=0; k<9; ++k) size2 += norm2(h[k]);
    /* Use the NumPy eigensolver for exceptionally large phase advances. */
    if (!(size2 <= 1024)) return 3;
    int squarings = 0;
    while (size2 > .25) { size2 *= .25; ++squarings; }
    if (squarings)
        for (int k=0; k<9; ++k) h[k] = scale(h[k],1./(1<<squarings));
    double p = .5*size2;
    double q = h[0].r*(h[4].r*h[8].r-norm2(h[5]))
             - h[4].r*norm2(h[2]) - h[8].r*norm2(h[1])
             + 2*mul(mul(h[1],h[5]),h[6]).r;
    Z c0 = {0,0}, c1 = {0,0}, c2 = {0,0};
    /* ||H||_2 <= ||H||_F <= .5. The neglected tail is < 3e-20.
     * Shorten only where the same bound holds at the smaller norm. */
    int order = size2 <= .0009765625 ? 9 : 16;
    for (int j=order; j>0; --j) {
        double r = 1./j;
        Z a = add(c0,scale(c2,p));
        c0 = (Z){c2.i*q*r,-c2.r*q*r};
        c2 = (Z){c1.i*r,-c1.r*r};
        c1 = (Z){a.i*r,-(1+a.r)*r};
    }
    Z square[9];
    product(3,h,h,square,0);
    for (int k=0; k<9; ++k) d[k] = add(mul(h[k],c1),mul(square[k],c2));
    for (int k=0; k<9; k+=4) d[k] = add(d[k],c0);
    while (squarings--) {
        product(3,d,d,square,0);
        for (int k=0; k<9; ++k) d[k] = add(scale(d[k],2),square[k]);
    }
    return 0;
}

/* Larger bases use Hermitian LAPACK diagnostics supplied by the caller
 * in bounded batches. The dissipator is stored by rows, omitting only
 * coefficients which are exactly zero in the computed exponential. */
#define MAX_MATRIX 144
typedef int (*CheckBatch)(int);
typedef struct {
    int real_hamiltonian, capacity, pending;
    Z *history;
    CheckBatch check;
    const int64_t *row, *col;
} Wide;

/* Evaluate exp(-iA)-I for a real symmetric A. All powers of A commute,
 * so intermediate products are symmetric. Work in even powers, then
 * multiply the polynomial for sinc(A) by A just once. */
static inline void symmetric_product(int n, const double *a, const double *b, double *out) {
    for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
        double s=0;
        for (int k=0; k<n; ++k) s += a[i*n+k]*b[j*n+k];
        out[i*n+j] = out[j*n+i] = s;
    }
}

static void real_series(int n, const Z *h, int order, Z *d) {
    double a[MAX_MATRIX], square[MAX_MATRIX], power[MAX_MATRIX], next[MAX_MATRIX];
    double sinc[MAX_MATRIX];
    const int m=n*n;
    for (int k=0; k<m; ++k) a[k] = h[k].r;
    symmetric_product(n,a,a,square);
    for (int k=0; k<m; ++k) {
        power[k] = square[k];
        d[k].r = -.5*square[k];
        sinc[k] = -square[k]/6;
    }
    double coeff=-.5;
    for (int j=4; j<=order; j+=2) {
        symmetric_product(n,square,power,next);
        coeff /= -(j-1)*j;
        double odd = coeff/(j+1);
        for (int k=0; k<m; ++k) {
            power[k] = next[k];
            d[k].r += coeff*next[k];
            sinc[k] += odd*next[k];
        }
    }
    for (int i=0; i<m; i+=n+1) sinc[i] += 1;
    symmetric_product(n,a,sinc,next);
    for (int k=0; k<m; ++k) d[k].i = -next[k];
}

static void complex_series(int n, const Z *h, Z *d) {
    /* Group the degree-16 Taylor polynomial in powers of X^4. This
     * requires six matrix multiplies, independent of eigenvalue gaps. */
    Z x[MAX_MATRIX], x2[MAX_MATRIX], x3[MAX_MATRIX], x4[MAX_MATRIX], tmp[MAX_MATRIX];
    const int m=n*n;
    double c[17]={1};
    for (int j=1; j<=16; ++j) c[j] = c[j-1]/j;
    c[0] = 0;
    for (int k=0; k<m; ++k) x[k] = (Z){h[k].i,-h[k].r};
    product(n,x,x,x2,0);
    product(n,x2,x,x3,0);
    product(n,x2,x2,x4,0);
    for (int k=0; k<m; ++k) tmp[k] = scale(x4[k],c[16]);
    for (int j=12; j>=0; j-=4) {
        for (int k=0; k<m; ++k) {
            Z tail = add(scale(x2[k],c[j+2]),scale(x3[k],c[j+3]));
            d[k] = add(scale(x[k],c[j+1]),add(tmp[k],tail));
        }
        for (int k=0; k<m; k+=n+1) d[k].r += c[j];
        if (j) product(n,x4,d,tmp,0);
    }
}

static int wide_rotation(int n, Z *h, Z *d, int real_hamiltonian) {
    int m=n*n, squarings=0;
    double mean=0, size2=0;
    for (int k=0; k<m; k+=n+1) mean += h[k].r/n;
    for (int k=0; k<m; k+=n+1) h[k].r -= mean;
    for (int k=0; k<m; ++k) size2 += norm2(h[k]);
    if (!(size2 <= 1024)) return 3;
    while (size2 > .25) { size2 *= .25; ++squarings; }
    if (squarings)
        for (int k=0; k<m; ++k) h[k] = scale(h[k],1./(1<<squarings));
    /* As in the three-state case, the omitted Taylor tail is below
     * 3e-20 in norm, prior to squaring. */
    if (real_hamiltonian) real_series(n,h,size2<=.01 ? 10 : 16,d);
    else complex_series(n,h,d);
    while (squarings--) {
        Z square[MAX_MATRIX];
        product(n,d,d,square,0);
        for (int k=0; k<m; ++k) d[k] = add(scale(d[k],2),square[k]);
    }
    return 0;
}

static inline void accumulate(Z *value, Z *error, Z increment) {
    Z y = sub(increment,*error);
    Z sum = add(*value,y);
    *error = sub(sub(sum,*value),y);
    *value = sum;
}

/* (I+D)rho(I+D)*-rho = D rho + (rho+D rho)D*. */
static inline void rotate(int n, Z *rho, Z *error, const Z *d) {
    Z a[MAX_MATRIX], b[MAX_MATRIX], c[MAX_MATRIX];
    product(n,d,rho,a,0);
    for (int k=0; k<n*n; ++k) b[k] = add(rho[k],a[k]);
    product(n,b,d,c,1);
    for (int k=0; k<n*n; ++k) accumulate(&rho[k],&error[k],add(a[k],c[k]));
}

static inline void dissipate(int m, int jumps, Z *rho, Z *error,
                             const Z *delta, double *count, double *correction,
                             const Wide *wide, int64_t slot) {
    Z inc[MAX_MATRIX];
    const int64_t *rows = wide ? wide->row+slot*(m+jumps) : NULL;
    if (!wide) delta += slot*m*(m+jumps);
    for (int i=0; i<m+jumps; ++i) {
        Z x = {0,0};
        if (wide) {
            for (int64_t k=rows[i]; k<rows[i+1]; ++k)
                x = add(x,mul(delta[k],rho[wide->col[k]]));
        } else {
            for (int j=0; j<m; ++j) x = add(x,mul(delta[i*m+j],rho[j]));
        }
        if (i<m) inc[i] = x;
        else {
            int k = i-m;
            double y = x.r-correction[k], sum = count[k]+y;
            correction[k] = (sum-count[k])-y;
            count[k] = sum;
        }
    }
    for (int k=0; k<m; ++k) accumulate(&rho[k],&error[k],inc[k]);
}

/* Like eigvalsh(UPLO='L'), use the real diagonal and lower triangle.
 * The usual acos(det(A)/(2p^3)) loses accuracy at repeated eigenvalues.
 * For traceless A and p^2=tr(A^2)/6 the squared Frobenius norms of
 * A^2 +/- p A - 2p^2 I are 12p^4(1 +/- det(A)/(2p^3)). Their ratio
 * gives the half-angle even for nearly pure states with a double zero. */
static inline double least(int n, const Z *x) {
    if (n==2) {
        double a = .5*(x[0].r-x[3].r);
        return .5*(x[0].r+x[3].r)-sqrt(a*a+norm2(x[2]));
    }
    double mean = (x[0].r+x[4].r+x[8].r)/3;
    Z a[9], b[9];
    double p2=0;
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
        int k = 3*i+j;
        a[k] = i==j ? (Z){x[k].r-mean,0} : i>j ? x[k] : adj(x[3*j+i]);
        p2 += norm2(a[k]);
    }
    p2 /= 6;
    if (p2==0) return mean;
    double p = sqrt(p2), plus=0, minus=0;
    product(3,a,a,b,0);
    for (int k=0; k<9; k+=4) b[k].r -= 2*p2;
    for (int k=0; k<9; ++k) {
        Z v = scale(a[k],p);
        plus += norm2(add(b[k],v));
        minus += norm2(sub(b[k],v));
    }
    return mean-2*p*cos((2./3)*atan2(sqrt(plus),sqrt(minus)));
}

static inline int inspect(int n, const Z *rho, double *diag, Wide *wide, int flush) {
    Z trace = {0,0};
    for (int i=0; i<n; ++i) {
        trace = add(trace,rho[i*n+i]);
        for (int j=0; j<=i; ++j) {
            double residual = norm2(sub(rho[i*n+j],adj(rho[j*n+i])));
            if (!isfinite(residual)) return 1;
            if (residual > diag[1]) diag[1] = residual;
        }
    }
    trace.r -= 1;
    double tr = norm2(trace), eigenvalue;
    if (wide) {
        memcpy(wide->history+wide->pending*n*n,rho,n*n*sizeof(Z));
        if (++wide->pending == wide->capacity || flush) {
            if (wide->check(wide->pending)) return 1;
            wide->pending = 0;
        }
        eigenvalue = diag[2];
    } else eigenvalue = least(n,rho);
    if (!isfinite(tr) || !isfinite(eigenvalue)) return 1;
    if (tr > diag[0]) diag[0] = tr;
    if (eigenvalue < diag[2]) diag[2] = eigenvalue;
    return !(sqrt(diag[0]) < 1e-8 && sqrt(diag[1]) < 1e-8 && diag[2] > -1e-8);
}

/* events rows are [timeline index, number of roots, local selected index].
 * save contains ascending timeline indices, including zero and the end. */
static int propagate(int n, int jumps, int64_t steps, int64_t probes,
        const Z *base, const Z *mu, const double *fields, const double *angles,
        const int64_t *slots, const Z *decay, const int64_t *events, const Z *roots,
        const int64_t *save, Z *states, double *totals, double *count,
        double *prob, double *pop, double *diag, double tol, Wide *wide) {
    if (jumps<0 || jumps>1000000) return 3;
    const int m = n*n;
    Z rho[MAX_MATRIX], error[MAX_MATRIX] = {{0}}, d[MAX_MATRIX];
    memcpy(rho,states,m*sizeof(Z));
    int64_t event=0, saved=0;
    for (int64_t i=0; i<=steps; ++i) {
        if (i) {
            const double *e = fields+3*(i-1);
            if (i==1 || angles[i-1]!=angles[i-2] || e[0]!=e[-3] || e[1]!=e[-2] || e[2]!=e[-1]) {
                Z h[MAX_MATRIX];
                for (int k=0; k<m; ++k) {
                    Z dip = add(add(scale(mu[k],e[0]),scale(mu[m+k],e[1])),scale(mu[2*m+k],e[2]));
                    h[k] = scale(sub(base[k],dip),angles[i-1]);
                }
                if (wide ? wide_rotation(n,h,d,wide->real_hamiltonian) : rotation(n,h,d)) return 3;
            }
            rotate(n,rho,error,d);
            if (jumps) {
                dissipate(m,jumps,rho,error,decay,count,count+jumps,wide,slots[i-1]);
                rotate(n,rho,error,d);
            }
        }
        if (inspect(n,rho,diag,wide,i==steps || (event<probes && events[3*event]==i))) return 1;
        while (event<probes && events[3*event]==i) {
            int64_t outcomes = events[3*event+1], selected = events[3*event+2];
            for (int j=0; j<n; ++j) pop[j] = rho[j*n+j].r;
            Z state[MAX_MATRIX] = {{0}};
            for (int64_t k=0; k<outcomes; ++k, roots+=m) {
                Z tmp[MAX_MATRIX], branch[MAX_MATRIX];
                product(n,roots,rho,tmp,0);
                product(n,tmp,roots,branch,1);
                double p=0;
                for (int j=0; j<n; ++j) p += branch[j*n+j].r;
                prob[k] = p;
                if (selected<0 || selected==k)
                    for (int j=0; j<m; ++j) state[j] = add(state[j],branch[j]);
            }
            if (selected>=0) {
                if (!(prob[selected]>tol)) return 2;
                for (int k=0; k<m; ++k) state[k] = scale(state[k],1./prob[selected]);
            }
            memcpy(rho,state,m*sizeof(Z));
            memset(error,0,sizeof(error));
            if (inspect(n,rho,diag,wide,1)) return 1;
            for (int j=0; j<n; ++j) pop[n+j] = rho[j*n+j].r;
            pop += 2*n;
            prob += outcomes;
            ++event;
        }
        if (i==save[saved]) {
            memcpy(states+saved*m,rho,m*sizeof(Z));
            if (jumps) memcpy(totals+saved*jumps,count,jumps*sizeof(double));
            ++saved;
        }
    }
    diag[0] = sqrt(diag[0]);
    diag[1] = sqrt(diag[1]);
    return 0;
}

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif

EXPORT int aether_open_steps_v1(int n, int jumps, int64_t steps, int64_t probes,
        const Z *base, const Z *mu, const double *fields, const double *angles,
        const int64_t *slots, const Z *decay, const int64_t *events, const Z *roots,
        const int64_t *save, Z *states, double *totals, double *count,
        double *prob, double *pop, double *diag, double tol) {
    if (n!=2 && n!=3) return 3;
    return propagate(n,jumps,steps,probes,base,mu,fields,angles,slots,decay,events,roots,
                     save,states,totals,count,prob,pop,diag,tol,NULL);
}

EXPORT int aether_open_wide_v1(int n, int jumps, int64_t steps, int64_t probes,
        const Z *base, const Z *mu, const double *fields, const double *angles,
        const int64_t *slots, const Z *decay, const int64_t *events, const Z *roots,
        const int64_t *save, Z *states, double *totals, double *count,
        double *prob, double *pop, double *diag, double tol,
        int real_hamiltonian, int capacity, Z *history, CheckBatch check,
        const int64_t *row, const int64_t *col) {
    if (n<4 || n>12 || capacity<1) return 3;
    Wide wide = {real_hamiltonian,capacity,0,history,check,row,col};
    return propagate(n,jumps,steps,probes,base,mu,fields,angles,slots,decay,events,roots,
                     save,states,totals,count,prob,pop,diag,tol,&wide);
}
