/* The paired path is an opt-in build for timing against the default.
   Set -DAETHER_PAIRED_ADJOINT=1 and compare using periodic_rank.py. */
#ifndef AETHER_PAIRED_ADJOINT
#define AETHER_PAIRED_ADJOINT 0
#endif

/* Blocked finite-mesh site projection and its transpose. No cutoffs.
   cc -O3 -fPIC -shared -ffp-contract=off gamma_radial.c -o gamma_radial.so */
#include <stdint.h>
#include <stddef.h>
#if defined(__SSE2__) && (defined(__x86_64__) || defined(_M_X64))
#include <emmintrin.h>
#endif
#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif
API int aether_radial_abi(void) {return 1;}
/* Columns of xy and z are interleaved complex exponentials.
   F for projection is already conjugated and weighted for rFFT symmetry. */
API void aether_radial(int mode, int ns, int nz, int nr, int nfreq,
        const int32_t *restrict index, const double *restrict xy,
        const double *restrict z, double *restrict radial, double *restrict f) {
    /* Each radial row is reused across all reciprocal rows in this tile.
       For projection keep the r,k summation order. For the potential each
       output coefficient still accumulates sites in strictly ascending order. */
    int j=0;
#if defined(__aarch64__) && defined(__ARM_NEON)
    if (mode && nz>=16) {
        /* Use one pass over the spectrum and shell indices for a group
           of sites. Keep each site's phase and both sums in FP64, and
           accumulate the site contributions in the original order. */
        enum { group=4 };
        /* Different XY rows can have identical radial indices, e.g.
           opposite frequencies along an orthogonal reciprocal axis.
           A hash collision only loses reuse: check every index before
           sharing the gather. Each row keeps its own phase and sum. */
        enum { capacity=1024 };
        int partner[capacity], recent[2*capacity];
        int pairs=0;
        if (nr<=capacity && ns>=16 && !(nz&1)) {
            for (int h=0; h<2*capacity; ++h) recent[h]=-1;
            for (int r=0; r<nr; ++r) {
                partner[r]=-1;
                const int32_t *row=index+(size_t)r*nz;
                unsigned slot=(unsigned)row[0]%(2*capacity);
                int o=recent[slot];
                recent[slot]=r;
                if (o<0) continue;
                const int32_t *prev=index+(size_t)o*nz;
                int k=0;
                while (k<nz && prev[k]==row[k]) ++k;
                if (k<nz) continue;
                partner[r]=o;
                partner[o]=r;
                recent[slot]=-1;
                ++pairs;
            }
        }
        if (pairs<=nr/8) pairs=0;
        for (; j+group<=ns; j+=group) {
            for (int r=0; r<nr; ++r) {
                int other=pairs ? partner[r] : -1;
                if (other>=0) {
                    if (other<r) continue;
                    double *p2=f+(size_t)2*other*nz;
                    const double *x2=xy+2*((size_t)other*ns+j);
                    const int32_t *row=index+(size_t)r*nz;
                    double *p=f+(size_t)2*r*nz;
                    const double *x=xy+2*((size_t)r*ns+j);
                    int k=0;
                    for (; k+1<nz; k+=2) {
                        float64x2x2_t rhs=vld2q_f64(p+2*k);
                        float64x2x2_t rhs2=vld2q_f64(p2+2*k);
                        #ifdef __clang__
                        #pragma clang loop unroll(full)
                        #endif
                        for (int h=0; h<group; h++) {
                            const double *s=radial+(size_t)(j+h)*nfreq;
                            float64x2x2_t c=vld2q_f64(z+2*((size_t)(j+h)*nz+k));
                            float64x2_t val={s[row[k]],s[row[k+1]]};
                            double a=x[2*h],b=x[2*h+1];
                            float64x2_t u=vsubq_f64(vmulq_n_f64(c.val[0],a),vmulq_n_f64(c.val[1],b));
                            float64x2_t v=vaddq_f64(vmulq_n_f64(c.val[1],a),vmulq_n_f64(c.val[0],b));
                            rhs.val[0]=vaddq_f64(rhs.val[0],vmulq_f64(u,val));
                            rhs.val[1]=vaddq_f64(rhs.val[1],vmulq_f64(v,val));
                            double a2=x2[2*h],b2=x2[2*h+1];
                            float64x2_t u2=vsubq_f64(vmulq_n_f64(c.val[0],a2),vmulq_n_f64(c.val[1],b2));
                            float64x2_t v2=vaddq_f64(vmulq_n_f64(c.val[1],a2),vmulq_n_f64(c.val[0],b2));
                            rhs2.val[0]=vaddq_f64(rhs2.val[0],vmulq_f64(u2,val));
                            rhs2.val[1]=vaddq_f64(rhs2.val[1],vmulq_f64(v2,val));
                        }
                        vst2q_f64(p2+2*k,rhs2);
                        vst2q_f64(p+2*k,rhs);
                    }
                    continue;
                }
                const int32_t *row=index+(size_t)r*nz;
                double *p=f+(size_t)2*r*nz;
                const double *x=xy+2*((size_t)r*ns+j);
                int k=0;
                for (; k+1<nz; k+=2) {
                    float64x2x2_t rhs=vld2q_f64(p+2*k);
                    #ifdef __clang__
                    #pragma clang loop unroll(full)
                    #endif
                    for (int h=0; h<group; h++) {
                        const double *s=radial+(size_t)(j+h)*nfreq;
                        float64x2x2_t c=vld2q_f64(z+2*((size_t)(j+h)*nz+k));
                        float64x2_t val={s[row[k]],s[row[k+1]]};
                        double a=x[2*h],b=x[2*h+1];
                        float64x2_t u=vsubq_f64(vmulq_n_f64(c.val[0],a),vmulq_n_f64(c.val[1],b));
                        float64x2_t v=vaddq_f64(vmulq_n_f64(c.val[1],a),vmulq_n_f64(c.val[0],b));
                        rhs.val[0]=vaddq_f64(rhs.val[0],vmulq_f64(u,val));
                        rhs.val[1]=vaddq_f64(rhs.val[1],vmulq_f64(v,val));
                    }
                    vst2q_f64(p+2*k,rhs);
                }
                if (k<nz) {
                    for (int h=0; h<group; h++) {
                        double a=x[2*h],b=x[2*h+1];
                        const double *t=z+2*((size_t)(j+h)*nz+k);
                        double val=radial[(size_t)(j+h)*nfreq+row[k]];
                        p[2*k]+=(a*t[0]-b*t[1])*val;
                        p[2*k+1]+=(a*t[1]+b*t[0])*val;
                    }
                }
            }
        }
    }
#endif

#if defined(__SSE2__) && (defined(__x86_64__) || defined(_M_X64))
    if (mode && nz>=16 && ns>=4) {
        /* Four sites share each load/store of the complex spectrum.
           The two lanes carry the real and imaginary parts of a point. */
        for (;j+3<ns;j+=4) {
            for (int r=0;r<nr;++r) {
                const int32_t *row=index+(size_t)r*nz;
                double *p=f+(size_t)2*r*nz;
                const double *x=xy+2*((size_t)r*ns+j);
                __m128d a[4],b[4];
                for (int h=0;h<4;h++) {
                    a[h]=_mm_set1_pd(x[2*h]);
                    b[h]=_mm_set_pd(x[2*h+1],-x[2*h+1]);
                }
                for (int k=0;k<nz;++k) {
                    __m128d sum=_mm_loadu_pd(p+2*k);
                    for (int h=0;h<4;h++) {
                        const double *s=radial+(size_t)(j+h)*nfreq;
                        __m128d t=_mm_loadu_pd(z+2*((size_t)(j+h)*nz+k));
                        __m128d u=_mm_add_pd(_mm_mul_pd(a[h],t),
                                            _mm_mul_pd(b[h],_mm_shuffle_pd(t,t,1)));
                        sum=_mm_add_pd(sum,_mm_mul_pd(u,_mm_load1_pd(s+row[k])));
                    }
                    _mm_storeu_pd(p+2*k,sum);
                }
            }
        }
    }
#endif
    for (; j<ns; ++j) {
        const double *t=z+(size_t)2*j*nz;
        double *s=radial+(size_t)j*nfreq;
        for (int r=0; r<nr; ++r) {
            const int32_t *row=index+(size_t)r*nz;
            double *p=f+(size_t)2*r*nz;
            double a=xy[2*((size_t)r*ns+j)], b=xy[2*((size_t)r*ns+j)+1];
            int k=0;
#if defined(__aarch64__) && defined(__ARM_NEON)
            for (;k+1<nz;k+=2) {
                float64x2x2_t c=vld2q_f64(t+2*k);
                float64x2x2_t rhs=vld2q_f64(p+2*k);
                float64x2_t u=vsubq_f64(vmulq_n_f64(c.val[0],a),vmulq_n_f64(c.val[1],b));
                float64x2_t v=vaddq_f64(vmulq_n_f64(c.val[1],a),vmulq_n_f64(c.val[0],b));
                if (!mode) {
                    /* Keep scalar stores in lane order, even when both
                       coefficients land in the same radial shell. */
                    float64x2_t inc=vsubq_f64(vmulq_f64(rhs.val[0],u),vmulq_f64(rhs.val[1],v));
                    s[row[k]]+=vgetq_lane_f64(inc,0);
                    s[row[k+1]]+=vgetq_lane_f64(inc,1);
                } else {
                    float64x2_t val={s[row[k]],s[row[k+1]]};
                    rhs.val[0]=vaddq_f64(rhs.val[0],vmulq_f64(u,val));
                    rhs.val[1]=vaddq_f64(rhs.val[1],vmulq_f64(v,val));
                    vst2q_f64(p+2*k,rhs);
                }
            }
#endif
            if (mode==0) {
                for (;k<nz;k++) {
                    double u=a*t[2*k]-b*t[2*k+1], v=a*t[2*k+1]+b*t[2*k];
                    s[row[k]]+=p[2*k]*u-p[2*k+1]*v;
                }
            } else {
                for (;k<nz;k++) {
                    double val=s[row[k]];
                    p[2*k]+=(a*t[2*k]-b*t[2*k+1])*val;
                    p[2*k+1]+=(a*t[2*k+1]+b*t[2*k])*val;
                }
            }
        }
    }
}

/* A panel plan permutes the same packed triangle in both orientations.
   Without a plan the v1 functions keep their original row numbering. */
static inline size_t pair_row(int a,int b,int m,const int32_t *layout) {
    if (layout) return (size_t)layout[(size_t)a*m+b];
    size_t hi=a>b?a:b, lo=a>b?b:a;
    return hi*(hi+1)/2+lo;
}

/* Four successive orbitals frequently have the same z index tuple.
   Require distinct slots so interleaving r and j preserves the complete
   accumulation order for each scratch entry, including diagonal terms. */
static inline int same_four(const int32_t *p) {
    for (int r=0; r<4; ++r) {
        if (p[r]!=p[4+r] || p[r]!=p[8+r] || p[r]!=p[12+r]) return 0;
        for (int t=0; t<r; ++t) if (p[r]==p[t]) return 0;
    }
    return 1;
}

/* Sum L(y)^T K(y) L(y) over one tile of y rows.
   index[i,r] identifies a distinct z factor of primitive r in AO i.
   The packed triangle contains all products of z factors integrated
   against the actual signed grid potential. Scratch holds one column
   of K L at a time, never an AO matrix per grid line. */
static inline void axial_kernel(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout) {
    /* j <= i will only consume rows reached by the current AO prefix.
       The Python plan groups repeated moment tuples to shorten that prefix.
       Even with the original unsorted input the bound remains valid. */
    int prefix=0;
    for (int i=0; i<n; ++i) {
        for (int r=0; r<rank; ++r) {
            int b=index[(size_t)i*rank+r];
            if (b>=prefix) prefix=b+1;
        }
        for (int a=0; a<prefix; ++a) {
            double *t=scratch+(size_t)a*rows;
            if (rank==4) {
                /* Fuse four primitive contributions, in the original order. */
                const double *k[4];
                const double *w=l+(size_t)i*4*rows;
                for (int r=0; r<4; ++r) {
                    int b=index[(size_t)i*4+r];
                    k[r]=packed+pair_row(a,b,m,layout)*rows;
                }
                for (int y=0; y<rows; ++y)
                    t[y]=k[0][y]*w[y]+k[1][y]*w[rows+y]
                        +k[2][y]*w[2*rows+y]+k[3][y]*w[3*rows+y];
                continue;
            }
            for (int r=0; r<rank; ++r) {
                size_t mu=(size_t)i*rank+r;
                int b=index[mu];
                const double *k=packed+pair_row(a,b,m,layout)*rows;
                const double *w=l+mu*rows;
                if (r==0) {
                    for (int y=0; y<rows; ++y) t[y]=k[y]*w[y];
                } else {
                    for (int y=0; y<rows; ++y) t[y]+=k[y]*w[y];
                }
            }
        }
        for (int j=0; j<=i; ++j) {
            /* Four columns need 16 vector accumulators with SSE2, leaving
               no registers for the inputs on x86-64. The single-column
               loop has the same eight partial sums and scalar remainder. */
#if !defined(__SSE2__) || defined(__AVX__) || !(defined(__x86_64__) || defined(_M_X64))
            /* Share each scratch load across four matching AO columns.
               Their reductions stay independent and in the same lane order. */
            if (rank==4 && j+3<=i && same_four(index+(size_t)j*4)) {
                double sums[4][8]={{0.}};
                double tail[4]={0.};
                const size_t stride=(size_t)4*rows;
                for (int r=0; r<4; ++r) {
                    size_t nu=(size_t)j*4+r;
                    const double *t=scratch+(size_t)index[nu]*rows;
                    const double *w=l+nu*rows;
                    int y=0;
                    for (; y+7<rows; y+=8) {
                        for (int z=0; z<4; ++z)
                            for (int h=0; h<8; ++h) sums[z][h]+=t[y+h]*w[z*stride+y+h];
                    }
                    for (; y<rows; ++y)
                        for (int z=0; z<4; ++z) tail[z]+=t[y]*w[z*stride+y];
                }
                for (int z=0; z<4; ++z) {
                    const double *v=sums[z];
                    double a=(v[0]+v[1])+(v[2]+v[3]);
                    double b=(v[4]+v[5])+(v[6]+v[7]);
                    result[(size_t)i*n+j+z]+=(a+b)+tail[z];
                }
                j+=3;
                continue;
            }
#endif
            double sums[8]={0.};
            double tail=0.;
            for (int r=0; r<rank; ++r) {
                size_t nu=(size_t)j*rank+r;
                const double *t=scratch+(size_t)index[nu]*rows;
                const double *w=l+nu*rows;
                int y=0;
                for (; y+7<rows; y+=8) {
                    for (int h=0; h<8; ++h) sums[h]+=t[y+h]*w[y+h];
                }
                for (; y<rows; ++y) tail+=t[y]*w[y];
            }
            double a=(sums[0]+sums[1])+(sums[2]+sums[3]);
            double b=(sums[4]+sums[5])+(sums[6]+sums[7]);
            result[(size_t)i*n+j]+=(a+b)+tail;
        }
    }
}

API void aether_axial_v1(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result) {
    axial_kernel(n,m,rank,rows,index,l,packed,scratch,result,NULL);
}

API void aether_axial_v2(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout) {
    axial_kernel(n,m,rank,rows,index,l,packed,scratch,result,layout);
}

/* Adjoint of the lower-triangular potential contraction. For a real
   symmetric AO density matrix D, build coefficients of each z_a z_b
   in diag(L D L^T) after contracting with the z vectors. Both i,j
   orientations are included even when they share a z index. */
static inline void axial_density_kernel(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout) {
    int prefix=0;
    for (int i=0; i<n; ++i) {
        for (int r=0; r<rank; ++r) {
            int b=index[(size_t)i*rank+r];
            if (b>=prefix) prefix=b+1;
        }
        for (size_t t=0; t<(size_t)prefix*rows; ++t) scratch[t]=0.;
        for (int j=0; j<=i; ++j) {
            if (rank==4 && j+3<i && same_four(index+(size_t)j*4)) {
                size_t step=4*(size_t)rows;
                const double *d=dm+(size_t)i*n+j;
                double d0=2*d[0], d1=2*d[1], d2=2*d[2], d3=2*d[3];
                for (int r=0; r<4; ++r) {
                    size_t mu=(size_t)j*4+r;
                    double *t=scratch+(size_t)index[mu]*rows;
                    const double *w=l+mu*rows;
                    for (int y=0; y<rows; ++y)
                        t[y]=t[y]+d0*w[y]+d1*w[step+y]+d2*w[2*step+y]+d3*w[3*step+y];
                }
                j+=3;
                continue;
            }
            double d=dm[(size_t)i*n+j]*(i==j?1.:2.);
            for (int r=0; r<rank; ++r) {
                size_t mu=(size_t)j*rank+r;
                double *t=scratch+(size_t)index[mu]*rows;
                const double *w=l+mu*rows;
                for (int y=0; y<rows; ++y) t[y]+=d*w[y];
            }
        }
        for (int r=0; r<rank; ++r) {
            size_t mu=(size_t)i*rank+r;
            int b=index[mu];
            const double *w=l+mu*rows;
            for (int a=0; a<prefix; ++a) {
                double *k=packed+pair_row(a,b,m,layout)*rows;
                const double *t=scratch+(size_t)a*rows;
                for (int y=0; y<rows; ++y) k[y]+=t[y]*w[y];
            }
        }
    }
}

API void aether_axial_density_v1(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed) {
    axial_density_kernel(n,m,rank,rows,index,l,dm,scratch,packed,NULL);
}

API void aether_axial_density_v2(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout) {
    axial_density_kernel(n,m,rank,rows,index,l,dm,scratch,packed,layout);
}

/* Compact the primitive weights for a tile. Omitted |x*y| entries are
   bounded relative to that primitive's maximum across the local slab.
   Round outwards to keep the eight-way dot products in their original lanes.
   Fixed scratch storage is supplied by the caller: n+1+4*n*rank integers. */
static inline void primitive_ranges(int n, int rank, int rows, const int32_t *index,
        const double *l, const double *cut, int32_t *ptr) {
    int32_t *list=ptr+n+1;
    int count=0;
    for (int i=0; i<n; ++i) {
        ptr[i]=count;
        for (int r=0; r<rank; ++r) {
            int p=i*rank+r;
            const double *w=l+(size_t)p*rows;
            double e=cut[p];
            int a=0, b=rows;
            while (a<b && w[a]<=e && w[a]>=-e) ++a;
            if (a==b) continue;
            while (b>a && w[b-1]<=e && w[b-1]>=-e) --b;
            b=(b+7)&~7;
            list[4*count]=p;
            list[4*count+1]=index[p];
            list[4*count+2]=a&~7;
            list[4*count+3]=b<rows?b:rows;
            ++count;
        }
    }
    ptr[n]=count;
}

/* When z panels have no support anywhere, their rows are sorted first
   by the Python planner. v4 omits this identically zero prefix from both
   buffers. v3 still consumes the original layout and full packed triangle.
   The planner supplies a symmetric map and preserves the order of every
   nonzero multiplication and of the eight independent reduction lanes. */
static inline void ranged_kernel(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    primitive_ranges(n,rank,rows,index,l,cut,ptr);
    const int32_t *list=ptr+n+1;
    int prefix=0;
    for (int i=0; i<n; ++i) {
        if (ptr[i]==ptr[i+1]) continue;
        for (int q=ptr[i]; q<ptr[i+1]; ++q) {
            int b=list[4*q+1];
            if (b>=prefix) prefix=b+1;
        }
        for (size_t t=0; t<(size_t)prefix*rows; ++t) scratch[t]=0.;
        for (int q=ptr[i]; q<ptr[i+1]; ++q) {
            int b=list[4*q+1], lo=list[4*q+2], hi=list[4*q+3];
            const double *w=l+(size_t)list[4*q]*rows;
            const int32_t *entries=skip ? layout+(size_t)b*m : NULL;
            for (int a=0; a<prefix; ++a) {
                int entry=skip ? entries[a] : (int)pair_row(a,b,m,layout);
                if (entry<skip) continue;
                double *t=scratch+(size_t)a*rows;
                const double *k=packed+(size_t)(entry-skip)*rows;
                for (int y=lo; y<hi; ++y) t[y]+=k[y]*w[y];
            }
        }
        for (int j=0; j<=i; ++j) {
            double sums[8]={0.};
            double tail=0.;
            for (int q=ptr[j]; q<ptr[j+1]; ++q) {
                const double *t=scratch+(size_t)list[4*q+1]*rows;
                const double *w=l+(size_t)list[4*q]*rows;
                int y=list[4*q+2],hi=list[4*q+3];
                for (; y+7<hi; y+=8) {
                    for (int h=0; h<8; ++h) sums[h]+=t[y+h]*w[y+h];
                }
                for (; y<hi; ++y) tail+=t[y]*w[y];
            }
            double a=(sums[0]+sums[1])+(sums[2]+sums[3]);
            double b=(sums[4]+sums[5])+(sums[6]+sums[7]);
            result[(size_t)i*n+j]+=(a+b)+tail;
        }
    }
}

API void aether_axial_v3(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr) {
    ranged_kernel(n,m,rank,rows,index,l,packed,scratch,result,layout,cut,ptr,0);
}

API void aether_axial_v4(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    ranged_kernel(n,m,rank,rows,index,l,packed,scratch,result,layout,cut,ptr,skip);
}

static inline void ranged_density_kernel(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    primitive_ranges(n,rank,rows,index,l,cut,ptr);
    const int32_t *list=ptr+n+1;
    int prefix=0;
    for (int i=0; i<n; ++i) {
        if (ptr[i]==ptr[i+1]) continue;
        for (int q=ptr[i]; q<ptr[i+1]; ++q) {
            int b=list[4*q+1];
            if (b>=prefix) prefix=b+1;
        }
        for (size_t t=0; t<(size_t)prefix*rows; ++t) scratch[t]=0.;
        for (int j=0; j<=i; ++j) {
            double d=dm[(size_t)i*n+j]*(i==j?1.:2.);
            for (int q=ptr[j]; q<ptr[j+1]; ++q) {
                double *t=scratch+(size_t)list[4*q+1]*rows;
                const double *w=l+(size_t)list[4*q]*rows;
                int lo=list[4*q+2], hi=list[4*q+3];
                for (int y=lo; y<hi; ++y) t[y]+=d*w[y];
            }
        }
        for (int q=ptr[i]; q<ptr[i+1]; ++q) {
            int b=list[4*q+1], lo=list[4*q+2], hi=list[4*q+3];
            const double *w=l+(size_t)list[4*q]*rows;
            const int32_t *entries=skip ? layout+(size_t)b*m : NULL;
            for (int a=0; a<prefix; ++a) {
                int entry=skip ? entries[a] : (int)pair_row(a,b,m,layout);
                if (entry<skip) continue;
                double *k=packed+(size_t)(entry-skip)*rows;
                const double *t=scratch+(size_t)a*rows;
                for (int y=lo; y<hi; ++y) k[y]+=t[y]*w[y];
            }
        }
    }
}

API void aether_axial_density_v3(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr) {
    ranged_density_kernel(n,m,rank,rows,index,l,dm,scratch,packed,layout,cut,ptr,0);
}

API void aether_axial_density_v4(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    ranged_density_kernel(n,m,rank,rows,index,l,dm,scratch,packed,layout,cut,ptr,skip);
}

/* Process adjacent orbitals together to load each weight vector once.
   Requires lanes*m*rows doubles of scratch (v5: 2 lanes, v6: 3). All columns accumulate in
   independent lanes and scatter in their original order. */
/* The group width must be constant within the hot loops to allow SIMD. */
#if defined(__GNUC__) || defined(__clang__)
#define AX_INLINE static inline __attribute__((always_inline))
#elif defined(_MSC_VER)
#define AX_INLINE static __forceinline
#else
#define AX_INLINE static inline
#endif
AX_INLINE void aether_axial_group(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip, int lanes) {
    primitive_ranges(n,rank,rows,index,l,cut,ptr);
    const int32_t *list=ptr+n+1;
    int prefix=0;
    size_t stride=(size_t)m*rows;
    for (int i=0; i<n; i+=lanes) {
        int next=i+lanes<n ? i+lanes : n;
        if (ptr[i]==ptr[next]) continue;
        for (int q=ptr[i]; q<ptr[next]; ++q) {
            int b=list[4*q+1];
            if (b>=prefix) prefix=b+1;
        }
        for (size_t t=0; t<(size_t)prefix*rows; ++t) {
            for (int lz=0; lz<lanes; ++lz) scratch[t+lz*stride]=0.;
        }
        for (int z=i; z<next; ++z) {
            double *work=scratch+(z-i)*stride;
            for (int q=ptr[z]; q<ptr[z+1]; ++q) {
                int b=list[4*q+1], lo=list[4*q+2], hi=list[4*q+3];
                const double *w=l+(size_t)list[4*q]*rows;
                const int32_t *entries=skip ? layout+(size_t)b*m : NULL;
                for (int a=0; a<prefix; ++a) {
                    int entry=skip ? entries[a] : (int)pair_row(a,b,m,layout);
                    if (entry<skip) continue;
                    double *t=work+(size_t)a*rows;
                    const double *k=packed+(size_t)(entry-skip)*rows;
                    for (int y=lo; y<hi; ++y) t[y]+=k[y]*w[y];
                }
            }
        }
        for (int j=0; j<next; ++j) {
            double sums[3][8]={{0.}};
            double tail[3]={0.};
            for (int q=ptr[j]; q<ptr[j+1]; ++q) {
                const double *t=scratch+(size_t)list[4*q+1]*rows;
                const double *w=l+(size_t)list[4*q]*rows;
                int y=list[4*q+2],hi=list[4*q+3];
                for (; y+7<hi; y+=8) {
                    for (int h=0; h<8; ++h) {
                        for (int z=0; z<lanes; ++z) sums[z][h]+=t[z*stride+y+h]*w[y+h];
                    }
                }
                for (; y<hi; ++y) {
                    for (int z=0; z<lanes; ++z) tail[z]+=t[z*stride+y]*w[y];
                }
            }
            for (int z=0; z<next-i; ++z) {
                const double *v=sums[z];
                double a=(v[0]+v[1])+(v[2]+v[3]);
                double b=(v[4]+v[5])+(v[6]+v[7]);
                if (j<=i+z) result[(size_t)(i+z)*n+j]+=(a+b)+tail[z];
            }
        }
    }
}

AX_INLINE void aether_axial_density_group(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip, int lanes) {
    primitive_ranges(n,rank,rows,index,l,cut,ptr);
    const int32_t *list=ptr+n+1;
#if AETHER_PAIRED_ADJOINT
    /* A y strip may be updated by several primitives on the same z row.
       Pair consecutive updates to that row only when their bounds match.
       This saves a read/write of scratch, with the same FP64 additions in
       the same order. The fixed workspace is optional, never a size limit. */
    int pending[256], mate[2048];
    const int pair=lanes==3 && rank==4 && m<=256 && ptr[n]<=2048;
    if (pair) {
        for (int b=0; b<m; ++b) pending[b]=-1;
        for (int q=0; q<ptr[n]; ++q) {
            int b=list[4*q+1], p=pending[b];
            if (p>=0 && list[4*p+2]==list[4*q+2] && list[4*p+3]==list[4*q+3]) {
                mate[p]=q;
                mate[q]=-2;
                pending[b]=-1;
            } else {
                mate[q]=-1;
                pending[b]=q;
            }
        }
    }
#endif
    int prefix=0;
    size_t stride=(size_t)m*rows;
    for (int i=0; i<n; i+=lanes) {
        int next=i+lanes<n ? i+lanes : n;
        if (ptr[i]==ptr[next]) continue;
        for (int q=ptr[i]; q<ptr[next]; ++q) {
            int b=list[4*q+1];
            if (b>=prefix) prefix=b+1;
        }
        for (size_t t=0; t<(size_t)prefix*rows; ++t) {
            for (int z=0; z<lanes; ++z) scratch[t+z*stride]=0.;
        }
        for (int j=0; j<next; ++j) {
            double d[3]={0.};
            for (int z=0; z<next-i; ++z)
                if (j<=i+z) d[z]=dm[(size_t)(i+z)*n+j]*(i+z==j?1.:2.);
            for (int q=ptr[j]; q<ptr[j+1]; ++q) {
#if AETHER_PAIRED_ADJOINT
                int partner=pair ? mate[q] : -1;
                if (partner==-2) continue;
#endif
                double *t=scratch+(size_t)list[4*q+1]*rows;
                const double *w=l+(size_t)list[4*q]*rows;
                int lo=list[4*q+2], hi=list[4*q+3];
#if AETHER_PAIRED_ADJOINT
                /* The triangular prefix can end between partners. */
                if (partner>=0 && partner<ptr[next]) {
                    int j2=list[4*partner]/4;
                    const double *w2=l+(size_t)list[4*partner]*rows;
                    double d2[3]={0.};
                    for (int z=0; z<next-i; ++z)
                        if (j2<=i+z) d2[z]=dm[(size_t)(i+z)*n+j2]*(i+z==j2?1.:2.);
                    for (int y=lo; y<hi; ++y)
                        for (int z=0; z<lanes; ++z)
                            t[z*stride+y]=(t[z*stride+y]+d[z]*w[y])+d2[z]*w2[y];
                } else
#endif
                {
                    for (int y=lo; y<hi; ++y)
                        for (int z=0; z<lanes; ++z)
                            t[z*stride+y]+=d[z]*w[y];
                }
            }
        }
        for (int z=i; z<next; ++z) {
            double *work=scratch+(z-i)*stride;
            for (int q=ptr[z]; q<ptr[z+1]; ++q) {
                int b=list[4*q+1], lo=list[4*q+2], hi=list[4*q+3];
                const double *w=l+(size_t)list[4*q]*rows;
                const int32_t *entries=skip ? layout+(size_t)b*m : NULL;
                for (int a=0; a<prefix; ++a) {
                    int entry=skip ? entries[a] : (int)pair_row(a,b,m,layout);
                    if (entry<skip) continue;
                    double *k=packed+(size_t)(entry-skip)*rows;
                    const double *t=work+(size_t)a*rows;
                    for (int y=lo; y<hi; ++y) k[y]+=t[y]*w[y];
                }
            }
        }
    }
}


API void aether_axial_v5(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    aether_axial_group(n,m,rank,rows,index,l,packed,scratch,result,layout,cut,ptr,skip,2);
}

API void aether_axial_v6(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict packed, double *restrict scratch,
        double *restrict result, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    aether_axial_group(n,m,rank,rows,index,l,packed,scratch,result,layout,cut,ptr,skip,3);
}

API void aether_axial_density_v5(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    aether_axial_density_group(n,m,rank,rows,index,l,dm,scratch,packed,layout,cut,ptr,skip,2);
}

API void aether_axial_density_v6(int n, int m, int rank, int rows,
        const int32_t *restrict index, const double *restrict l,
        const double *restrict dm, double *restrict scratch,
        double *restrict packed, const int32_t *restrict layout,
        const double *restrict cut, int32_t *restrict ptr, int skip) {
    aether_axial_density_group(n,m,rank,rows,index,l,dm,scratch,packed,layout,cut,ptr,skip,3);
}

#if defined(__aarch64__) && defined(__ARM_NEON)

/* Left samples are interleaved in groups of eight. The right
   operand contains groups of four columns, padded only at the edge. */
AX_INLINE const double *z_multiply(int count, int rows, int k, int stride, int add,
        const double *restrict basis, const double *restrict panel, double *restrict dst) {
    enum { M=8, N=4 };
    for (int i=0; i<count; i+=M, basis+=(size_t)M*k) {
        for (int j=0; j<rows; j+=N) {
            float64x2_t sum[M][N/2]={0};
            for (int p=0; p<k; ++p) {
                float64x2_t y[N/2];
                for (int t=0; t<N/2; ++t)
                    y[t]=vld1q_f64(panel+(size_t)j*stride+p*N+2*t);
                for (int a=0; a<M; a+=2) {
                    float64x2_t x=vld1q_f64(basis+(size_t)p*M+a);
                    for (int t=0; t<N/2; ++t) {
                        sum[a][t]=vfmaq_laneq_f64(sum[a][t],y[t],x,0);
                        sum[a+1][t]=vfmaq_laneq_f64(sum[a+1][t],y[t],x,1);
                    }
                }
            }
            if (i+M<=count && j+N<=rows) {
                for (int a=0; a<M; ++a) {
                    double *z=dst+(size_t)(i+a)*rows+j;
                    for (int t=0; t<N/2; ++t) {
                        float64x2_t u=sum[a][t];
                        if (add) u=vaddq_f64(vld1q_f64(z+2*t),u);
                        vst1q_f64(z+2*t,u);
                    }
                }
                continue;
            }
            for (int a=0; a<M && a+i<count; ++a) {
                double *z=dst+(size_t)(i+a)*rows+j;
                for (int t=0; t<N/2; ++t) {
                    if (j+2*t+1<rows) {
                        float64x2_t u=sum[a][t];
                        if (add) u=vaddq_f64(vld1q_f64(z+2*t),u);
                        vst1q_f64(z+2*t,u);
                    } else if (j+2*t<rows) {
                        double u=vgetq_lane_f64(sum[a][t],0);
                        z[2*t]=add ? z[2*t]+u : u;
                    }
                }
            }
        }
    }
    return basis;
}

/* Project independent z intervals with an interleaved, immutable left
   basis. The right operand has padded columns. Write real rows only. */
API void aether_z_panel_v1(int blocks, int rows, int stride,
        const int32_t *restrict ops, const double *restrict basis,
        const double *restrict v, double *restrict out) {
    enum { N=4 };
    for (int op=0; op<blocks; ++op) {
        const int32_t *d=ops+5*op;
        const int start=d[0], count=d[1], offset=d[2], k=d[3], add=d[4];
        const double *panel=v+(size_t)offset*N;
        double *dst=out+(size_t)start*rows;
        basis=z_multiply(count,rows,k,stride,add,basis,panel,dst);
    }
}


/* Apply transposed z intervals. Pack at most one reduction block of
   the changing weights and finish its interval before adding to out. */
API void aether_z_adjoint_v1(int blocks, int rows, int nz,
        const int32_t *restrict ops, const double *restrict basis,
        const double *restrict v, double *restrict out, double *restrict scratch) {
    enum { N=4 };
    for (int op=0; op<blocks; ++op) {
        const int32_t *d=ops+6*op;
        const int start=d[0], count=d[1], offset=d[2], k=d[3], add=d[4];
        const int last=d[5];
        const double *src=v+(size_t)offset*rows;
        double *panel=scratch+(size_t)nz*rows;
        for (int j=0; j<rows; j+=N) {
            double *tile=panel+(size_t)j*k;
            if (j+N<=rows) {
                for (int p=0;p<k;++p)
                    for (int a=0;a<N;++a) tile[p*N+a]=src[(size_t)p*rows+j+a];
            } else {
                for (int p=0;p<k;++p)
                    for (int a=0;a<N;++a) tile[p*N+a]=j+a<rows ? src[(size_t)p*rows+j+a] : 0.;
            }
        }
#if AETHER_PAIRED_ADJOINT
        /* A single complete dot product needs no reduction buffer.
           For split intervals keep out + (first + second + ...) intact. */
        if (last && !add) {
            basis=z_multiply(count,rows,k,k,1,basis,panel,out+(size_t)start*rows);
            continue;
        }
#endif
        double *dst=scratch;
        basis=z_multiply(count,rows,k,k,add,basis,panel,dst);
        if (last) {
            double *result=out+(size_t)start*rows;
            for (size_t t=0;t<(size_t)count*rows;++t) result[t]+=dst[t];
        }
    }
}
#endif
#undef AX_INLINE

#if defined(__aarch64__) && defined(__ARM_NEON)
/* Alternate projection layout. Each vector is two sites at one k.
   A repeated shell index reads the previous k's completed sum in each
   lane. Neither horizontal reductions nor approximation are required.
   z is [ns/2][nz][2] complex, shell is [ns/2][nfreq][2] real. */
API void aether_radial_sites_v1(int ns, int nz, int nr, int nfreq,
        const int32_t *restrict index, const double *restrict xy,
        const double *restrict z, double *restrict shell, const double *restrict f) {
    for (int j=0; j+1<ns; j+=2) {
        const double *t=z+(size_t)j*2*nz;
        double *s=shell+(size_t)j*nfreq;
        for (int r=0; r<nr; ++r) {
            const int32_t *row=index+(size_t)r*nz;
            const double *p=f+(size_t)2*r*nz;
            float64x2x2_t ab=vld2q_f64(xy+2*((size_t)r*ns+j));
            for (int k=0; k<nz; ++k) {
                float64x2x2_t c=vld2q_f64(t+4*k);
                float64x2_t u=vsubq_f64(vmulq_f64(c.val[0],ab.val[0]),vmulq_f64(c.val[1],ab.val[1]));
                float64x2_t v=vaddq_f64(vmulq_f64(c.val[1],ab.val[0]),vmulq_f64(c.val[0],ab.val[1]));
                float64x2_t inc=vsubq_f64(vmulq_n_f64(u,p[2*k]),vmulq_n_f64(v,p[2*k+1]));
                double *dst=s+(size_t)2*row[k];
                vst1q_f64(dst,vaddq_f64(vld1q_f64(dst),inc));
            }
        }
    }
}
#elif defined(__SSE2__) && (defined(__x86_64__) || defined(_M_X64))
/* The two independent sums are neighboring sites. Sequential updates
   within each pair are required even if several k share the same shell. */
API void aether_radial_sites_v1(int ns, int nz, int nr, int nfreq,
        const int32_t *restrict index, const double *restrict xy,
        const double *restrict z, double *restrict shell, const double *restrict f) {
    for (int j=0; j+1<ns; j+=2) {
        const double *t=z+(size_t)j*2*nz;
        double *s=shell+(size_t)j*nfreq;
        for (int r=0; r<nr; ++r) {
            const int32_t *row=index+(size_t)r*nz;
            const double *p=f+(size_t)2*r*nz;
            const double *q=xy+2*((size_t)r*ns+j);
            __m128d lo=_mm_loadu_pd(q), hi=_mm_loadu_pd(q+2);
            __m128d a=_mm_unpacklo_pd(lo,hi), b=_mm_unpackhi_pd(lo,hi);
            for (int k=0; k<nz; ++k) {
                __m128d c0=_mm_loadu_pd(t+4*k), c1=_mm_loadu_pd(t+4*k+2);
                __m128d x=_mm_unpacklo_pd(c0,c1), y=_mm_unpackhi_pd(c0,c1);
                __m128d u=_mm_sub_pd(_mm_mul_pd(a,x),_mm_mul_pd(b,y));
                __m128d v=_mm_add_pd(_mm_mul_pd(a,y),_mm_mul_pd(b,x));
                __m128d inc=_mm_sub_pd(_mm_mul_pd(u,_mm_load1_pd(p+2*k)),
                                       _mm_mul_pd(v,_mm_load1_pd(p+2*k+1)));
                double *dst=s+(size_t)2*row[k];
                _mm_storeu_pd(dst,_mm_add_pd(_mm_loadu_pd(dst),inc));
            }
        }
    }
}
#endif
