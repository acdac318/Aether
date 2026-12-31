/* Independent complex sine transforms for symmetric split propagation.
 * No fast math, dropped coefficients, mode truncation or trajectory sampling.
 * The transform uses raw sine sums in both directions. Type I splits
 * into types I and III, type III into III and IV. The two IV transforms
 * use plane rotations and half-size cosine/sine transforms. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif

typedef struct { double x,y; } Z;
static inline Z add(Z a,Z b){ return (Z){a.x+b.x,a.y+b.y}; }
static inline Z sub(Z a,Z b){ return (Z){a.x-b.x,a.y-b.y}; }
static inline Z scale(Z a,double c){ return (Z){a.x*c,a.y*c}; }
static inline Z mul(Z a,Z b){ return sub(scale(a,b.x),(Z){a.y*b.y,-a.x*b.y}); }
static inline double norm2(Z a){ return a.x*a.x+a.y*a.y; }

static inline void iv2(const Z*x,Z*y,int sine,const double*t,Z*work){
    (void)t; (void)work;
    const double c=0.92387953251128675613, s=0.38268343236508977173;
    const double a=sine?s:c,b=sine?c:s;
    y[0]=add(scale(x[0],a),scale(x[1],b));
    y[1]=sub(scale(x[0],b),scale(x[1],a));
}
static inline void iii2(const Z*x,Z*y,const double*t,Z*work){
    (void)t; (void)work;
    Z u=scale(x[0],0.707106781186547524401);
    y[0]=add(u,x[1]); y[1]=sub(u,x[1]);
}
static inline void dst2(const Z*x,Z*y,const double*t,Z*work){ (void)t; (void)work; y[0]=x[0]; }
/* Large stages borrow 2*N complex values. The two child transforms
 * run sequentially, so the whole recursion needs less than 4*N. */
#define LOCAL(M) Z a[M],b[M],u[M],v[M],*next=NULL; (void)work
#define LOCAL_DST(M) Z a[M-1],b[M],u[M-1],v[M],*next=NULL; (void)work
#define ARENA(M) Z *a=work,*b=a+M,*u=b+M,*v=u+M,*next=v+M
#define HALF_TRANSFORMS(N,M,ALLOC) \
static inline void iv##N(const Z*x,Z*y,int sine,const double*t,Z*work){ \
    ALLOC(M); \
    for(int j=0;j<M;j++){ \
        double c=t[N+2*j],s=t[N+2*j+1]; \
        Z l=x[sine?N-1-j:j],r=x[sine?j:N-1-j]; \
        a[j]=sub(scale(l,c),scale(r,s)); b[j]=add(scale(r,c),scale(l,s)); \
    } \
    iv##M(a,u,0,t,next); iv##M(b,v,1,t,next); \
    for(int j=0;j<M;j++){ \
        y[2*j]=add(u[j],v[j]); y[2*j+1]=sine?sub(v[j],u[j]):sub(u[j],v[j]); \
    } \
} \
static inline void iii##N(const Z*x,Z*y,const double*t,Z*work){ \
    ALLOC(M); \
    for(int j=0;j<M;j++){ a[j]=x[2*j+1]; b[j]=x[2*j]; } \
    iii##M(a,u,t,next); iv##M(b,v,1,t,next); \
    for(int j=0;j<M;j++){ y[j]=add(v[j],u[j]); y[N-1-j]=sub(v[j],u[j]); } \
}
#define DST(N,M,ALLOC) \
static inline void dst##N(const Z*x,Z*y,const double*t,Z*work){ \
    ALLOC(M); \
    for(int j=0;j<M-1;j++){ a[j]=sub(x[j],x[N-2-j]); b[j]=add(x[j],x[N-2-j]); } \
    b[M-1]=x[M-1]; dst##M(a,u,t,next); iii##M(b,v,t,next); \
    for(int j=0;j<M-1;j++){ y[2*j]=v[j]; y[2*j+1]=u[j]; } \
    y[N-2]=v[M-1]; \
}
HALF_TRANSFORMS(4,2,LOCAL)
HALF_TRANSFORMS(8,4,LOCAL)
HALF_TRANSFORMS(16,8,LOCAL)
HALF_TRANSFORMS(32,16,LOCAL)
HALF_TRANSFORMS(64,32,LOCAL)
HALF_TRANSFORMS(128,64,LOCAL)
HALF_TRANSFORMS(256,128,ARENA)
HALF_TRANSFORMS(512,256,ARENA)
HALF_TRANSFORMS(1024,512,ARENA)
DST(4,2,LOCAL_DST)
DST(8,4,LOCAL_DST)
DST(16,8,LOCAL_DST)
DST(32,16,LOCAL_DST)
DST(64,32,LOCAL_DST)
DST(128,64,LOCAL_DST)
DST(256,128,LOCAL_DST)
DST(512,256,ARENA)
DST(1024,512,ARENA)
DST(2048,1024,ARENA)

static void transform(int n,const Z *x,Z *y,const double*t,Z*work){
    switch(n){
        case 31: dst32(x,y,t,work); break;
        case 63: dst64(x,y,t,work); break;
        case 127: dst128(x,y,t,work); break;
        case 255: dst256(x,y,t,work); break;
        case 511: dst512(x,y,t,work); break;
        case 1023: dst1024(x,y,t,work); break;
        case 2047: dst2048(x,y,t,work); break;
    }
}

/* Each row of a cubic B-spline has four adjacent weights. The same
 * weights project the density and evaluate the time-integrated potential. */
typedef struct {
    int n,m,l;
    const double *k,*v,*w,*coef,*obs,*basis,*co,*si,*down,*lag,*restoring,*scaled,*gen;
} Plan;

static inline void project(const double *b,double p,double *d){
    int i=(int)b[0];
    for(int u=0;u<4;u++) d[i+u]+=p*b[u+1];
}

/* Accumulate four input rows before storing each output slice. Retain
 * the row order of both the spline projection and its transpose. */
static void contract(int rows,int cols,const double *x,const double *matrix,double *restrict y){
    memset(y,0,cols*sizeof(double));
    int i=0;
    for(;i+3<rows;i+=4){
        const double *a=matrix+i*cols,*b=a+cols,*c=b+cols,*d=c+cols;
        double u=x[i],v=x[i+1],w=x[i+2],z=x[i+3];
        for(int h=0;h<cols;h++)
            y[h]=(((y[h]+u*a[h])+v*b[h])+w*c[h])+z*d[h];
    }
    for(;i<rows;i++)
        for(int h=0;h<cols;h++) y[h]+=x[i]*matrix[i*cols+h];
}

static double measure(const Plan *a,const Z *psi,const Z *momentum,double kinetic_factor,
                      const double *q,const double *p,double *out,double *drift){
    double f[1024],total=0,ek=0,ev=0,eb=0;
    double density[128]={0},values[5]={0};
    for(int j=0;j<a->n;j++){
        double d=norm2(psi[j]);
        total+=d; ek+=norm2(momentum[j])*a->k[j]; ev+=d*a->v[j];
        for(int k=0;k<5;k++) values[k]+=d*a->obs[5*j+k];
        project(a->basis+5*j,d,density);
    }
    memcpy(out,values,sizeof(values));
    contract(a->l,a->m,density,a->coef,f);
    for(int h=0;h<a->m;h++){
        double t=a->w[h]*q[h];
        eb+=f[h]*q[h]+.5*(p[h]*p[h]+t*t);
    }
    if(fabs(total-1)>drift[0]) drift[0]=fabs(total-1);
    return ek*kinetic_factor+ev+eb;
}

/* Binary64 evaluation on [-1,1]. The next terms are bounded by
 * 1/21! for sine and 1/22! for cosine. Larger angles use libm. */
static inline Z unit_phase(double x){
    double z=-x*x;
    double s=1./121645100408832000.,c=1./2432902008176640000.;
    s=1./355687428096000.+z*s; c=1./6402373705728000.+z*c;
    s=1./1307674368000.+z*s; c=1./20922789888000.+z*c;
    s=1./6227020800.+z*s; c=1./87178291200.+z*c;
    s=1./39916800.+z*s; c=1./479001600.+z*c;
    s=1./362880.+z*s; c=1./3628800.+z*c;
    s=1./5040.+z*s; c=1./40320.+z*c;
    s=1./120.+z*s; c=1./720.+z*c;
    s=1./6.+z*s; c=1./24.+z*c;
    return (Z){1.+z*(.5+z*c),x+(x*z)*s};
}

static void kick(const Plan *a,Z *psi,double *q,double *p,double *restrict angles){
    double f[1024],area[1024],g[128],density[128]={0};
    for(int j=0;j<a->n;j++)
        project(a->basis+5*j,norm2(psi[j]),density);
    contract(a->l,a->m,density,a->coef,f);
    for(int h=0;h<a->m;h++){
        area[h]=q[h]*a->si[h]+p[h]*a->down[h]-f[h]*a->lag[h];
        double y=q[h]*a->co[h]+p[h]*a->si[h]-f[h]*a->down[h];
        p[h]=p[h]*a->co[h]-q[h]*a->restoring[h]-f[h]*a->si[h];
        q[h]=y;
    }
    contract(a->m,a->l,area,a->gen,g);
    int large=0;
    for(int j=0;j<a->n;j++){
        const double *b=a->basis+5*j;
        int i=(int)b[0];
        double angle=0;
        for(int u=0;u<4;u++) angle+=g[i+u]*b[u+1];
        angle+=a->scaled[j];
        angles[j]=angle;
        large|=fabs(angle)>1.;
    }
    if(!large){
        for(int j=0;j<a->n;j++) psi[j]=mul(psi[j],unit_phase(angles[j]));
    }else{
        for(int j=0;j<a->n;j++) psi[j]=mul(psi[j],(Z){cos(angles[j]),sin(angles[j])});
    }
}

/* Keep the small local arrays visible to the optimizer in the narrow path. */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
static inline int propagate(int n,int m,int l,int count,int first,int end,
                     int steps,int stride,const double *const *arr,
                     double *traces,double *drift,Z *restrict state,Z *restrict work,
                     double *restrict angles){
    if(m<1 || m>1024 || l<4 || l>128 ||
       first<0 || first>=end || end>count || count>2048 || steps<1 || steps>100000 ||
       stride<1 || steps%stride || (1+steps/stride)*count>2000000) return 1;
    const Plan a={n,m,l,arr[1],arr[2],arr[3],arr[4],arr[5],arr[6],
                  arr[11],arr[12],arr[13],arr[14],arr[15],arr[16],arr[17]};
    /* The square of the sine-sum matrix is ((n+1)/2) I. All supported
     * sizes have exact binary scale factors. Absorb the inverse normalization
     * into the two kinetic rotations once, without rescaling the trajectory.
     * The initial kinetic observation uses raw coefficients. Later observations
     * use coefficients scaled for the inverse transform, hence the reciprocal. */
    const double inverse=2./(n+1), direct=.5*(n+1);
    Z *half=state,*full=half+n,*psi=full+n,*momentum=psi+n,*copy=momentum+n,*sampled=copy+n;
    for(int j=0;j<n;j++){
        half[j]=scale(((const Z*)arr[9])[j],inverse);
        full[j]=scale(((const Z*)arr[10])[j],inverse);
    }
    const double *t=arr[18];
    for(int j=0;j<n;j++){
        double x=a.basis[5*j];
        if(!(x>=0 && x<=l-4) || (int)x!=x) return 2;
    }
    for(int r=first;r<end;r++){
        double q[1024],p[1024],*dr=drift+2*r;
        memcpy(q,arr[7]+r*m,m*sizeof(double));
        memcpy(p,arr[8]+r*m,m*sizeof(double));
        dr[0]=dr[1]=0;
        for(int j=0;j<n;j++) psi[j]=(Z){arr[0][j],0};
        transform(n,psi,momentum,t,work);
        double e0=measure(&a,psi,momentum,inverse,q,p,traces+5*r,dr);
        if(!isfinite(e0)) return 3;
        for(int j=0;j<n;j++) momentum[j]=mul(momentum[j],half[j]);
        transform(n,momentum,psi,t,work);
        for(int i=1;i<=steps;i++){
            kick(&a,psi,q,p,angles);
            transform(n,psi,momentum,t,work);
            if(i%stride==0){
                for(int j=0;j<n;j++) copy[j]=mul(momentum[j],half[j]);
                transform(n,copy,sampled,t,work);
                double e=measure(&a,sampled,copy,direct,q,p,traces+5*((i/stride)*count+r),dr);
                if(!isfinite(e)) return 3;
                if(fabs(e-e0)>dr[1]) dr[1]=fabs(e-e0);
            }
            if(i<steps){
                for(int j=0;j<n;j++) momentum[j]=mul(momentum[j],full[j]);
                transform(n,momentum,psi,t,work);
            }
        }
    }
    return 0;
}

API int aether_esipt_v1(int n,int m,int l,int count,int first,int end,
                        int steps,int stride,const double *const *arr,
                        double *traces,double *drift){
    if(n!=31 && n!=63 && n!=127 && n!=255) return 1;
    Z state[6*255];
    double angles[255];
    return propagate(n,m,l,count,first,end,steps,stride,arr,traces,drift,state,NULL,angles);
}

/* A separate entry point keeps older libraries usable. One caller-owned
 * buffer per active worker: 6 complex vectors, 4 for DST, 1 real for phase.
 * No per-step allocation and no grid-dependent growth of the thread stack. */
API int aether_esipt_wide_v1(int n,int m,int l,int count,int first,int end,
                             int steps,int stride,const double *const *arr,
                             double *traces,double *drift,double *scratch,int doubles){
    if(n!=511 && n!=1023 && n!=2047) return 1;
    int size=n+1;
    if(!scratch || doubles<21*size || sizeof(Z)!=2*sizeof(double)) return 1;
    return propagate(n,m,l,count,first,end,steps,stride,arr,traces,drift,
                     (Z*)scratch,(Z*)(scratch+12*size),scratch+20*size);
}
