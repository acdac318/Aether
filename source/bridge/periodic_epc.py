"""Site-resolved electron/quantum-nucleus local correlation with an adjoint interpolation."""
import numpy as np
from scipy import sparse,fft
from scipy.interpolate import BSpline
from scipy.linalg import eigh
from scipy.optimize import minimize


def functional(t,name,ratio=1.,response=.08,mass_damping=.35,curvature=False):
    """Local energy, slope, and optionally f' + 2t f'' for orbital updates.

    The last combination stays finite at a node even though f'' need not.
    """
    if name=='aether-epc-x':
        base=functional(t,'epc17-2',curvature=curvature)
        e,v=base[:2]
        a=mass_damping*(np.sqrt(ratio)-1)
        den=1+(1+a)*t
        scale=1+(response-a)*t/den
        grad=(response-a)/(den*den)
        value=e*scale,v*scale+e*grad
        if not curvature:return value
        return (*value,base[2]*scale+grad*(e+4*t*(v-e*(1+a)/den)))
    a,b,c=2.35,2.4,{'epc17-1':3.2,'epc17-2':6.6}[name]
    root=b*np.sqrt(t)
    den=a-root+c*t
    slope=-(a-.5*root)/(den*den)
    if not curvature:return -t/den,slope
    return -t/den,slope,slope+.5*root/(den*den)-4*slope*(c*t-.5*root)/den


def interpolate(u,mesh):
    # Cardinal degree-five B splines on a periodic three-dimensional grid.
    # Matrix maps spline coefficients to off-grid samples.
    n=np.asarray(mesh)
    q=u*n
    offset=np.floor(q).astype(int)[:,:,None]+np.arange(-2,4)
    x=np.clip(q[:,:,None]-offset+3,0.,6.)
    basis=BSpline.basis_element(np.arange(7,dtype=float),extrapolate=False)
    # Cartesian projections of a radial angular grid often coincide. Reuse
    # only bit-for-bit identical spline arguments, without binning distances.
    if len(x)>=10000 and np.unique(x[:256]).size < x[:256].size//2:
        nodes,inverse=np.unique(x.ravel(),return_inverse=True)
        B=basis(nodes)[inverse].reshape(x.shape)
        slope=basis.derivative()(nodes)[inverse].reshape(x.shape)*n[None,:,None]
    else:
        B=basis(x)
        slope=basis.derivative()(x)*n[None,:,None]
    idx=offset%n[None,:,None]
    ids=(idx[:,0,:,None,None]*(n[1]*n[2])+idx[:,1,None,:,None]*n[2]+idx[:,2,None,None,:]).astype(np.int32)
    def product(m):
        return m[:,0,:,None,None]*m[:,1,None,:,None]*m[:,2,None,None,:]
    rows=np.arange(0,ids.size+1,216,dtype=np.int32)
    def op(m):
        return sparse.csr_matrix((product(m).ravel(),ids.ravel(),rows),shape=(len(u),int(n.prod())))
    kernel=op(B)
    def deriv(coeff):
        ans=[]
        for i in range(3):
            m=B.copy()
            m[:,i]=slope[:,i]
            ans.append(op(m)@coeff)
        return np.array(ans).T
    return kernel,deriv


def prefilter(grid):
    # Symmetric inverse convolution. Applied to both the forward density and
    # the backward electronic potential to make the discrete functional variational.
    def axis(q):return (66+52*np.cos(2*np.pi*q)+2*np.cos(4*np.pi*q))/120
    a,b,c=grid
    spec=1/(axis(fft.fftfreq(a))[:,None,None]*axis(fft.fftfreq(b))[None,:,None]*axis(fft.rfftfreq(c))[None,None,:])
    return lambda v: fft.irfftn(spec*fft.rfftn(v.reshape(grid)),s=grid).ravel()


class EPC:
    def __init__(self,lattice,coords,grid,dv,exponents,angular,s,model,quality,check_time):
        from pyscf.dft.gen_grid import MakeAngularGrid
        self.model=model
        self.check_time=check_time
        nr,na={'standard':(60,110),'fine':(86,302)}[quality]
        a=MakeAngularGrid(na)
        z,w=np.polynomial.legendre.leggauss(nr)
        r=(z+1)**2*1.5
        points=(r[:,None,None]*a[None,:,:3]).reshape(-1,3)
        self.w=np.outer(w*3*(z+1)*4*np.pi*r*r,a[:,3]).ravel()
        if angular is None:
            e=np.array(exponents)
            self.phi=np.exp(-np.repeat(r*r,na)[:,None]*e)*(2*e/np.pi)**.75
        else:self.phi=angular.eval(points)
        self.norm_error=float(abs(self.phi.T@(self.phi*self.w[:,None])-s).max())
        if self.norm_error>5e-6:raise ValueError('Nuclear quadrature failed. Increase epcGrid or change exponents.')
        self.inv=np.linalg.inv(lattice)
        self.maps=[interpolate((points+c)@self.inv,grid) for c in coords]
        self.filter=prefilter(grid)
        self.dv=dv
        self.s=s

    def begin(self,rho,params=None):
        self.params=params or {}
        self.coeff=self.filter(rho)
        self.density=[P@self.coeff for P,_ in self.maps]

    def energy(self,i,psi):
        d=self.density[i]
        e=np.maximum(0,d)
        v,grad=functional(e*psi**2,self.model,**self.params)
        return float(self.w@v),self.w*grad*e*psi,self.w*grad*(d>0)*psi**2

    def minimize(self,i,field,c0=None):
        ev,u=eigh(field,self.s)
        values=self.phi@u
        initial=u.T@self.s@c0 if c0 is not None else np.eye(len(u))[0]
        density=np.maximum(self.density[i],0)
        def fun(z):
            norm=np.linalg.norm(z)
            y=z/norm
            amp=values@y
            e,grad=functional(density*amp**2,self.model,**self.params)
            value,g=float(self.w@e),self.w*grad*density*amp
            f=ev*y+values.T@g
            return float(y@(ev*y))+value,2*(f-y*(y@f))/norm
        self.check_time()
        sol=minimize(fun,initial,method='L-BFGS-B',jac=True,
                     options={'maxiter':160,'gtol':1e-10,'ftol':1e-15,'maxls':45})
        y=sol.x/np.linalg.norm(sol.x)
        # A rounded total energy can stop L-BFGS before the orbital is
        # stationary. Refine in the tangent space at fixed electron density.
        for it in range(5):
            amp=values@y
            _,first,second=functional(density*amp*amp,self.model,curvature=True,**self.params)
            f=ev*y+values.T@(self.w*first*density*amp)
            lagrange=y@f
            residual=f-lagrange*y
            norm=float(2*np.linalg.norm(residual))
            if norm<1e-12 or it==4:break
            h=np.diag(ev-lagrange)+values.T@((self.w*density*second)[:,None]*values)
            system=np.block([[h,y[:,None]],[y[None,:],np.zeros((1,1))]])
            try:step=np.linalg.solve(system,np.r_[residual,0.])[:-1]
            except np.linalg.LinAlgError:break
            if np.linalg.norm(step)>1e-3:break
            candidate=y-step
            candidate/=np.linalg.norm(candidate)
            if fun(candidate)[0]>fun(y)[0]+1e-14:break
            y=candidate
        if not np.isfinite(norm) or norm>3e-7:raise ValueError(f'Nuclear EPC residual too large ({norm:.2e})')
        return u@y,norm

    def gradient(self,co):
        """Moving-grid term only. The electronic potential was already projected."""
        return np.asarray([(self.energy(i,self.phi@c)[2]@dp(self.coeff))@self.inv.T
                           for i,((_,dp),c) in enumerate(zip(self.maps,co,strict=True))])

    def finish(self,co,gradient=False):
        ve=np.zeros_like(self.coeff)
        energy=0.
        deriv=np.zeros((len(co),3))
        for i,((P,dp),c) in enumerate(zip(self.maps,co)):
            en,_,v=self.energy(i,self.phi@c)
            energy+=en
            ve+=P.T@v
            if gradient:deriv[i]=(v@dp(self.coeff))@self.inv.T
        return float(energy),self.filter(ve)/self.dv,deriv

