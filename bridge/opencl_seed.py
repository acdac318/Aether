"""Optional OpenCL density predictor. Never used for the reported fixed point."""
import ctypes as C
import ctypes.util
import os
import numpy as np

P,U,I,L,S=C.c_void_p,C.c_uint,C.c_int,C.c_uint64,C.c_size_t
source=b"""
__kernel void density(__global const float2 *ao, __global const float2 *coeff,
                      __global float *rho, uint ng, uint nb, uint occ, uint nk) {
  size_t g=get_global_id(0);
  float sum=0;
  for(uint k=0;k<nk;k++){
    for(uint i=0;i<occ;i++){
      float2 z=(float2)(0.0f,0.0f);
      for(uint a=0;a<nb;a++){
        float2 x=ao[(k*nb+a)*ng+g],y=coeff[(k*nb+a)*occ+i];
        z+=(float2)(x.x*y.x-x.y*y.y,x.y*y.x+x.x*y.y);
      }
      sum+=dot(z,z);
    }
  }
  rho[g]=sum;
}
"""


# LiH has two occupied spatial orbitals. Use both coefficients from
# the same AO fetch, keeping each complex dot product in its original order.
paired_source=b"""
__kernel void density(__global const float2 *ao, __global const float2 *coeff,
                      __global float *rho, uint ng, uint nb, uint occ, uint nk) {
  size_t g=get_global_id(0);
  float sum=0;
  for(uint k=0;k<nk;k++){
    float2 u=(float2)(0.0f),v=(float2)(0.0f);
    for(uint a=0;a<nb;a++){
      uint j=k*nb+a;
      float2 x=ao[j*ng+g], y=coeff[2*j], z=coeff[2*j+1];
      u+=(float2)(x.x*y.x-x.y*y.y,x.y*y.x+x.x*y.y);
      v+=(float2)(x.x*z.x-x.y*z.y,x.y*z.x+x.x*z.y);
    }
    sum+=dot(u,u);
    sum+=dot(v,v);
  }
  rho[g]=sum;
}
"""


def check(code):
    if code: raise RuntimeError(f'OpenCL error {code}. Select CPU or check GPU driver.')


class Predictor:
    def __init__(self,ao,weights,occ,*,paired=True):
        self.release=[]
        self.calls=0
        self.nk,self.ng,self.nb=ao.shape
        self.weight=np.sqrt(2*weights)[:,None,None]
        self.shape=(self.nk,self.nb,occ)
        if ao.size*8>256*1024**2:raise ValueError('GPU seed AO upload exceeds 256 MiB')
        if os.name=='nt':lib=C.WinDLL('OpenCL.dll',winmode=0x800)
        else:lib=C.CDLL(C.util.find_library('OpenCL') or 'libOpenCL.so.1')
        self.lib=lib
        def fn(name,restype,*args):
            f=getattr(lib,'cl'+name)
            f.argtypes=args
            f.restype=restype
            return f
        err=I()
        def own(name,handle):
            check(err.value)
            if not handle:raise RuntimeError('OpenCL allocation failed')
            self.release.append((fn('Release'+name,I,P),handle))
            return handle
        count=U()
        platforms=fn('GetPlatformIDs',I,U,P,P)
        check(platforms(0,None,C.byref(count)))
        ids=(P*count.value)()
        check(platforms(count,ids,None))
        dev=P()
        for platform in ids:
            if not fn('GetDeviceIDs',I,P,L,U,P,P)(platform,4,1,C.byref(dev),None):break
        else:raise RuntimeError('No OpenCL GPU found')
        label=C.create_string_buffer(1024)
        check(fn('GetDeviceInfo',I,P,U,S,P,P)(dev,0x102b,len(label),label,None))
        self.name=label.value.decode('utf8','replace')
        ctx=own('Context',fn('CreateContext',P,P,U,P,P,P,P)(None,1,C.byref(dev),None,None,C.byref(err)))
        self.queue=own('CommandQueue',fn('CreateCommandQueue',P,P,P,L,P)(ctx,dev,0,C.byref(err)))
        self.paired=paired and occ==2
        text=C.c_char_p(paired_source if self.paired else source)
        program=own('Program',fn('CreateProgramWithSource',P,P,U,P,P,P)(ctx,1,C.byref(text),None,C.byref(err)))
        check(fn('BuildProgram',I,P,U,P,P,P,P)(program,1,C.byref(dev),None,None,None))
        self.kernel=own('Kernel',fn('CreateKernel',P,P,C.c_char_p,P)(program,b'density',C.byref(err)))
        def buf(flags,n,data=None):
            return own('MemObject',fn('CreateBuffer',P,P,L,S,P,P)(ctx,flags,n,data,C.byref(err)))
        a=np.ascontiguousarray(ao.transpose(0,2,1),dtype=np.complex64)
        self.args=[P(buf(4|32,a.nbytes,a.ctypes.data)),P(buf(4,8*self.nb*occ*self.nk)),P(buf(2,4*self.ng)),
                   U(self.ng),U(self.nb),U(occ),U(self.nk)]
        for idx,v in enumerate(self.args):
            check(fn('SetKernelArg',I,P,U,S,P)(self.kernel,idx,C.sizeof(v),C.byref(v)))
        self.transfer=[fn('Enqueue'+op+'Buffer',I,P,P,U,S,S,P,U,P,P) for op in ('Write','Read')]
        self.launch=fn('EnqueueNDRangeKernel',I,P,P,U,P,P,P,U,P,P)

    def evaluate(self,c):
        if c.shape!=self.shape:raise ValueError('OpenCL orbital shape mismatch')
        a=np.ascontiguousarray(c*self.weight,dtype=np.complex64)
        y=np.empty(self.ng,dtype=np.float32)
        check(self.transfer[0](self.queue,self.args[1],1,0,a.nbytes,a.ctypes.data,0,None,None))
        check(self.launch(self.queue,self.kernel,1,None,C.byref(S(self.ng)),None,0,None,None))
        check(self.transfer[1](self.queue,self.args[2],1,0,y.nbytes,y.ctypes.data,0,None,None))
        if not np.all(np.isfinite(y)):raise ArithmeticError('Nonfinite GPU prediction')
        self.calls+=1
        return y.astype(float)

    def close(self):
        while self.release:
            f,obj=self.release.pop()
            f(obj)

    __del__=close
