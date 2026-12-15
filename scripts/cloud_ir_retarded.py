"""Time-integrated escape of a prescribed source, relative to a uniform incident bath.

The initial excess and incoming excess vanish. Distance and c*time have
the same units. Each half chord uses the solver's volume/area path length.
No stored directional means, timestep residuals or face fluxes enter here.
"""
import math

from cloud_ir_profile import weights


def attenuated(length, chi, near, far):
    """Integral of a linear function times exp(-chi*s) from 0 to length."""
    depth=chi*length
    w,v=weights(depth)
    # Integral of u exp(-depth*u). Avoid cancellation of two order
    # 1/depth terms when only the near part transmits.
    ramp=w-v if depth<1 else (w-math.exp(-depth))/depth
    return length*(near*v+far*ramp)


class Emission:
    """Append slabs of prescribed emission and nonnegative extinction.

    Prefix integrals store positive and negative sources separately.
    This allows for a cloud that absorbs more of the bath than it emits.
    """
    def __init__(self,n):
        self.times=[0.]
        self.lo=[math.inf]*n
        self.hi=[0.]*n
        self.qlo=[math.inf]*n
        self.qhi=[-math.inf]*n
        self.positive=[[0.] for _ in range(n)]
        self.negative=[[0.] for _ in range(n)]

    def append(self,length,emit,chi):
        if not 0<length<math.inf or len(emit)!=len(chi) or len(emit)!=len(self.lo):
            raise ValueError("Invalid source dimensions or interval")
        if not all(math.isfinite(x) for x in emit) or not all(0<=x<math.inf for x in chi):
            raise ValueError("Invalid emission or extinction")
        end=self.times[-1]+length
        if not self.times[-1]<end<math.inf:
            raise ValueError("Unresolved time slab")
        self.times.append(end)
        for k,(q,x) in enumerate(zip(emit,chi,strict=True)):
            self.lo[k]=min(x,self.lo[k])
            self.hi[k]=max(x,self.hi[k])
            self.qlo[k]=min(q,self.qlo[k])
            self.qhi[k]=max(q,self.qhi[k])
            for a,b in ((self.positive[k],q),(self.negative[k],-q)):
                a.append(a[-1]+length*max(b,0.))

    def beam(self,segments):
        """Surface integral along one ray, ordered from near to far.

        At depth s only source times up to T-s can contribute. Split
        the path wherever this retarded time crosses a slab boundary.
        Integrate the resulting piecewise linear primitive analytically.
        """
        clock=self.times
        time=clock[-1]
        slab=len(clock)-1
        thin=thick=0.
        lower=upper=0.
        for k,L in segments:
            if not time>0:
                break
            if not 0<L<math.inf:
                raise ValueError("Expected positive chord length")
            lo,hi=self.lo[k],self.hi[k]
            pos,neg=self.positive[k],self.negative[k]
            remaining=min(L,time)
            while remaining>0 and time>0:
                left=clock[slab-1]
                span=clock[slab]-left
                width=min(remaining,time-left)
                if not width>0:
                    raise ValueError("Unresolved retarded interval")
                first=(time-left)/span
                last=(time-left-width)/span
                dp=pos[slab]-pos[slab-1]
                dn=neg[slab]-neg[slab-1]
                p0=pos[slab-1]+first*dp
                p1=pos[slab-1]+last*dp
                n0=neg[slab-1]+first*dn
                n1=neg[slab-1]+last*dn
                m,M=math.exp(-thick),math.exp(-thin)
                lower+=m*attenuated(width,hi,p0,p1)-M*attenuated(width,lo,n0,n1)
                upper+=M*attenuated(width,lo,p0,p1)-m*attenuated(width,hi,n0,n1)
                thin+=lo*width
                thick+=hi*width
                remaining-=width
                if width==time-left:
                    slab-=1
                    time=left
                else:
                    time-=width
                    if time==left:
                        slab-=1
        return lower,upper

    def escape(self,grid):
        low,high=[],[]
        for j,area,lengths,_ in grid:
            path=list(enumerate(lengths,j))
            lower,upper=self.beam([*reversed(path),*path])
            low.append(area*lower)
            high.append(area*upper)
        return math.fsum(low),math.fsum(high)

    def envelope(self,grid):
        """Allow every source to vary freely within its sampled range."""
        def constant(q):
            trial=Emission(len(q))
            trial.append(self.times[-1],q,self.lo)
            trial.hi=self.hi
            return trial.escape(grid)
        return constant(self.qlo)[0],constant(self.qhi)[1]
